#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <string>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/ntt_common.hpp"
#include "neo/base/core/util/alloc.hpp"
// ワイルドカード一致の本体。'*' は任意の 1 文字に一致する。
// このヘッダは核を読まないので、既定の核 (ntt.hpp) を読む wildcard_pattern_matching.hpp と、
// スカラーの核 (ntt_scalar.hpp) を読む wildcard_pattern_matching_scalar.hpp の両方から読む。
// 核のヘッダを先に読んでいないとき (NEO_NTT_KERNEL が NONE) は何も置かない。単独で組めるようにするためで、
// このヘッダを直接読んで関数を呼ぶことはできない (2 つの入口のどちらかを読む)。
// s の各位置 i について、s[i, i + |t|) が t に一致するかを返す。
// 返す配列は長さ |s| - |t| + 1 で、一致する位置が 1、しない位置が 0。
// t が空なら |s| + 1 個の 1 を返し、|t| > |s| なら空を返す。
// 文字は 'a' から 'z' と '*' だけを想定する (それ以外の文字は値が変わる)。
// 短ければ直接比べる。そうでなければ、開始位置を 256 個ずつビットで持ち、一致しない位置を消していく (sieve)。ほとんどの入力は
// これだけで決まる。1 ブロックの手間の平均が 2 (|s| + |t|) / (ブロックの数) を超えそうなら打ち切り、NTT の道で全部の位置を決める。
// NTT の道の一致の判定は、法 998244353 で
//   F(i) = Σ_j p_j q_{i+j} (s_{i+j} - t_j)^2
// を 3 本の相関で求め、F(i) = 0 かで見る。
// p_j は t[j] が '*' でない印、q_k は s[k] が '*' でない印で、文字は 1 から 26 の値。
// 展開すると F(i) = Σ q s^2 p - 2 Σ q s p t + Σ q p t^2 になる。
// p か q が 0 の項は 0 なので、'*' の位置の差は F に寄与しない。
// |t| < 1.5×10^6 なら 25^2 * |t| が法 998244353 より小さく、mod で 0 かをそのまま一致の判定に使える。
#if NEO_NTT_KERNEL != NEO_NTT_KERNEL_NONE
namespace wildcard_pattern_matching_internal {
using u64= unsigned long long;
// u の各文字が c か '*' かの印を 1 bit ずつ並べる。前に 4 語、後ろに 6 語、1 だけの語を付ける (はみ出した所は一致とみなす)。
inline std::vector<u64> mask(const std::string& u, char c) {
 const std::size_t n= u.size(), k= (n + 63) / 64;
 std::vector<u64> r(k + 10, ~u64(0));
 for(std::size_t i= 0; i < k; ++i) {
  char tail[64];
  const char* p= u.data() + i * 64;
  if((i + 1) * 64 > n) std::memset(tail, '*', 64), std::memcpy(tail, p, n - i * 64), p= tail;
#ifdef NEO_SIMD
  const auto half= [&](const char* q) {
   const __m256i v= _mm256_loadu_si256((const __m256i*)q);
   return unsigned(_mm256_movemask_epi8(_mm256_or_si256(_mm256_cmpeq_epi8(v, _mm256_set1_epi8(c)), _mm256_cmpeq_epi8(v, _mm256_set1_epi8('*')))));
  };
  r[i + 4]= half(p) | u64(half(p + 32)) << 32;
#else
  u64 w= 0;
  for(int j= 0; j < 64; ++j) w|= u64(p[j] == c || p[j] == '*') << j;
  r[i + 4]= w;
#endif
 }
 return r;
}
// まだ一致しうる 256 個の開始位置。
struct Lanes {
#if defined(NEO_SIMD) && defined(__x86_64__)
 __m256i v= _mm256_set1_epi8(-1);
 // a の i 番目の bit からの 256 個との積を取る。
 void meet(const u64* a, std::size_t i) {
  const __m128i r= _mm_cvtsi32_si128(int(i % 64)), l= _mm_cvtsi32_si128(64 - int(i % 64));
  const __m256i x= _mm256_loadu_si256((const __m256i*)(a + i / 64)), y= _mm256_loadu_si256((const __m256i*)(a + i / 64 + 1));
  v= _mm256_and_si256(v, _mm256_or_si256(_mm256_srl_epi64(x, r), _mm256_sll_epi64(y, l)));
 }
 bool none() const { return _mm256_testz_si256(v, v); }
 void store(u64* o) const { _mm256_storeu_si256((__m256i*)o, v); }
#else
 u64 v[4]= {~u64(0), ~u64(0), ~u64(0), ~u64(0)};
 void meet(const u64* a, std::size_t i) {
  const u64* p= a + i / 64;
  const int r= int(i % 64);
  u64 w[4];
  for(int k= 0; k < 4; ++k) w[k]= p[k] >> r | p[k + 1] << 1 << (63 - r);
  for(int k= 0; k < 4; ++k) v[k]&= w[k];
 }
 bool none() const { return !(v[0] | v[1] | v[2] | v[3]); }
 void store(u64* o) const { std::copy(v, v + 4, o); }
#endif
};
// s の i 文字目からの |t| 文字が t に一致するか。比べた回数を ops に足す。
inline bool match_at(const std::string& s, const std::string& t, std::size_t i, std::size_t& ops) {
 const std::size_t m= t.size();
 std::size_t j= 0;
#ifdef NEO_SIMD
 const __m256i star= _mm256_set1_epi8('*');
 for(; j + 32 <= m; j+= 32) {
  const __m256i x= _mm256_loadu_si256((const __m256i*)(s.data() + i + j)), y= _mm256_loadu_si256((const __m256i*)(t.data() + j));
  ++ops;
  if(_mm256_movemask_epi8(_mm256_or_si256(_mm256_cmpeq_epi8(x, y), _mm256_or_si256(_mm256_cmpeq_epi8(x, star), _mm256_cmpeq_epi8(y, star)))) != -1) return false;
 }
#endif
 for(; j < m; ++j)
  if(ops+= j % 32 == 0; s[i + j] != t[j] && s[i + j] != '*' && t[j] != '*') return false;
 return true;
}
// 英小文字の番号。
inline int letter(char c) {
 assert('a' <= c && c <= 'z');  // 文字は 'a' から 'z' と '*' だけ
 return c - 'a';
}
// 一致しない位置を消していく。食い違う文字の組は、少なくとも片方がよく出る文字 x でない。そこで、t の x でない文字と、s の x で
// ない文字の 1 つずつについて、相手と食い違う位置を消せば、残りが答えになる。残りが少なければ、1 つずつ直接比べる。
// x と文字を見る順は見本で選ぶ (答えには影響しない)。決めきれたら ans に書いて true を返し、手間がかさむなら false を返す。
inline bool sieve(const std::string& s, const std::string& t, std::vector<char>& ans) {
 const std::size_t n= s.size(), m= t.size(), blocks= (n - m) / 256 + 1;
 std::array<int, 26> cs{}, ct{};
 int ks= 0, kt= 0, x= 0;
 for(std::size_t i= 0; i < n; i+= n / 1000 + 1, ++ks)
  if(s[i] != '*') ++cs[letter(s[i])];
 for(std::size_t i= 0; i < m; i+= m / 1000 + 1, ++kt)
  if(t[i] != '*') ++ct[letter(t[i])];
 for(int c= 0; c < 26; ++c)
  if(cs[c] + ct[c] > cs[x] + ct[x]) x= c;
 std::vector<int> order;  // t の見本にあった文字。s に少ない順
 double all= 0;           // 1 ブロックで見る文字の数の見積もり
 for(int c= 0; c < 26; ++c)
  if(c != x) {
   if(ct[c]) order.push_back(c);
   all+= (double(ct[c]) / kt + double(cs[c]) / ks) * double(m);
  }
 std::sort(order.begin(), order.end(), [&](int a, int b) { return cs[a] < cs[b]; });
 // 見る文字 1 つ分。相手の印の表 o の、at + (開始位置) 番目の bit が 1 なら食い違わない。
 struct Look {
  const u64* o;
  std::ptrdiff_t at;
 };
 using Tables= std::array<std::vector<u64>, 26>;
 // u の、word(i) の bit が立っている位置 p の文字を l に足す。表は v から作る。
 const auto add= [](std::vector<Look>& l, Tables& o, const std::string& u, const std::string& v, auto&& word, auto&& at) {
  for(std::size_t i= 0; i * 64 < u.size(); ++i)
   for(u64 w= word(i); w; w&= w - 1) {
    const std::size_t p= i * 64 + std::countr_zero(w);
    std::vector<u64>& r= o[letter(u[p])];
    if(r.empty()) r= mask(v, u[p]);
    l.push_back({r.data(), at(p)});
   }
 };
 std::vector<Look> tl, sl;  // t の文字 (見る順) と、s の文字 (位置の順)
 Tables ok, ro;             // s の印と、逆順の t の印
 std::vector<u64> seen= mask(t, char('a' + x));  // tl に入れ終えた文字の印
 std::size_t used= 0;
 const auto more= [&] {  // tl を次の文字の分だけ伸ばす。最後に、見本に無かった文字をまとめて足す
  if(used > order.size()) return false;
  std::vector<u64> w(seen.size(), ~u64(0));
  if(used < order.size()) w= mask(t, char('a' + order[used]));
  add(tl, ok, t, s, [&](std::size_t i) { return w[i + 4] & ~seen[i + 4]; }, [](std::size_t p) { return std::ptrdiff_t(256 + p); });
  for(std::size_t i= 0; i < w.size(); ++i) seen[i]|= w[i];
  return ++used, true;
 };
 const double limit= 2.0 * double(n + m) / double(blocks);  // 1 ブロックにかけてよい手間の平均
 const std::ptrdiff_t last= std::ptrdiff_t(256 + m - 1);
 enum State { alive, dead, few, over };
 bool ready= false;  // sl を作ったか
 std::size_t ops= 0, stop= 0, from= 0;
 Lanes a;
 u64 w[4];
 // l の [i, e) を、全体に散らばるように d 個おきに d 周で見る。done はこのブロックで見終えた数。1 周 (64 個以下) ごとに、打ち切るか
 // (over)、残りを直接比べるか (few) を決める。
 const auto look= [&](const std::vector<Look>& l, std::size_t i, std::size_t e, std::ptrdiff_t b, std::size_t done) {
  Lanes v= a;
  const std::size_t d= (e - i) / 64 + 1;
  for(std::size_t f= std::min(e, i + d); i < f; ++i) {
   for(std::size_t j= i; j < e; j+= d)
    if(++ops, ++done, v.meet(l[j].o, std::size_t(l[j].at + b)); v.none()) return dead;
   if(ops > stop) return over;
   v.store(w);
   const int left= std::popcount(w[0]) + std::popcount(w[1]) + std::popcount(w[2]) + std::popcount(w[3]);
   if(double(left) * double(m / 16 + 1) < all - double(done)) return few;
  }
  return a= v, alive;
 };
 for(std::size_t k= 0; k < blocks; ++k) {
  const std::ptrdiff_t b= std::ptrdiff_t(k * 256);
  stop= std::size_t(limit * double(k + 16)), a= Lanes();
  State st= alive;
  for(std::size_t i= 0; st == alive && (i < tl.size() || more()); i= tl.size()) st= look(tl, i, tl.size(), b, i);
  if(st == alive) {
   if(!ready) {
    const std::string rev(t.rbegin(), t.rend());
    const std::vector<u64> z= mask(s, char('a' + x));
    ready= true, add(sl, ro, s, rev, [&](std::size_t i) { return ~z[i + 4]; }, [&](std::size_t p) { return last - std::ptrdiff_t(p); });
   }
   // このブロックに重なる s の文字は、t の逆順の表の中に入るもの。
   from= std::partition_point(sl.begin() + from, sl.end(), [&](const Look& l) { return l.at + b > last; }) - sl.begin();
   const std::size_t to= std::partition_point(sl.begin() + from, sl.end(), [&](const Look& l) { return l.at + b > 0; }) - sl.begin();
   st= look(sl, from, to, b, tl.size());
  }
  if(st == over) return false;
  if(st == dead) continue;
  if(st == alive) a.store(w);
  for(int h= 0; h < 4; ++h)
   for(u64 v= w[h]; v; v&= v - 1)
    if(const std::size_t q= k * 256 + h * 64 + std::countr_zero(v); q <= n - m) ans[q]= st == alive || match_at(s, t, q, ops);
  if(ops > stop) return false;
 }
 return true;
}
// 型が短いときの道。middle_product 3 回 (短ければ素朴に掛ける)。
inline std::vector<char> by_products(const std::string& s, const std::string& t) {
 using Z= ZMod<998244353>;
 const int n= int(s.size()), m= int(t.size());
 std::vector<Z> s_sq(n), s_s(n), s_mask(n);
 for(int k= 0; k < n; ++k) {
  if(s[k] == '*') continue;
  const unsigned v= unsigned(s[k] - 'a' + 1);
  s_mask[k]= Z::raw(1), s_s[k]= Z::raw(v), s_sq[k]= Z::raw(v * v);
 }
 std::vector<Z> t_mask(m), t_twice(m), t_sq(m);
 for(int j= 0; j < m; ++j) {
  if(t[j] == '*') continue;
  const unsigned v= unsigned(t[j] - 'a' + 1);
  t_mask[j]= Z::raw(1), t_twice[j]= Z::raw(2 * v), t_sq[j]= Z::raw(v * v);
 }
 const std::vector<Z> c1= middle_product(s_sq, t_mask);
 const std::vector<Z> c2= middle_product(s_s, t_twice);
 const std::vector<Z> c3= middle_product(s_mask, t_sq);
 std::vector<char> ans(n - m + 1);
 for(int i= 0; i <= n - m; ++i) ans[i]= (c1[i] - c2[i] + c3[i]) == Z() ? 1 : 0;
 return ans;
}
}  // namespace wildcard_pattern_matching_internal
inline std::vector<char> wildcard_pattern_matching(const std::string& s, const std::string& t) {
 using Z= ZMod<998244353>;
 const int n= int(s.size()), m= int(t.size());
 if(m == 0) return std::vector<char>(n + 1, 1);
 if(n < m) return {};
 std::vector<char> ans(n - m + 1);
 if(std::size_t(n - m + 1) * m <= 1 << 15) {
  std::size_t ops= 0;
  for(int i= 0; i <= n - m; ++i) ans[i]= wildcard_pattern_matching_internal::match_at(s, t, i, ops);
  return ans;
 }
 if(wildcard_pattern_matching_internal::sieve(s, t, ans)) return ans;
 // S 側 (位置 k): q s^2、q s、q。T 側 (位置 j): p、-2 p t、p t^2 (反転して置く)。
 // 3 組の積の和が F なので、6 本を変換し、積の和をまとめて 1 回だけ逆変換する (3 回の middle_product だと変換が 9 回)。
 using Ntt= kernel_t<convolve_internal::Auto, Z>;
 int l= 64;
 while(l < n) l<<= 1;  // 長さ l の巡回の積の m - 1 次から n - 1 次は、折り返した項が入らない
 if(m < 60 || (998244353 - 1) % unsigned(l) != 0) return wildcard_pattern_matching_internal::by_products(s, t);
 std::vector<Z, alloc_internal::Alloc<Z>> buf(std::size_t(l) * 6);  // 大きい表は huge page に置く
 Z *const a0= buf.data(), *const a1= a0 + l, *const a2= a1 + l, *const b0= a2 + l, *const b1= b0 + l, *const b2= b1 + l;
 for(int k= 0; k < n; ++k) {
  if(s[k] == '*') continue;
  const unsigned v= unsigned(s[k] - 'a' + 1);
  a0[k]= Z::raw(v * v), a1[k]= Z::raw(v), a2[k]= Z::raw(1);
 }
 for(int j= 0; j < m; ++j) {
  if(t[j] == '*') continue;
  const unsigned v= unsigned(t[j] - 'a' + 1);
  b0[m - 1 - j]= Z::raw(1), b1[m - 1 - j]= Z::raw(998244353 - 2 * v), b2[m - 1 - j]= Z::raw(v * v);
 }
 const int pad= m <= l / 2 ? l / 2 : 0;
 for(Z* a: {a0, a1, a2}) Ntt::forward(a, l);
 for(Z* b: {b0, b1, b2}) Ntt::forward(b, l, pad);
 const Z* const as[3]= {a0, a1, a2};
 const Z* const bs[3]= {b0, b1, b2};
 Ntt::product_sum(a0, as, bs, 3, l);
 for(int i= 0; i <= n - m; ++i) ans[i]= a0[m - 1 + i] == Z() ? 1 : 0;
 return ans;
}
#endif
