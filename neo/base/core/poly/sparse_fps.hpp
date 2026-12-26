#pragma once
#include "neo/base/core/util/simd.hpp"
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/nt/sqrt_mod.hpp"
#include "neo/base/core/convolve/naive.hpp"
#include "neo/base/core/util/mmap_alloc.hpp"
// 疎な形式的冪級数の演算 (namespace sparse_fps)。0 でない項が K 個の f について、先頭 n 項を O(nK) で求める。
// f は密な vector (0 の項は読み飛ばす) でも、0 でない項の列 (std::vector<std::pair<int, K>>、次数の昇順、次数は 0 以上で
// 同じ次数は 1 つ、値が 0 の項は無視する) でも受けられる。項の列で受ける版は n の長さの密な vector を作らず、項を走査して
// 拾い直さないので、疎な入力ではこちらの方が速い。答えはどちらも長さ n の vector で返す。
// K は体で、log、exp、冪、平方根、exp_of_div は 1/i (i < n) を使うので、ZMod なら法は n より大きい素数であること。
// ZMod は値を M 未満の u32 で持ち、項の積を u64 に 15 個までためてから剰余を取る (15 M^2 < 2^64)。i が項の次数を越えるたびに
// 使う項が 1 つ増えるので、区間ごとに項の数をテンプレートの引数にする (16 項以上は実行時の数のループ)。いちばん次数の低い項の
// 次数が 1 のときは、そこが前の値を待つ鎖になるので、前の値はレジスタに持ち、掛け算は Shoup の方法か 1 回の Barrett にする。
// 1/i の表は、i ≡ b (mod 8) の数の累積積をレーン b が受け持つ 8 本の鎖を AVX2 の Montgomery の積で作り、レーンごとの総積の
// 逆元から後ろ向きに戻して求める。
// f^k、f^k g^l、exp(f/g) は、多項式 w と z で w F' = z F と書けるので、同じ漸化式 (solve_ode) で求める。f^k g^l と exp(f/g) は、
// w と z を展開すると項が増えすぎるとき、展開しない 2 段の漸化式 (今の Library の sparse_fps.hpp と同じ式) に替える。
// 核は、procon-judge の yosupo の inv/exp/log/pow/sqrt-of-formal-power-series-sparse で書き比べた sp1 を写したもの。
namespace sparse_fps_internal {
using u32= unsigned;
using u64= unsigned long long;
// 2 MB 以上なら、Linux では 2 MB 境界の mmap に置いて huge page を頼む作業の配列。4 KB のページに初めて触る手間を減らす。
using hvec= std::vector<u32, alloc_internal::MmapAlloc<u32>>;
template <class Z> struct Ar {
 u32 M;
 u64 BX;  // floor((2^64 - 1) / M)
 Ar(): M(Z::mod()), BX(~u64(0) / Z::mod()) {}
 // u64 の t を 3M 未満に。t が 2^62 未満なら 2M 未満になる。
 [[gnu::always_inline]] u32 lazy(u64 t) const { return u32(t - u64((__uint128_t(t) * BX) >> 64) * M); }
 // u64 の t を M 未満に
 [[gnu::always_inline]] u32 red(u64 t) const { return sub1(sub2(lazy(t))); }
 [[gnu::always_inline]] u32 quo(u32 x) const { return u32((u64(x) << 32) / M); }
 // a に x を掛けて 2M 未満で返す (q = quo(x))。
 [[gnu::always_inline]] u32 shoup(u32 a, u32 x, u32 q) const { return a * x - u32((u64(a) * q) >> 32) * M; }
 [[gnu::always_inline]] u32 sub1(u32 r) const { return r >= M ? r - M : r; }
 [[gnu::always_inline]] u32 sub2(u32 r) const { return r >= 2 * M ? r - 2 * M : r; }
};
// x y 2^{-32} mod M を 8 個ずつ (M は奇数、x と y が 2M 未満なら結果も 2M 未満)。
[[gnu::always_inline]] inline __m256i mont8(__m256i x, __m256i y, __m256i mv, __m256i mi) {
 const __m256i te= _mm256_mul_epu32(x, y), to= _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32));
 const __m256i ue= _mm256_add_epi64(te, _mm256_mul_epu32(_mm256_mul_epu32(te, mi), mv));
 const __m256i uo= _mm256_add_epi64(to, _mm256_mul_epu32(_mm256_mul_epu32(to, mi), mv));
 return _mm256_blend_epi32(_mm256_srli_epi64(ue, 32), uo, 0b10101010);
}
// iv[i] = 1/i mod M (1 ≤ i < n、iv[0] = 0、M は n より大きい奇素数)。前向きに累積積を置き、レーンごとの総積の逆元から
// 後ろ向きに戻す (Montgomery の 2^{-32} は前向きと後ろ向きで打ち消し合う)。
template <class Z> hvec inverses(int n) {
 if(n <= 1) return hvec(std::max(n, 0));
 const u32 M= Z::mod();
 u32 minv= M;
 for(int i= 0; i < 5; ++i) minv*= 2 - M * minv;
 const __m256i mv= _mm256_set1_epi32(M), mi= _mm256_set1_epi32(-minv), eight= _mm256_set1_epi32(8);
 const int steps= (n - 1 + 7) / 8;
 hvec iv(8 * steps + 8);
 __m256i acc= _mm256_set1_epi32(1), idx= _mm256_setr_epi32(1, 2, 3, 4, 5, 6, 7, 8);
 for(int t= 0; t < steps; ++t) {
  acc= mont8(acc, idx, mv, mi);
  _mm256_storeu_si256((__m256i*)(iv.data() + 1 + 8 * t), acc);
  idx= _mm256_add_epi32(idx, eight);
 }
 alignas(32) u32 a[8];
 _mm256_store_si256((__m256i*)a, acc);
 for(int b= 0; b < 8; ++b) a[b]= Z(a[b]).inv().val();
 __m256i cur= _mm256_load_si256((const __m256i*)a);
 idx= _mm256_sub_epi32(idx, eight);
 for(int t= steps - 1; t >= 0; --t) {
  const __m256i pre= t ? _mm256_loadu_si256((const __m256i*)(iv.data() + 1 + 8 * (t - 1))) : _mm256_set1_epi32(1);
  const __m256i r= mont8(cur, pre, mv, mi);
  _mm256_storeu_si256((__m256i*)(iv.data() + 1 + 8 * t), _mm256_min_epu32(r, _mm256_sub_epi32(r, mv)));
  cur= mont8(cur, idx, mv, mi);
  idx= _mm256_sub_epi32(idx, eight);
 }
 iv.resize(n), iv[0]= 0;
 return iv;
}
template <int... Ts, class F> void dispatch(int t, std::integer_sequence<int, Ts...>, F&& f) { ((t == Ts ? f(std::integral_constant<int, Ts>{}) : void()), ...); }
constexpr int TMAX= 15;
// 以下の seg_* の和は、次数の差の大きい項から足す。直前の値を使う項を最後に足すと、値が直列につながる計算が短くなる。
// h_i = (h_i の初期値) + Σ_{k<t} w_k h_{i - e_k} を [lo, hi) で求める (h は M 未満)。
template <int T, class Z> void seg_lin(u32* h, int lo, int hi, const int* e, const u32* w, int t, const Ar<Z>& ar) {
 if(lo >= hi) return;
 const int tt= T >= 0 ? T : t;
 if(e[0] == 1) {
  // 前の値は 4M 未満のまま次に渡し、M 未満に落とす引き算を、値が直列につながる計算から外す。
  const u32 w0= w[0], q0= ar.quo(w0);
  u32 prev= h[lo - 1];
  for(int i= lo; i < hi; ++i) {
   u32 rest;
   if constexpr(T >= 0) {
    u64 s= h[i];
    for(int k= T; --k > 0;) s+= u64(w[k]) * h[i - e[k]];
    rest= ar.sub2(ar.lazy(s));
   } else {
    u64 s= h[i];
    for(int k= 1, c= 0; k < tt; ++k) {
     s+= u64(w[k]) * h[i - e[k]];
     if(++c == TMAX - 1) s= ar.red(s), c= 0;
    }
    rest= ar.red(s);
   }
   prev= rest + ar.shoup(prev, w0, q0), h[i]= ar.sub1(ar.sub2(prev));
  }
 } else {
  for(int i= lo; i < hi; ++i) {
   u64 s= h[i];
   if constexpr(T >= 0) {
    for(int k= T; k-- > 0;) s+= u64(w[k]) * h[i - e[k]];
   } else {
    for(int k= 0, c= 0; k < tt; ++k) {
     s+= u64(w[k]) * h[i - e[k]];
     if(++c == TMAX - 1) s= ar.red(s), c= 0;
    }
   }
   h[i]= ar.red(s);
  }
 }
}
// i g_i = Σ_{k<t} b_k g_{i - e_k} を [lo, hi) で求める (g は M 未満、iv は 1/i)。
template <int T, class Z> void seg_exp(u32* g, const u32* iv, int lo, int hi, const int* e, const u32* b, int t, const Ar<Z>& ar) {
 if(lo >= hi) return;
 const int tt= T >= 0 ? T : t;
 auto sum= [&](int i, int k0) {
  u64 s= 0;
  for(int k= tt, c= 0; k-- > k0;) {
   s+= u64(b[k]) * g[i - e[k]];
   if(T < 0 && ++c == TMAX - 1) s= ar.lazy(s), c= 0;
  }
  return ar.lazy(s);
 };
 if(e[0] == 1) {
  // g_i = (b_0 / i) g_{i-1} + (Σ_{k≥1} b_k g_{i-e_k}) / i。直列につながるのは前の値との積 1 回だけ。前の値は 2M 未満のまま次に渡す。
  const u32 b0= b[0], q0= ar.quo(b0);
  u32 prev= g[lo - 1];
  for(int i= lo; i < hi; ++i) {
   const u32 ivi= iv[i], c= ar.shoup(ivi, b0, q0), d= ar.lazy(u64(sum(i, 1)) * ivi);
   prev= ar.sub2(ar.lazy(u64(prev) * c) + d), g[i]= ar.sub1(prev);
  }
 } else {
  for(int i= lo; i < hi; ++i) g[i]= ar.red(u64(sum(i, 0)) * iv[i]);
 }
}
// v_i = (Σ_k al_k v_{i-d_k}) / i - Σ_k c_k v_{i-d_k} を [lo, hi) で求める (下の solve_ode の漸化式)。
template <int T, class Z> void seg_ode(u32* v, const u32* iv, int lo, int hi, const int* d, const u32* c, const u32* al, int t, const Ar<Z>& ar) {
 if(lo >= hi) return;
 const int tt= T >= 0 ? T : t;
 auto sums= [&](int i, int k0, u32& A, u32& B) {
  u64 sa= 0, sb= 0;
  for(int k= tt, cnt= 0; k-- > k0;) {
   sa+= u64(al[k]) * v[i - d[k]], sb+= u64(c[k]) * v[i - d[k]];
   if(T < 0 && ++cnt == TMAX - 1) sa= ar.lazy(sa), sb= ar.lazy(sb), cnt= 0;
  }
  A= ar.lazy(sa), B= ar.sub2(ar.lazy(sb));  // A は 3M 未満、B は 2M 未満
 };
 if(d[0] == 1) {
  // v_i = (al_0 / i - c_0) v_{i-1} + (Σ_{k≥1} al_k v_{i-d_k}) / i - Σ_{k≥1} c_k v_{i-d_k}
  const u32 a0= al[0], q0= ar.quo(a0), c0= ar.M - c[0];
  u32 prev= v[lo - 1];
  for(int i= lo; i < hi; ++i) {
   u32 A, B;
   sums(i, 1, A, B);
   const u32 ivi= iv[i];
   const u32 gm= ar.sub2(ar.shoup(ivi, a0, q0) + c0);
   const u32 dl= ar.sub2(ar.lazy(u64(A) * ivi) + 2 * ar.M - B);
   prev= ar.sub2(ar.lazy(u64(prev) * gm) + dl), v[i]= ar.sub1(prev);
  }
 } else {
  for(int i= lo; i < hi; ++i) {
   u32 A, B;
   sums(i, 0, A, B);
   v[i]= ar.sub1(ar.sub2(ar.lazy(u64(A) * iv[i]) + 2 * ar.M - B));
  }
 }
}
// f の 0 でない項 (次数 < lim) を [from, ...) から集める。
template <class K> std::vector<std::pair<int, K>> terms(const std::vector<K>& f, int from, int lim) {
 std::vector<std::pair<int, K>> t;
 for(int i= from, e= std::min<int>(lim, int(f.size())); i < e; ++i)
  if(!(f[i] == K())) t.emplace_back(i, f[i]);
 return t;
}
template <class K> int min_deg(const std::vector<K>& f) {
 for(int i= 0; i < int(f.size()); ++i)
  if(!(f[i] == K())) return i;
 return -1;
}
// ZMod: h_i = init_i + Σ_k w_k h_{i - e_k} (0 ≤ i < n、h_0 = init_0)。
template <class Z> void run_lin(u32* h, int n, const std::vector<std::pair<int, Z>>& ts, const Ar<Z>& ar) {
 const int t= int(ts.size());
 std::vector<int> e(t);
 std::vector<u32> w(t);
 for(int k= 0; k < t; ++k) e[k]= ts[k].first, w[k]= ts[k].second.val();
 for(int j= 1; j <= t; ++j) {
  const int lo= e[j - 1], hi= j == t ? n : e[j];
  if(j <= TMAX) dispatch(j, std::make_integer_sequence<int, TMAX + 1>{}, [&](auto T) { seg_lin<T, Z>(h, lo, hi, e.data(), w.data(), j, ar); });
  else seg_lin<-1, Z>(h, lo, hi, e.data(), w.data(), j, ar);
 }
}
// u^a v^{b-1} の先頭 N+1 項を、u v を展開せずに 2 段の漸化式で求める (項の数の和に比例。今の Library の pw_mul_pw と同じ式)。
// p と q は u - 1、v - 1 の項。y = a v F、x = (u' / u) y の係数 (x の i 次は x_i に置く) とすると、
// x_k = Σ_p p_j (j y_{k-j} - x_{k-j})、F_k = (x_k + Σ_q b j q_j F_{k-j}) / k - Σ_q q_j F_{k-j}。
template <class K> void pw_mul_pw(K* f, const std::vector<std::pair<int, K>>& p, const std::vector<std::pair<int, K>>& q, K a, K b, int N) {
 f[0]= K(1);
 if constexpr(convolve_internal::is_zmod_v<K>) {
  const Ar<K> ar;
  u32* F= (u32*)f;
  const int s= int(p.size()), t= int(q.size());
  std::vector<u32> pj(s), pn(s), qb(t), qc(t);
  for(int k= 0; k < s; ++k) pj[k]= (p[k].second * K(p[k].first)).val(), pn[k]= (-p[k].second).val();
  for(int k= 0; k < t; ++k) qb[k]= (q[k].second * b * K(q[k].first)).val(), qc[k]= q[k].second.val();
  const auto iv= inverses<K>(N + 1);
  const u32 av= a.val(), aq= ar.quo(av);
  hvec x(N + 1), y(N + 1);
  x[0]= 0, y[0]= av;
  for(int k= 1, s1= 0, t1= 0; k <= N; ++k) {
   while(s1 < s && p[s1].first <= k) ++s1;
   while(t1 < t && q[t1].first <= k) ++t1;
   u64 X= 0, A= 0, B= 0;
   for(int h= 0; h < s1; ++h) {
    const int j= k - p[h].first;
    X+= u64(pj[h]) * y[j] + u64(pn[h]) * x[j];
    if(h % 7 == 6) X= ar.lazy(X);
   }
   x[k]= ar.red(X), A= x[k];
   for(int h= 0; h < t1; ++h) {
    const u32 v= F[k - q[h].first];
    A+= u64(qb[h]) * v, B+= u64(qc[h]) * v;
    if(h % 14 == 13) A= ar.lazy(A), B= ar.lazy(B);
   }
   const u32 Bk= ar.sub2(ar.lazy(B));
   F[k]= ar.sub1(ar.sub2(ar.lazy(u64(ar.lazy(A)) * iv[k]) + 2 * ar.M - Bk));
   y[k]= ar.sub1(ar.shoup(F[k] + Bk, av, aq));
  }
 } else {
  std::vector<K> x(N + 1, K()), y(std::max(N, 1), K());
  for(int i= 0, k= 1; i < N; i= k++) {
   for(auto&& [j, v]: q) {
    if(i < j) break;
    y[i]+= f[i - j] * v;
   }
   y[i]= (y[i] + f[i]) * a;
   for(auto&& [j, v]: p) {
    if(k < j) break;
    x[k]+= v * (y[k - j] * K(j) - x[k - j]);
   }
   f[k]= x[k];
   for(auto&& [j, v]: q) {
    if(k < j) break;
    f[k]+= v * (b * K(j) - K(k)) * f[k - j];
   }
   f[k]/= K(k);
  }
 }
}
// K の値として整数 m を作る (負でもよい)。
template <class K> K from_ll(long long m) {
 if constexpr(convolve_internal::is_zmod_v<K>) return K(m);
 else return m < 0 ? -K((unsigned long long)(-m)) : K((unsigned long long)m);
}
template <class K> K pow_ll(K a, long long k) {
 if(k < 0) a= K(1) / a, k= -k;
 K r= K(1);
 for(; k; k>>= 1, a*= a)
  if(k & 1) r*= a;
 return r;
}
// 項の列 (次数の昇順) から [from, lim) の項を取り出す。値が 0 の項は捨てる。
template <class K> std::vector<std::pair<int, K>> pick_terms(const std::vector<std::pair<int, K>>& t, int from, int lim) {
 std::vector<std::pair<int, K>> r;
 for(auto&& [j, v]: t) {
  if(j >= lim) break;
  if(j >= from && !(v == K())) r.emplace_back(j, v);
 }
 return r;
}
// 項の列から n 以上の次数の項を落とす。密な vector で受ける版は長さ n の vector しか見ないので、項の列でも同じ範囲にする。
// n = 0 でも 0 次の項は残す (密な vector で受ける版が 0 次の項を見るのと同じ)。
template <class K> std::vector<std::pair<int, K>> within(const std::vector<std::pair<int, K>>& t, int n) { return pick_terms(t, 0, n > 0 ? n : 1); }
// 項の列の最も低い次数の項 (値が 0 の項は飛ばす)。無ければ nullptr。
template <class K> const std::pair<int, K>* lowest_term(const std::vector<std::pair<int, K>>& t) {
 for(auto&& x: t)
  if(!(x.second == K())) return &x;
 return nullptr;
}
// 項の列の形 (次数は 0 以上で、狭義に増える) を確かめる。
template <class K> void check_terms(const std::vector<std::pair<int, K>>& t) {
 for(std::size_t k= 0; k < t.size(); ++k) {
  assert(t[k].first >= 0);
  assert(k == 0 || t[k - 1].first < t[k].first);
 }
}
// f / g の芯。ts は g の 1 次以上 (次数 < n) の項に -1/g0 を掛けたもの。
template <class K> std::vector<K> div_core(const std::vector<K>& f, const std::vector<std::pair<int, K>>& ts, K ig, int n) {
 if constexpr(convolve_internal::is_zmod_v<K>) {
  const Ar<K> ar;
  std::vector<K> res(n);  // 答えの置き場に直接書く (u32 の列として)
  u32* h= convolve_internal::raw(res);
  const auto x= ig.fixed();
  for(int i= 0; i < std::min<int>(n, int(f.size())); ++i) h[i]= (f[i] * x).val();
  if(!ts.empty()) run_lin<K>(h, n, ts, ar);
  return res;
 } else {
  std::vector<K> h(n, K());
  for(int i= 0; i < std::min<int>(n, int(f.size())); ++i) h[i]= f[i] * ig;
  for(int i= 1; i < n; ++i)
   for(auto&& [j, v]: ts) {
    if(i < j) break;
    h[i]+= v * h[i - j];
   }
  return h;
 }
}
// log f の芯。ts は f の 1 次以上 (次数 < n) の項。
template <class K> std::vector<K> log_core(std::vector<std::pair<int, K>> ts, int n) {
 if constexpr(convolve_internal::is_zmod_v<K>) {
  const Ar<K> ar;
  std::vector<K> res(n);
  if(ts.empty()) return res;
  u32* h= convolve_internal::raw(res);
  for(auto& [j, v]: ts) h[j]= (v * K(j)).val(), v= -v;
  run_lin<K>(h, n, ts, ar);
  const auto iv= inverses<K>(n);
  for(int i= 0; i < n; ++i) h[i]= ar.red(u64(h[i]) * iv[i]);
  return res;
 } else {
  std::vector<K> h(n, K());
  for(auto& [j, v]: ts) h[j]= v * K(j);
  for(int i= 1; i < n; ++i)
   for(auto&& [j, v]: ts) {
    if(i <= j) break;
    h[i]-= v * h[i - j];
   }
  for(int i= 1; i < n; ++i) h[i]/= K(i);
  if(n) h[0]= K();
  return h;
 }
}
// exp f の芯。ts は f の 1 次以上 (次数 < n) の項。
template <class K> std::vector<K> exp_core(std::vector<std::pair<int, K>> ts, int n) {
 if(n <= 0) return {};
 for(auto& [j, v]: ts) v*= K(j);
 if constexpr(convolve_internal::is_zmod_v<K>) {
  const Ar<K> ar;
  std::vector<K> res(n);
  res[0]= K(1);
  if(ts.empty()) return res;
  u32* g= convolve_internal::raw(res);
  g[0]= K(1).val();
  const int t= int(ts.size());
  std::vector<int> e(t);
  std::vector<u32> b(t);
  for(int k= 0; k < t; ++k) e[k]= ts[k].first, b[k]= ts[k].second.val();
  const auto iv= inverses<K>(n);
  for(int j= 1; j <= t; ++j) {
   const int lo= e[j - 1], hi= j == t ? n : e[j];
   if(j <= TMAX) dispatch(j, std::make_integer_sequence<int, TMAX + 1>{}, [&](auto T) { seg_exp<T, K>(g, iv.data(), lo, hi, e.data(), b.data(), j, ar); });
   else seg_exp<-1, K>(g, iv.data(), lo, hi, e.data(), b.data(), j, ar);
  }
  return res;
 } else {
  std::vector<K> g(n, K());
  g[0]= K(1);
  for(int i= 1; i < n; ++i) {
   for(auto&& [j, v]: ts) {
    if(i < j) break;
    g[i]+= v * g[i - j];
   }
   g[i]/= K(i);
  }
  return g;
 }
}
// w F' = z F、F(0) = 1 の F。冪、冪どうしの積、exp(f / g) は、どれも多項式 w (w(0) = 1) と z のこの形になる。
// 次数 e の項ごとに c = [x^e] w と al = [x^{e-1}] z + e c を持つと、F_i = (Σ_e al_e F_{i-e}) / i - Σ_e c_e F_{i-e}。
template <class K> struct OdeTerm {
 int e;
 K c, al;
};
// 次数の昇順に並べ、同じ次数の項をまとめる。
template <class K> void merge_terms(std::vector<OdeTerm<K>>& ts) {
 std::sort(ts.begin(), ts.end(), [](const OdeTerm<K>& a, const OdeTerm<K>& b) { return a.e < b.e; });
 std::size_t m= 0;
 for(std::size_t k= 0; k < ts.size(); ++k) {
  if(m && ts[m - 1].e == ts[k].e) ts[m - 1].c+= ts[k].c, ts[m - 1].al+= ts[k].al;
  else ts[m++]= ts[k];
 }
 ts.resize(m);
}
// F の先頭 L 項 (L >= 1) を F[o], ..., F[o + L - 1] に書く。ts は次数の昇順で、次数は L 未満。
template <class K> void solve_ode(std::vector<K>& F, int o, int L, const std::vector<OdeTerm<K>>& ts) {
 F[o]= K(1);
 if(ts.empty()) return;
 if constexpr(convolve_internal::is_zmod_v<K>) {
  const Ar<K> ar;
  u32* v= convolve_internal::raw(F) + o;  // 答えの置き場に直接書く
  const int t= int(ts.size());
  std::vector<int> d(t);
  std::vector<u32> c(t), al(t);
  for(int q= 0; q < t; ++q) d[q]= ts[q].e, c[q]= ts[q].c.val(), al[q]= ts[q].al.val();
  const auto iv= inverses<K>(L);
  for(int j= 1; j <= t; ++j) {
   const int lo= d[j - 1], hi= j == t ? L : d[j];
   if(j <= TMAX) dispatch(j, std::make_integer_sequence<int, TMAX + 1>{}, [&](auto T) { seg_ode<T, K>(v, iv.data(), lo, hi, d.data(), c.data(), al.data(), j, ar); });
   else seg_ode<-1, K>(v, iv.data(), lo, hi, d.data(), c.data(), al.data(), j, ar);
  }
 } else {
  K* v= F.data() + o;
  for(int i= 1; i < L; ++i) {
   K a= K(), b= K();
   for(auto&& [e, c, al]: ts) {
    if(i < e) break;
    a+= al * v[i - e], b+= c * v[i - e];
   }
   v[i]= a / K(i) - b;
  }
 }
}
// F[o], F[o + 1], ... に a を掛ける。
template <class K> void scale(std::vector<K>& F, int o, K a) {
 if(a == K(1)) return;
 if constexpr(convolve_internal::is_zmod_v<K>) {
  const auto fa= a.fixed();
  for(std::size_t i= o; i < F.size(); ++i) F[i]*= fa;
 } else
  for(std::size_t i= o; i < F.size(); ++i) F[i]*= a;
}
// u^kk の先頭 L 項を F[o..n) に書く (kk は体の元。u^kk の値は kk の多項式なので、
// 1/2 乗の平方根も kk = 1/2 として同じ芯で求まる)。ts は u - 1 の項で、次数は u の最も低い
// 次数を引き、値はその係数で割った後のもの。am は u の最も低い係数の kk 乗 (最後に全体へ掛ける)。
// w = u、z = kk u' なので、al = (kk + 1) e c。
template <class K> void pow_kernel(std::vector<K>& F, int o, int L, K kk, const std::vector<std::pair<int, K>>& ts, K am) {
 std::vector<OdeTerm<K>> t;
 for(auto&& [e, c]: ts) t.push_back({e, c, c * (kk + K(1)) * K(e)});
 solve_ode<K>(F, o, L, t);
 scale(F, o, am);
}
// 1 段の漸化式 solve_ode は、w と z を展開した項の数だけ掛ける。展開すると項が増えすぎるときは、展開しない 2 段の漸化式のほうが速い。
// 項の組の数 pairs が多すぎて、展開を試すだけで時間がかかるときは、はじめから 2 段にする。
inline bool can_expand(std::size_t pairs, int L) { return pairs <= std::size_t(std::min(L, 4096)); }
// exp(f / g) の芯。p、q は f と g - 1 の項で、g の最も低い次数 y を引き、1/g(y) を掛けた後のもの。
template <class K> std::vector<K> exp_of_div_core(const std::vector<std::pair<int, K>>& p, const std::vector<std::pair<int, K>>& q, int n) {
 std::vector<K> F(std::max(n, 0), K());
 if(n <= 0) return F;
 if(const std::size_t s= p.size(), t= q.size(); can_expand((s + t) * t, n)) {
  // w = g^2、z = f' g - f g' なので、f の i 次と g の j 次の積が z に入れる係数は i - j 倍。
  std::vector<OdeTerm<K>> ts;
  for(auto&& [i, u]: p) ts.push_back({i, K(), u * K(i)});
  for(std::size_t b= 0; b < t; ++b) {
   const auto [j, v]= q[b];
   ts.push_back({j, v + v, (v + v) * K(j)});
   for(std::size_t a= 0; a <= b; ++a)
    if(const int e= q[a].first + j; e < n) {
     const K c= a == b ? v * v : (v + v) * q[a].second;
     ts.push_back({e, c, c * K(e)});
    }
   for(auto&& [i, u]: p)
    if(i + j < n) ts.push_back({i + j, K(), u * v * from_ll<K>(i - j)});
  }
  merge_terms(ts);
  if(ts.size() <= 2 * s + 4 * t + 2) return solve_ode<K>(F, 0, n, ts), F;
 }
 F[0]= K(1);
 const int N= n - 1;
 if(N == 0) return F;
 std::vector<K> dF(N, K()), a(N, K()), b(N, K());
 auto step= [&](int i, K inv) {
  for(auto&& [j, v]: p) {
   if(i < j) break;
   b[i]+= v * F[i - j];
  }
  for(auto&& [j, v]: q) {
   if(i < j) break;
   a[i]-= v * (a[i - j] + b[i + 1 - j] * K(j));
   dF[i]-= v * dF[i - j];
  }
  for(auto&& [j, v]: p) {
   if(i + 1 < j) break;
   dF[i]+= v * K(j) * F[i + 1 - j];
  }
  F[i + 1]= (dF[i]+= a[i]) * inv;
 };
 if constexpr(convolve_internal::is_zmod_v<K>) {
  const auto iv= inverses<K>(n);  // 1/(i + 1) を係数ごとに割らずに表を引く
  for(int i= 0; i < N; ++i) step(i, K::raw(iv[i + 1]));
 } else {
  for(int i= 0; i < N; ++i) step(i, K(1) / K(i + 1));
 }
 return F;
}
// f^k g^l の芯。p、q は f - 1、g - 1 を f(0)、g(0) で割った後の項の列で、oo は f^k g^l の
// 最も低い次数、L = n - oo、a は f(0)^k g(0)^l。kk は k、ll1 は l + 1。
template <class K> std::vector<K> pow_mul_pow_core(const std::vector<std::pair<int, K>>& p, const std::vector<std::pair<int, K>>& q, K kk, K ll1, int oo, int L, K a, int n) {
 std::vector<K> F(std::max(n, 0), K());
 bool done= false;
 if(const std::size_t s= p.size(), t= q.size(); can_expand(s * t, L)) {
  // w = f g、z = k f' g + l f g' なので、f の i 次と g の j 次の積 c の項は al = ((k + 1) i + (l + 1) j) c。
  std::vector<OdeTerm<K>> ts;
  const K kk1= kk + K(1);
  for(auto&& [i, u]: p) ts.push_back({i, u, u * kk1 * K(i)});
  for(auto&& [j, v]: q) ts.push_back({j, v, v * ll1 * K(j)});
  for(auto&& [i, u]: p)
   for(auto&& [j, v]: q)
    if(i + j < L) ts.push_back({i + j, u * v, u * v * (kk1 * K(i) + ll1 * K(j))});
  merge_terms(ts);
  if(ts.size() <= s + t + 11) solve_ode<K>(F, oo, L, ts), done= true;
 }
 if(!done) pw_mul_pw<K>(F.data() + oo, p, q, kk, ll1, L - 1);
 scale(F, oo, a);
 return F;
}
}  // namespace sparse_fps_internal
namespace sparse_fps {
// f / g の先頭 n 項 (g は疎、g の最も低い次数の係数で割る。g(0) ≠ 0)。f は密でよい。
template <class K> std::vector<K> div(const std::vector<K>& f, const std::vector<K>& g, int n) {
 using namespace sparse_fps_internal;
 assert(!g.empty() && !(g[0] == K()));
 const K ig= K(1) / g[0];
 auto ts= terms(g, 1, n);
 for(auto& [j, v]: ts) v= -v * ig;
 return div_core<K>(f, ts, ig, n);
}
// g を 0 でない項の列 (次数の昇順) で受ける版。f は密でよい。
template <class K> std::vector<K> div(const std::vector<K>& f, const std::vector<std::pair<int, K>>& g, int n) {
 using namespace sparse_fps_internal;
 check_terms(g);
 const auto tg= within(g, n);
 const auto* g0= lowest_term(tg);
 assert(g0 != nullptr && g0->first == 0);
 const K ig= K(1) / g0->second;
 auto ts= pick_terms(tg, 1, n);
 for(auto& [j, v]: ts) v= -v * ig;
 return div_core<K>(f, ts, ig, n);
}
// 1 / f の先頭 n 項 (f(0) ≠ 0)。
template <class K> std::vector<K> inv(const std::vector<K>& f, int n) { return div<K>(std::vector<K>{K(1)}, f, n); }
// f を 0 でない項の列で受ける版。
template <class K> std::vector<K> inv(const std::vector<std::pair<int, K>>& f, int n) { return div<K>(std::vector<K>{K(1)}, f, n); }
// log f の先頭 n 項 (f(0) = 1)。h_i = i (log f)_i が h_i = i f_i - Σ_{k≥1} f_k h_{i-k} を満たすので、h を求めてから 1/i を掛ける。
template <class K> std::vector<K> log(const std::vector<K>& f, int n) {
 using namespace sparse_fps_internal;
 assert(!f.empty() && f[0] == K(1));
 return log_core<K>(terms(f, 1, n), n);
}
// f を 0 でない項の列で受ける版 (0 次の項は 1)。
template <class K> std::vector<K> log(const std::vector<std::pair<int, K>>& f, int n) {
 using namespace sparse_fps_internal;
 check_terms(f);
 const auto tf= within(f, n);
 const auto* c= lowest_term(tf);
 assert(c != nullptr && c->first == 0 && c->second == K(1));
 return log_core<K>(pick_terms(tf, 1, n), n);
}
// exp f の先頭 n 項 (f(0) = 0)。i g_i = Σ_k k f_k g_{i-k}。
template <class K> std::vector<K> exp(const std::vector<K>& f, int n) {
 using namespace sparse_fps_internal;
 assert(f.empty() || f[0] == K());
 if(n <= 0) return {};
 return exp_core<K>(terms(f, 1, n), n);
}
// f を 0 でない項の列で受ける版 (0 次の項を持たないこと)。
template <class K> std::vector<K> exp(const std::vector<std::pair<int, K>>& f, int n) {
 using namespace sparse_fps_internal;
 check_terms(f);
 const auto tf= within(f, n);
 const auto* c= lowest_term(tf);
 assert(c == nullptr || c->first != 0);
 if(n <= 0) return {};
 return exp_core<K>(pick_terms(tf, 1, n), n);
}
// f^k の先頭 n 項 (k は負でもよく、そのときは f(0) ≠ 0)。0^0 = 1。f = a x^e u (u(0) = 1) として u^k を v' u = k u' v の
// 漸化式で求める。u^k の係数は k の多項式なので、ZMod では k を法で割った余りでよい。
template <class K> std::vector<K> pow(const std::vector<K>& f, long long k, int n) {
 using namespace sparse_fps_internal;
 std::vector<K> F(std::max(n, 0), K());
 if(n <= 0) return F;
 if(k == 0) { F[0]= K(1); return F; }
 const int e0= min_deg(f);
 assert(!(e0 < 0 && k < 0));
 if(e0 < 0) return F;
 assert(!(e0 > 0 && k < 0));
 if(e0 > 0 && (unsigned long long)k > (unsigned long long)(n - 1) / e0) return F;
 const int o= int((long long)e0 * k), L= n - o;
 const K a0= f[e0], ia= K(1) / a0, am= pow_ll(a0, k);
 auto ts= terms(f, e0 + 1, e0 + L);
 for(auto& [j, v]: ts) j-= e0, v*= ia;
 pow_kernel<K>(F, o, L, from_ll<K>(k), ts, am);
 return F;
}
// f を 0 でない項の列で受ける版。
template <class K> std::vector<K> pow(const std::vector<std::pair<int, K>>& f, long long k, int n) {
 using namespace sparse_fps_internal;
 check_terms(f);
 const auto tf= within(f, n);
 std::vector<K> F(std::max(n, 0), K());
 if(n <= 0) return F;
 if(k == 0) { F[0]= K(1); return F; }
 const auto* lo= lowest_term(tf);
 const int e0= lo ? lo->first : -1;
 assert(!(e0 < 0 && k < 0));
 if(e0 < 0) return F;
 assert(!(e0 > 0 && k < 0));
 if(e0 > 0 && (unsigned long long)k > (unsigned long long)(n - 1) / e0) return F;
 const int o= int((long long)e0 * k), L= n - o;
 const K a0= lo->second, ia= K(1) / a0, am= pow_ll(a0, k);
 auto ts= pick_terms(tf, e0 + 1, e0 + L);
 for(auto& [j, v]: ts) j-= e0, v*= ia;
 pow_kernel<K>(F, o, L, from_ll<K>(k), ts, am);
 return F;
}
// f^k g^l の先頭 n 項 (k、l は負でもよく、負なら対応する f(0) か g(0) は 0 でない)。
template <class K> std::vector<K> pow_mul_pow(const std::vector<K>& f, long long k, const std::vector<K>& g, long long l, int n) {
 using namespace sparse_fps_internal;
 if(k == 0) return pow(g, l, n);
 if(l == 0) return pow(f, k, n);
 std::vector<K> F(std::max(n, 0), K());
 const int x= min_deg(f), y= min_deg(g);
 assert(!(x < 0 && k < 0) && !(y < 0 && l < 0));
 if(n <= 0 || x < 0 || y < 0) return F;
 const __int128 o= __int128(x) * k + __int128(y) * l;
 assert(o >= 0);
 if(o >= n) return F;
 const int oo= int(o), L= n - oo;
 const K p0= f[x], q0= g[y], ip= K(1) / p0, iq= K(1) / q0, a= pow_ll(p0, k) * pow_ll(q0, l);
 auto p= terms(f, x + 1, x + L), q= terms(g, y + 1, y + L);
 for(auto& [j, v]: p) j-= x, v*= ip;
 for(auto& [j, v]: q) j-= y, v*= iq;
 return pow_mul_pow_core<K>(p, q, from_ll<K>(k), from_ll<K>(l) + K(1), oo, L, a, n);
}
// f と g の両方を 0 でない項の列で受ける版。
template <class K> std::vector<K> pow_mul_pow(const std::vector<std::pair<int, K>>& f, long long k, const std::vector<std::pair<int, K>>& g, long long l, int n) {
 using namespace sparse_fps_internal;
 check_terms(f);
 check_terms(g);
 const auto tf= within(f, n), tg= within(g, n);
 if(k == 0) return pow(tg, l, n);
 if(l == 0) return pow(tf, k, n);
 std::vector<K> F(std::max(n, 0), K());
 const auto* lo_f= lowest_term(tf);
 const auto* lo_g= lowest_term(tg);
 const int x= lo_f ? lo_f->first : -1, y= lo_g ? lo_g->first : -1;
 assert(!(x < 0 && k < 0) && !(y < 0 && l < 0));
 if(n <= 0 || x < 0 || y < 0) return F;
 const __int128 o= __int128(x) * k + __int128(y) * l;
 assert(o >= 0);
 if(o >= n) return F;
 const int oo= int(o), L= n - oo;
 const K p0= lo_f->second, q0= lo_g->second, ip= K(1) / p0, iq= K(1) / q0, a= pow_ll(p0, k) * pow_ll(q0, l);
 auto p= pick_terms(tf, x + 1, x + L), q= pick_terms(tg, y + 1, y + L);
 for(auto& [j, v]: p) j-= x, v*= ip;
 for(auto& [j, v]: q) j-= y, v*= iq;
 return pow_mul_pow_core<K>(p, q, from_ll<K>(k), from_ll<K>(l) + K(1), oo, L, a, n);
}
// (f / g)^k の先頭 n 項。
template <class K> std::vector<K> pow_of_div(const std::vector<K>& f, const std::vector<K>& g, long long k, int n) { return pow_mul_pow(f, k, g, -k, n); }
template <class K> std::vector<K> pow_of_div(const std::vector<std::pair<int, K>>& f, const std::vector<std::pair<int, K>>& g, long long k, int n) { return pow_mul_pow(f, k, g, -k, n); }
// g^2 = f となる g の先頭 n 項を 1 つ。無ければ空の vector。K は ZMod (法は素数)。
template <class K> std::vector<K> sqrt(const std::vector<K>& f, int n) {
 static_assert(convolve_internal::is_zmod_v<K>, "sparse_fps::sqrt は ZMod だけ");
 using namespace sparse_fps_internal;
 std::vector<K> F(std::max(n, 0), K());
 const int e0= min_deg(f);
 if(e0 < 0 || n <= 0) return F;
 if(e0 & 1) return {};
 const long long s= sqrt_mod(f[e0].val(), K::mod());
 if(s < 0) return {};
 const int o= e0 / 2;
 if(o >= n) return F;
 const int L= n - o;
 const K ia= K(1) / f[e0], i2= K(1) / K(2);
 auto ts= terms(f, e0 + 1, e0 + L);
 for(auto& [j, v]: ts) j-= e0, v*= ia;
 pow_kernel<K>(F, o, L, i2, ts, K(s));
 return F;
}
// f を 0 でない項の列で受ける版。
template <class K> std::vector<K> sqrt(const std::vector<std::pair<int, K>>& f, int n) {
 static_assert(convolve_internal::is_zmod_v<K>, "sparse_fps::sqrt は ZMod だけ");
 using namespace sparse_fps_internal;
 check_terms(f);
 const auto tf= within(f, n);
 std::vector<K> F(std::max(n, 0), K());
 const auto* lo= lowest_term(tf);
 const int e0= lo ? lo->first : -1;
 if(e0 < 0 || n <= 0) return F;
 if(e0 & 1) return {};
 const long long s= sqrt_mod(lo->second.val(), K::mod());
 if(s < 0) return {};
 const int o= e0 / 2;
 if(o >= n) return F;
 const int L= n - o;
 const K ia= K(1) / lo->second, i2= K(1) / K(2);
 auto ts= pick_terms(tf, e0 + 1, e0 + L);
 for(auto& [j, v]: ts) j-= e0, v*= ia;
 pow_kernel<K>(F, o, L, i2, ts, K(s));
 return F;
}
// exp(f / g) の先頭 n 項 (g の最も低い次数を y として、f の最も低い次数は y より大きい)。今の Library の exp_of_div と同じ漸化式。
template <class K> std::vector<K> exp_of_div(const std::vector<K>& f, const std::vector<K>& g, int n) {
 using namespace sparse_fps_internal;
 const int x= min_deg(f), y= min_deg(g);
 assert(y >= 0 && (x < 0 || x > y));
 const int N= n - 1;
 const K iv= K(1) / g[y];
 auto p= terms(f, 0, N + y + 1), q= terms(g, y + 1, N + y + 1);
 for(auto& [j, v]: p) v*= iv, j-= y;
 for(auto& [j, v]: q) v*= iv, j-= y;
 return exp_of_div_core<K>(p, q, n);
}
// f と g の両方を 0 でない項の列で受ける版。
template <class K> std::vector<K> exp_of_div(const std::vector<std::pair<int, K>>& f, const std::vector<std::pair<int, K>>& g, int n) {
 using namespace sparse_fps_internal;
 check_terms(f);
 check_terms(g);
 const auto tf= within(f, n), tg= within(g, n);
 const auto* ly= lowest_term(tg);
 const auto* lx= lowest_term(tf);
 assert(ly != nullptr && (lx == nullptr || lx->first > ly->first));
 const int y= ly->first, N= n - 1;
 const K iv= K(1) / ly->second;
 auto p= pick_terms(tf, 0, N + y + 1), q= pick_terms(tg, y + 1, N + y + 1);
 for(auto& [j, v]: p) v*= iv, j-= y;
 for(auto& [j, v]: q) v*= iv, j-= y;
 return exp_of_div_core<K>(p, q, n);
}
}  // namespace sparse_fps
