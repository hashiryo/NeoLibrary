#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numeric>
#include <type_traits>
#include <vector>
#include "neo/base/core/util/simd.hpp"
#include "neo/base/ds/range/WaveletMatrix.hpp"
// 列 a について、区間 [l, r) の最長増加部分列 (LIS) の長さ (狭義) を答える。
// a が 0 以上 n 未満の順列なら、それをそのまま順列 p として使う。そうでなければ、値の昇順に添字を並べ、
// 同じ値どうしは後ろの添字を先にして番号を振り直した順列 p に直す (狭義の増加部分列の長さは変わらない)。
// LIS(p[l, r)) = (r - l) - #{i >= l : c[i] < r} となる組 (i, c[i]) (c[i] は無ければ n、どの c も高々 1 回) がある。
// 列 row を row[c[i]] = i + 1、残りを 0 と置くと
//   LIS(p[l, r)) = #{j in [0, r) : row[j] <= l} - l
// となるので、row を WaveletMatrix<int, false> に載せて数える。構築は O(n log^2 n)、1 回の query は O(log n)。
//
// c は値で分ける分割統治で求める。値の小さい半分の部分列と大きい半分の部分列について c を求め、2 つを単位 Monge の
// min-plus 積で合わせる (大きい値は小さい値の後ろにだけ続くので、LIS はどこかの位置で 2 つに分かれる)。要素が 2048 個以下に
// なったら、すべての左端の patience sorting を同時に進める O(n^2) の計算に切り替える (16 bit の値を 16 個ずつ回す)。
// 値で分ける方法は P. Gawrychowski, E. Gorbachev, T. Kociumaka, Core-Sparse Monge Matrix Multiplication
// (https://doi.org/10.4230/LIPIcs.ESA.2025.74)、実装は reinsirk の sirkit-cpp-library の Algorithm/Static_Range_LIS.cpp
// (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) による。問い合わせの形と作業領域の取り方を変えた。
namespace range_lis_internal {
using vi= std::vector<int>;
using u16= std::uint16_t;
using u32= std::uint32_t;
constexpr u32 LEAF= 2048, SMALL= 128;
// [f, l) を前から見て、各要素を、手前で押し出された値の最大 d と比べ、小さいほうを残して大きいほうを次へ送る。最後の d を返す。
inline u16 push_out(u16* f, u16* l) {
 u16 d= 0;
#ifdef NEO_SIMD
 __m256i carry= _mm256_setzero_si256();
 const __m256i last= _mm256_set1_epi16(0x0f0e);
 for(; l - f >= 16; f+= 16) {
  const __m256i x= _mm256_loadu_si256((const __m256i*)f);
  __m256i p= _mm256_max_epu16(x, _mm256_slli_si256(x, 2));  // 128 bit の中の、先頭からの最大
  p= _mm256_max_epu16(p, _mm256_slli_si256(p, 4));
  p= _mm256_max_epu16(p, _mm256_slli_si256(p, 8));
  const __m256i low= _mm256_shuffle_epi8(_mm256_permute2x128_si256(p, p, 0x08), last);  // 下半分の最大を上半分に
  const __m256i before= _mm256_max_epu16(_mm256_max_epu16(_mm256_slli_si256(p, 2), low), carry);
  _mm256_storeu_si256((__m256i*)f, _mm256_min_epu16(x, before));
  p= _mm256_max_epu16(p, low);
  carry= _mm256_max_epu16(carry, _mm256_shuffle_epi8(_mm256_permute2x128_si256(p, p, 0x11), last));
 }
 d= u16(_mm256_extract_epi16(carry, 0));
#endif
 for(; f != l; ++f) {
  const u16 x= *f;
  *f= std::min(x, d), d= std::max(x, d);
 }
 return d;
}
// 長さ n <= LEAF の順列 p の c。t[v] は、左端がこれより小さいとき値 v が patience sorting の末尾に残っている、という境目。
inline void leaf(const u32* p, u32* c, u32 n) {
 std::array<u16, LEAF> t;
 std::fill_n(t.begin(), n, u16(0)), std::fill_n(c, n, n);
 u32 end= 0;
 for(u32 i= 0; i < n; ++i) {
  const u32 v= p[i];
  t[v]= u16(i + 1), end= std::max(end, v + 1);
  if(const u16 d= push_out(t.data() + v + 1, t.data() + end)) c[d - 1]= i;
 }
}
// 順列の単位 Monge の積 (seaweed の積) の、n <= SMALL の形。b を隣どうしの交換で整列し、その順に a の列を交換する。
inline void small_product(const u32* a, const u32* b, u32* c, u32 n) {
 std::array<u32, SMALL> x, y;
 for(u32 i= 0; i < n; ++i) x[a[i]]= i, y[i]= b[i];
 for(u32 i= 1; i < n; ++i) {
  const u32 v= y[i];
  u32 j= i;
  for(; j && y[j - 1] > v; --j) {
   const u32 p= x[j - 1], q= x[j];
   y[j]= y[j - 1], x[j - 1]= std::max(p, q), x[j]= std::min(p, q);
  }
  y[j]= v;
 }
 for(u32 i= 0; i < n; ++i) c[x[i]]= i;
}
// 順列 a と b の積を c に書く。順列 p は D(i, j) = #{x >= i : p[x] < j} という行列を表し、積はその min-plus 積。
// work は 10 n + 200 個。真ん中の添字で 2 つに分けて解き、2 つの答えのどちらを使うかの境目を、行ごとに右から追って合わせる。
inline void product(const u32* a, const u32* b, u32* c, u32 n, u32* work) {
 const auto identity= [&](const u32* p) {
  for(u32 i= 0; i < n; ++i)
   if(p[i] != i) return false;
  return true;
 };
 if(identity(a)) return void(std::copy_n(b, n, c));
 if(identity(b)) return void(std::copy_n(a, n, c));
 if(n <= SMALL) return small_product(a, b, c, n);
 const u32 h= n / 2;
 u32 *const inv= work, *const x= inv + n, *const y= x + n, *const row= y + n, *const col= row + n;
 for(u32 i= 0, p= 0, q= h; i < n; ++i) {
  const bool up= a[i] >= h;
  u32& j= up ? q : p;
  row[j]= i, x[j]= a[i] - up * h, inv[b[i]]= i, ++j;
 }
 for(u32 j= 0, p= 0, q= h; j < n; ++j) {
  const bool up= inv[j] >= h;
  u32& k= up ? q : p;
  col[k]= j, y[inv[j]]= k - up * h, ++k;
 }
 product(x, y, c, h, work + 5 * n), product(x + h, y + h, c + h, n - h, work + 5 * n);
 for(u32 i= 0; i < n; ++i) {
  const u32 r= row[i], k= col[(i < h ? 0 : h) + c[i]];
  x[r]= k, y[k]= r;  // x: 行から列、y: 列から行 (元の番号)
 }
 for(u32 i= 0, d= 0, k= n; i < n; ++i) {  // d: 行 i、列 k での 2 つの答えの差
  const bool low= a[i] < h;
  d+= low != (x[i] < k);
  while(d) {
   const bool drop= (inv[k - 1] < h) == (y[k - 1] > i);
   if(d <= u32(drop)) break;
   d-= drop, --k;
  }
  const u32 e= d ? k - 1 : n;
  c[i]= low ? std::min(x[i], e) : std::max(x[i], e);
 }
}
// 点の欠けた (値が n の行がある) a と b の積。欠けた行と列に点を補って、順列の積にする。補うと長さは 2 n 以下。buf は 28 n + 200 個。
inline void partial_product(const u32* a, const u32* b, u32* c, u32 n, u32* buf) {
 u32 ea= 0, eb= 0;
 for(u32 i= 0; i < n; ++i) ea+= a[i] == n, eb+= b[i] == n;
 const u32 e= ea + eb, w= n + e;
 u32 *const ha= buf, *const hb= ha + n, *const fa= hb + n, *const fb= fa + w, *const fc= fb + w;
 std::fill_n(ha, 2 * n, 0);
 for(u32 i= 0; i < n; ++i) {
  if(a[i] < n) ha[a[i]]= 1;
  if(b[i] < n) hb[b[i]]= 1;
 }
 std::iota(fa, fa + eb, 0u);
 u32 p= eb, q= 0;
 for(u32 j= 0; j < n; ++j) {
  if(!ha[j]) fa[p++]= eb + j;
  if(!hb[j]) fb[q++]= j;
 }
 for(u32 i= 0, x= eb + n, y= n; i < n; ++i) fa[p++]= a[i] == n ? x++ : eb + a[i], fb[q++]= b[i] == n ? y++ : b[i];
 std::iota(fb + q, fb + w, n + eb);
 product(fa, fb, fc, w, fc + w);
 for(u32 i= 0; i < n; ++i) c[i]= std::min(fc[e + i], n);
}
// 長さ n の順列 p の c。work は 7 n 個、buf は 28 n + 200 個。
inline void solve(const u32* p, u32* c, u32 n, u32* work, u32* buf) {
 if(n <= LEAF) return leaf(p, c, n);
 const u32 h= n / 2;
 u32 *const g= work, *const pos= g + n, *const part= pos + n, *const rest= part + n;
 for(u32 i= 0, x= 0, y= h; i < n; ++i) {
  const bool up= p[i] >= h;
  u32& j= up ? y : x;
  g[j]= p[i] - up * h, pos[j]= i, ++j;
 }
 solve(g, part, h, rest, buf), solve(g + h, part + h, n - h, rest, buf);
 // 部分列に無い位置 i は、組 (i, i) を持つとみなす。
 u32 *const lo= g, *const hi= rest;
 std::iota(lo, lo + n, 0u), std::iota(hi, hi + n, 0u);
 for(u32 i= 0; i < h; ++i) lo[pos[i]]= part[i] == h ? n : pos[part[i]];
 for(u32 i= h; i < n; ++i) hi[pos[i]]= part[i] == n - h ? n : pos[h + part[i]];
 partial_product(lo, hi, c, n, buf);
}
// 順列 p の row。前からの最大値が位置と一致する所で切ると、そこをまたぐ値の大小は決まっているので、切れ目ごとに解ける。
inline vi make_row(const vi& p) {
 const u32 n= u32(p.size());
 vi row(n);
 std::vector<u32> q, c;
 std::unique_ptr<u32[]> work;  // 初期化しないので、使わない分はメモリに載らない
 std::size_t cap= 0;
 for(u32 s= 0, i= 0, mx= 0; i < n; ++i) {
  mx= std::max(mx, u32(p[i]));
  if(mx != i) continue;
  const u32 m= i + 1 - s;
  if(m > 1) {
   q.resize(m), c.resize(m);
   if(m > LEAF && cap < m) cap= m, work.reset(), work.reset(new u32[35 * cap + 200]);
   for(u32 j= 0; j < m; ++j) q[j]= u32(p[s + j]) - s;
   solve(q.data(), c.data(), m, work.get(), work.get() + 7 * cap);
   for(u32 j= 0; j < m; ++j)
    if(c[j] < m) row[s + c[j]]= int(s + j + 1);
  }
  s= i + 1;
 }
 return row;
}
// 列 a を、狭義の増加部分列の長さが変わらない順列 p に直す。a が 0 以上 n 未満の値の順列ならそのまま
// (値を番号として使い、振り直さない)。そうでなければ、値の昇順に添字を並べ、同じ値どうしは後ろの添字を
// 先にして、並べた順に 0 から番号を振る。同じ値の前にあるものほど大きい番号になるので、同じ値の 2 つが
// 同時に増加部分列へ入ることはない。整数でない型は、順列かを見ずに必ず並べ替える。
template <class T> inline vi to_permutation(const std::vector<T>& a) {
 const int n= (int)a.size();
 vi p(n);
 if constexpr(std::is_integral_v<T> && sizeof(T) <= sizeof(long long)) {
  bool is_permutation= true;
  std::vector<char> seen(n, false);
  for(int i= 0; i < n; ++i) {
   const long long v= (long long)a[i];
   if(v < 0 || v >= (long long)n || seen[(int)v]) {
    is_permutation= false;
    break;
   }
   seen[(int)v]= true;
  }
  if(is_permutation) {
   for(int i= 0; i < n; ++i) p[i]= (int)a[i];
   return p;
  }
 }
 vi ord(n);
 std::iota(ord.begin(), ord.end(), 0);
 std::sort(ord.begin(), ord.end(), [&](int i, int j) { return a[i] == a[j] ? i > j : a[i] < a[j]; });
 for(int k= 0; k < n; ++k) p[ord[k]]= k;
 return p;
}
}  // namespace range_lis_internal
class RangeLIS {
 WaveletMatrix<int, false> wm_;
public:
 // a は任意の列 (整数に限らず、== と < を持つ型ならよい)。0 以上 n 未満の順列ならそのまま使い、
 // そうでなければ range_lis_internal::to_permutation で順列に直してから作る。
 template <class T> explicit RangeLIS(const std::vector<T>& a): wm_(range_lis_internal::make_row(range_lis_internal::to_permutation(a))) {}
 // a[l, r) の最長増加部分列の長さ (狭義)。0 <= l <= r <= N。
 [[gnu::always_inline]] int query(int l, int r) const { return wm_.count_le(0, r, l) - l; }
};
