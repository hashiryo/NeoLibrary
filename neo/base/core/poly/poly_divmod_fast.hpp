#pragma once
// 多項式の商と余り (fast)。a = q b + r、deg r < deg b。K は体で、b の先頭の係数は 0 でないこと。
// q の係数を逆順にしたものは rev(a) / rev(b) の先頭 deg a - deg b + 1 項で、fps.hpp の割り算で作る。余りは a - q b の deg b 未満の部分。
// 余りの次数は deg b 未満と分かっているので、核が変換の口を持てば、余りは deg b 以上の 2 冪の長さ L の巡回の積で求める。
// (a - q b) mod (x^L - 1) の j 次 (j < deg b) は、L 以上の項がどれも 0 (そこでは a と q b が等しい) なので、余りの j 次そのものになる。
// a が L + 1 項以下で deg b が L / 2 を超えるときは、長さ L / 2 の積 2 回で足りる。1 回は mod x^{L/2} - 1 で、余りの上と下が重なって出る。もう 1 回は q と b の窓の積で、余りの L / 2 次から上だけを求める。
// 多項式は係数の vector (k 次の係数が [k]) で、末尾の 0 は取り除いて返す (0 は空の vector)。素朴な版は poly_divmod.hpp。
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/spectrum.hpp"
#include "neo/base/core/poly/elementwise.hpp"
#include "neo/base/core/poly/fps.hpp"

namespace poly_divmod_fast_internal {
// w = s[0..n) mod (x^L - 1)。
template <bool SIMD, class K> void wrap(const K* s, int n, int L, K* w) {
 std::copy(s, s + std::min(n, L), w), std::fill(w + std::min(n, L), w + L, K());
 for (int i= L; i < n; i+= L) add_sub<SIMD>(w, std::min(L, n - i), w, s + i, nullptr);
}
// a (n 項) = q (k 項) b (d + 1 項) + r の r (d 項) を求める。n = k + d。
template <class Conv, class K> void remainder(const K* a, int n, const K* b, int d, const K* q, int k, K* r) {
 using S= Spectrum<Conv, K>;
 constexpr bool SIMD= fps::fps_internal::lanes<Conv, K>;
 if constexpr (S::TRANS) {
  int L= 32;
  while (L < d) L*= 2;
  // 商が短いときは、範囲の積 (核が素朴な積に回す) のほうが速い。
  if (k >= 60 && (K::mod() - 1) % unsigned(L) == 0) {
   const bool split= L > 32 && n - 1 <= L;
   if (split) L/= 2;
   typename S::Area area(L, 3);
   S Q= area[0], T= area[1];
   K *w= area[2].data(), *t= T.data();
   wrap<SIMD>(q, k, L, t), Q.assign(t, L, L), wrap<SIMD>(a, n, L, w);
   if (split) {  // r の [L, d)。q b の [L, d) には、b の L - k + 1 次から上だけが届く
    const int s= L - k + 1;
    const K* y= T.times(b + s, d - s, Q, L, L - s, d - s);
    add_sub<SIMD>(r + L, d - L, a + L, nullptr, y), add_sub<SIMD>(w, d - L, w, nullptr, r + L);
   }
   wrap<SIMD>(b, d + 1, L, t), T.times(t, L, Q, L, 0, L);
   return add_sub<SIMD>(r, std::min(d, L), w, nullptr, t);
  }
 }
 convolve_range<Conv>(b, d + 1, q, k, 0, d, r);
 add_sub<SIMD>(r, d, a, nullptr, r);
}
}  // namespace poly_divmod_fast_internal

template <class Conv= convolve_internal::Auto, class K>
std::pair<std::vector<K>, std::vector<K>> poly_divmod_fast(const std::vector<K>& a, const std::vector<K>& b) {
 int n= int(a.size()), m= int(b.size());
 while (n && a[n - 1] == K()) --n;
 while (m && b[m - 1] == K()) --m;
 assert(m > 0);
 if (n < m) return {std::vector<K>(), std::vector<K>(a.begin(), a.begin() + n)};
 const int d= m - 1, k= n - d, nb= std::min(m, k);  // 余りと商の項の数。商の先頭の係数は a の先頭 / b の先頭で 0 でない
 std::vector<K> q(k), r(d);
 {
  fps::fps_internal::Buf<K> w(k + nb);  // rev(a) の先頭 k 項と rev(b) の先頭 nb 項
  std::reverse_copy(a.begin() + d, a.begin() + n, w.begin()), std::reverse_copy(b.begin() + (m - nb), b.begin() + m, w.begin() + k);
  fps::fps_internal::div_to<Conv>(w.data(), k, w.data() + k, nb, k, q.data());
 }
 std::reverse(q.begin(), q.end());
 if (d > 0) poly_divmod_fast_internal::remainder<Conv>(a.data(), n, b.data(), d, q.data(), k, r.data());
 while (!r.empty() && r.back() == K()) r.pop_back();
 return {std::move(q), std::move(r)};
}
