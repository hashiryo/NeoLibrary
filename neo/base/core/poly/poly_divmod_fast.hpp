#pragma once
// 多項式の商と余り (fast)。a = q b + r、deg r < deg b。K は体で、b の先頭の係数は 0 でないこと。
// q の係数を逆順にしたものは rev(a) / rev(b) の先頭 deg a - deg b + 1 項で、fps::div で作る。余りは a - q b の deg b 未満の部分。
// 余りの次数は deg b 未満と分かっているので、核が変換の口を持てば、余りは長さ L (deg b 以上の 2 冪) の巡回の積で求める。
// (a - q b) mod (x^L - 1) の j 次 (j < deg b) は、L 以上の項がどれも 0 (そこでは a と q b が等しい) なので、余りの j 次そのものになる。
// 多項式は係数の vector (k 次の係数が [k]) で、末尾の 0 は取り除いて返す (0 は空の vector)。素朴な版は poly_divmod.hpp。
#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/poly/fps.hpp"
#include "neo/base/core/util/trim.hpp"

namespace poly_divmod_fast_internal {
using trim_internal::trim;
}  // namespace poly_divmod_fast_internal

template <class Conv= convolve_internal::Auto, class K>
std::pair<std::vector<K>, std::vector<K>> poly_divmod_fast(const std::vector<K>& a, const std::vector<K>& b) {
 using poly_divmod_fast_internal::trim;
 std::vector<K> aa= a, bb= b;
 trim(aa), trim(bb);
 assert(!bb.empty());
 const int n= int(aa.size()), m= int(bb.size());
 if (n < m) return {std::vector<K>(), aa};
 const int k= n - m + 1;  // 商の項の数 (先頭の係数は a の先頭 / b の先頭で 0 でない)
 // rev(a) の先頭 k 項と rev(b) (m 項)。rev(a) / rev(b) の先頭 k 項が、q の係数の逆順。
 std::vector<K> ar(k), br(m);
 for (int i= 0; i < k; ++i) ar[i]= aa[n - 1 - i];
 for (int i= 0; i < m; ++i) br[i]= bb[m - 1 - i];
 const std::vector<K> qr= fps::div<Conv>(ar, br, k);
 std::vector<K> q(qr.rbegin(), qr.rend());
 // r = a - q b の deg b 未満の部分 (deg b = m - 1)。
 std::vector<K> r;
 const int rlen= std::min(n, m - 1);
 if (rlen > 0) {
  r.resize(rlen);
  using Kern= kernel_t<Conv, K>;
  bool done= false;
  if constexpr (convolve_internal::has_transform<Kern, K>) {
   int L= 16, l= 16;
   while (L < m - 1) L*= 2;
   while (l < n) l*= 2;
   // 範囲の積の巡回の長さは n 以上の 2 冪なので、L がそれより短いときだけ回す。商が短いときは、範囲の積 (素朴な積に回る) のほうが速い。
   if (L < l && k >= 60 && (K::mod() - 1) % unsigned(L) == 0) {
    std::vector<K> fb(L), fq(L);
    for (int i= 0; i < m; ++i) fb[i & (L - 1)]+= bb[i];
    for (int i= 0; i < k; ++i) fq[i & (L - 1)]+= q[i];
    Kern::forward(fb.data(), L), Kern::forward(fq.data(), L), Kern::mul(fb.data(), fb.data(), fq.data(), L), Kern::inverse(fb.data(), L);
    for (int i= 0; i < rlen; ++i) r[i]= K() - fb[i];
    for (int i= 0; i < n; ++i)
     if ((i & (L - 1)) < rlen) r[i & (L - 1)]+= aa[i];
    done= true;
   }
  }
  if (!done) {
   std::vector<K> bq(rlen);
   convolve_range<Conv>(bb.data(), m, q.data(), k, 0, rlen, bq.data());
   for (int i= 0; i < rlen; ++i) r[i]= aa[i] - bq[i];
  }
  trim(r);
 }
 return {std::move(q), std::move(r)};
}
