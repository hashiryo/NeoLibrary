#pragma once
// 合成の逆。f(0) = 0、f'(0) != 0 の f に対して、f(g) = g(f) = x (mod x^n) となる g の先頭 n 項を返す。
// f を f'(0) で割って f = x + ... とし、m = n - 1 として、Lagrange 反転の鏡像の形
//   m [x^m] f(x)^i = [x^{m-i}] i (g(x)/x)^{-m}   (i = 1, ..., m)
// を使う。左辺の [x^m] f^i は、power projection (compose.hpp) で全部の i についてまとめて求まる。
// 右辺から (g/x)^{-m} が出るので、-1/m 乗 (fps::pow) で g/x に戻し、x を掛けて正規化を戻す。手間は O(M(n) log n) (M は畳み込みの手間)。
// 出典: noshi91「合成逆関数の O(N log^2 N)」https://noshi91.hatenablog.com/entry/2024/03/16/224034
// 核はテンプレート引数 Conv で受け、省くと既定の核になる。K は素数体の元で、-1/m 乗の指数に法を読むので mod() が要る (ZMod なら満たす)。
#include <cassert>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/nt/inverse_table.hpp"
#include "neo/base/core/poly/compose.hpp"
#include "neo/base/core/poly/fps.hpp"

// f の合成の逆 g の先頭 n 項 (g[0] = 0)。f(0) = 0、f'(0) != 0。
template <class Conv= convolve_internal::Auto, class K> std::vector<K> compose_inv(const std::vector<K>& f, int n) {
 assert(n >= 1 && !f.empty() && f[0] == K());
 std::vector<K> g(n);
 if (n == 1) return g;
 assert(int(f.size()) >= 2 && f[1] != K());
 const int m= n - 1;
 const K c= f[1].inv();
 std::vector<K> h(n), w(n);
 for (int i= 1; i < n && i < int(f.size()); ++i) h[i]= f[i] * c;
 w[m]= K(1);
 const std::vector<K> a= power_projection<Conv>(h, w, n), iv= inverse_table<K>(n);
 std::vector<K> p(m);
 for (int i= 1; i <= m; ++i) p[m - i]= K(m) * a[i] * iv[i];
 const unsigned long long e= K::mod() - K(m).inv().val();
 const std::vector<K> q= fps::pow<Conv>(p, e, m);
 K s= K(1);
 for (int i= 1; i < n; ++i) s*= c, g[i]= q[i - 1] * s;
 return g;
}
