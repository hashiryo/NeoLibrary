#pragma once
// 2 変数の形式的冪級数の逆元。f(x, y) の 1/f を mod (x^n, y^m) で求める (f[0] != 0)。
// f と答えは行優先 (i * m + j が x^i y^j の係数) の n * m 個。
// 全次数 i + j について Newton 法 g <- 2g - g^2 f を回す。g が全次数 len まで正しいとき、
// 段の幅を 2len にすると、2g - g^2 f は len 次未満で g に一致し、[len, 2len) が新しい値になる
// (g の台は len 次未満なので、この帯では 2g = 0)。段は len を倍にしながら n + m - 1 まで。
// 積は多変数の畳み込み (convolve.hpp の multivariate_convolve) を (min(n, 2len), min(m, 2len)) で切り詰めて使う。
// 多変数の畳み込みの添字は最初の次元が速いので、行優先の配列とは dim の順を入れ替える。
// 手間は O(M(nm) log(nm))。n = 1 と m = 1 は 1 変数の fps::inv に落とす。
// 核は dft / idft を持つ単独の NTT (ntt.hpp の Ntt など) をテンプレート引数で受ける。K は法がコンパイル時に決まった ZMod。
#include <algorithm>
#include <cassert>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/multivariate.hpp"
#include "neo/base/core/convolve/ntt.hpp"
#include "neo/base/core/poly/fps.hpp"

// f は行優先で n * m 個。1/f を行優先で n * m 個返す。
template <class Ntt, class K>
std::vector<K> inv_2d(const std::vector<K>& f, int n, int m) {
 assert(n >= 1 && m >= 1 && int(f.size()) == std::size_t(n) * m && f[0] != K());
 // 1 変数の形は、そのまま 1 変数の逆元に落とす (全次数の Newton を回すより速い)。
 if (n == 1) return fps::inv<Ntt>(f, m);
 if (m == 1) {
  std::vector<K> f1(n);
  for (int i= 0; i < n; ++i) f1[i]= f[std::size_t(i) * m];
  return fps::inv<Ntt>(f1, n);
 }
 std::vector<K> g(1, f[0].inv());
 int gx= 1, gy= 1;
 for (int len= 1; len < n + m - 1; len<<= 1) {
  const int nx= std::min(n, 2 * len), ny= std::min(m, 2 * len);
  std::vector<K> gp(std::size_t(nx) * ny, K()), fp(std::size_t(nx) * ny, K());
  for (int i= 0; i < gx; ++i)
   for (int j= 0; j < gy; ++j) gp[std::size_t(i) * ny + j]= g[std::size_t(i) * gy + j];
  for (int i= 0; i < nx; ++i)
   for (int j= 0; j < ny; ++j) fp[std::size_t(i) * ny + j]= f[std::size_t(i) * m + j];
  // 多変数の畳み込みの添字は最初の次元が速い (j + i * ny)。行優先の (i, j) と合わせて {ny, nx}。
  const std::vector<int> dim{ny, nx};
  const std::vector<K> gg= multivariate_convolve<Ntt>(dim, gp, gp);
  const std::vector<K> ggf= multivariate_convolve<Ntt>(dim, gg, fp);
  std::vector<K> ng(std::size_t(nx) * ny, K());
  for (int i= 0; i < nx; ++i)
   for (int j= 0; j < ny; ++j) {
    const std::size_t o= std::size_t(i) * ny + j;
    if (i + j < len) ng[o]= gp[o];
    else if (i + j < 2 * len) ng[o]= -ggf[o];
   }
  g= std::move(ng), gx= nx, gy= ny;
 }
 return g;
}
