---
title: 線形写像の最小多項式
documentation_of: ../../neo/algo/compute/linalg/MinimalPolynomial.hpp
---

線形写像 $M$ とベクトル $b$ について、$b$ の $M$ に関する最小多項式と、$M^k b$ を求めます。

```cpp
template <class T, class LinMap> class MinimalPolynomial;
template <class T, class LinMap> T linear_map_det(const LinMap& M, int n);
```

`T` は体の元の型 (`ZMod` などで、法は素数) です。`LinMap` は `std::vector<T>` を受けて `std::vector<T>` を返すもの (ラムダなど) で、$M$ をベクトルに掛ける操作を表します。$b$ の大きさを $n$ とします。

```cpp
using Z = ZMod<998244353>;
int n = mat.height();
std::vector<Z> b(n);
b[0] = 1;
auto f = [&](const std::vector<Z>& v) {  // M をベクトルに掛ける
 std::vector<Z> r(n);
 for (int i = 0; i < n; ++i)
  for (int j = 0; j < n; ++j) r[i] += mat[i][j] * v[j];
 return r;
};
MinimalPolynomial mp(f, b);                 // 最小多項式を求める。f は 2n + 1 回呼ばれる
std::vector<Z> v = mp.pow(1000000000000000000ull);  // M^k b
std::size_t d = mp.degree();
// mp[0], mp[1], ..., mp[d] が最小多項式の係数 (定数項から並び、mp[d] = 1)
```

最小多項式は、係数を定数項から並べた `std::vector<T>` と同じ順で読めます (`mp[i]`、`mp.begin()` から `mp.end()`)。`degree()` は多項式の次数で、最高次の係数は 1 です。`pow(k)` は `k < n` なら構築で覚えた $M^k b$ を返し、それより大きければ $x^k$ を最小多項式で割った余りから組みます。

`linear_map_det<Z>(M, n)` は、$n \times n$ の行列が表す線形写像の行列式です。

## 中身

Wiedemann の方法です。乱択のベクトル $a$ との内積の列 $s_i = a^T M^i b$ ($i < 2n + 2$) に Berlekamp–Massey の方法 (`neo/algo/compute/poly/berlekamp_massey.hpp`) をかけ、$b$ の最小多項式 $f$ を得ます。$a$ がクリロフ空間 $\mathrm{span}(b, Mb, \dots)$ を分けないと、$f$ は真の最小多項式を割り切ります。法を $p$、クリロフ空間の次元を $d$ として、1 回あたり $p^{-d}$ 程度の確率で起きます。そのときは `pow` の答えも変わりうるので、やり直すなら呼ぶ側で作り直してください (この型は乱択をやり直す口を持ちません)。

$M^k b$ は、$x^k$ を最小多項式で割った余りの係数 $r_i$ で $M^k b = \sum_i r_i M^i b$ と組みます。余りは、最小多項式を反転した多項式 $\mathrm{rev}(x) = x^L f(1/x)$ の逆数の係数の窓を上の位から送る Bostan–Mori の方法で $O(L^2 \log k)$ にします。

構築の時間は `LinMap` の呼び出し $2n + 1$ 回と $O(n^2)$、記憶域は $O(n^2)$ です。`pow` は $k \ge n$ のとき $O(n^2 + L^2 \log k)$ です。

`linear_map_det` は、乱択の対角行列 $D$ を右から掛けた $MD$ の最小多項式の定数項から、$\det(MD) = (-1)^n f(0)$、$\det(M) = \det(MD) / \det(D)$ で求めます。乱択がはずれると、$M$ が正則でも 0 やほかの値を返しうるので (1 回あたり $n^2 / p$ 程度)、値の確かさが要るときは呼ぶ側でやり直してください。
