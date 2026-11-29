---
title: 1 次式の行列の行列式
documentation_of: ../../neo/algo/compute/linalg/det_of_first_degree_poly_mat.hpp
---

$x$ を変数とする 1 次式の行列 $M_0 + x M_1$ の行列式を、$x$ の多項式として求めます。行列式が 0 の多項式のときは、長さ $n + 1$ の 0 の列を返します。

```cpp
template <class T> std::vector<T> det_of_first_degree_poly_mat(Matrix<T> M0, Matrix<T> M1);
```

返す値は係数 $p_0, p_1, \ldots, p_n$ の列で、$\det(M_0 + x M_1) = \sum_{i=0}^{n} p_i x^i$ です。次数は $n$ 以下なので、$p_n$ は 0 のことがあります。`T` は体で、`ZMod` なら法は素数でなければなりません (途中で要の値で割るため)。浮動小数点数では、列の中で絶対値が最大の値を要に選びます。$n \times n$ の行列に $O(n^3)$ の時間がかかります。

```cpp
Matrix<ZMod<998244353>> M0(n, n), M1(n, n);   // 中身を入れる
std::vector<ZMod<998244353>> p= det_of_first_degree_poly_mat(M0, M1);
```

## 中身

列 $p$ で、行 $p$ 以降に $M_1$ の値が 0 でない行があれば、その行を要にして $M_0$ と $M_1$ の行を同時に掃き出します。行の操作は行列式の多項式を変えません。要の行を $1 / M_1[p][p]$ 倍した分は、$M_0$ と $M_1$ の両方に掛かるので、$M_1[p][p]$ を `det` に掛けておきます。

どの行も 0 なら、列 $p$ の $M_1$ を $M_0$ の列に写し、$M_0$ の列 $p$ から $\sum_{r<p} M_1[r][p] M_0$ の列 $r$ を引いたものを $M_1$ の列 $p$ に写します。この入れ替えは行列式を $x$ 倍にするので、回数を `cnt` に数えます。掃き出し終えると $M_1$ は単位行列になり、$\det(M_0 + x M_1) = \mathrm{det} \cdot \det(M_0 + x I)$ です。そこで $M_0 \cdot (-1)$ の特性多項式 $\det(xI + M_0)$ を [characteristic_polynomial](characteristic_polynomial.md) で求め、下位 `cnt` 個の係数 ($x^{\mathrm{cnt}}$ で割った分) を落として `det` を掛けます。

$M_1$ が特異でも使えます。列を入れ替える側に入る回数が $n$ を超えたら、0 の多項式を返します。行列式の多項式は、$x$ に値を入れた $M_0 + x M_1$ の行列式 ([det](det.md)) と一致します。

procon-judge の atcoder-abc323-g と yuki-1907 で書き比べた、今の Library の `mylib/algebra/characteristic_polynomial.hpp` の `det_of_first_degree_poly_mat` を、行列を NeoLibrary の `Matrix` に直した写しです。今の Library の `mint` 引数 (合成数の法で互除法を使う道) はありません。`ZMod` は法が素数のときだけ使えます。
