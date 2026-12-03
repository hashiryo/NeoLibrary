---
title: 特性多項式
documentation_of: ../../neo/algo/compute/linalg/characteristic_polynomial.hpp
---

正方行列の特性多項式 $\det(xI - A)$ を求めます。相似変換で上 Hessenberg 形に直す `hessenberg` も同じヘッダにあります。

```cpp
template <class T> Matrix<T> hessenberg(Matrix<T> A);
template <class T> std::vector<T> characteristic_polynomial(Matrix<T> A);
```

`characteristic_polynomial` が返す値は係数 $p_0, p_1, \ldots, p_n$ の列 ($p_n = 1$) です。`T` は体で、`ZMod` なら法が素数でも合成数でも使えます (合成数では、単元 (法と互いに素な値) の無い列だけ割り算をしません)。浮動小数点数では、列の中で絶対値が最大の値を要に選びます。$n \times n$ の行列に $O(n^3)$ の時間がかかります。

`hessenberg` は、$A$ に相似変換を施した上 Hessenberg 形 ($i \ge j + 2$ の $H_{ij}$ が 0) を返します。$H$ の特性多項式は $A$ の特性多項式と同じで、行列式も同じです。前提は `characteristic_polynomial` と同じです。$O(n^3)$ の時間がかかります。

```cpp
Matrix<ZMod<998244353>> A(n, n);   // 中身を入れる
Matrix<ZMod<998244353>> H= hessenberg(A);
std::vector<ZMod<998244353>> p= characteristic_polynomial(A);   // H で求めても同じ
```

## 中身

相似変換で上 Hessenberg の形 $H$ に直してから、左上 $k \times k$ の特性多項式 $p_k$ を次の漸化式で順に求めます。

$$p_{k+1} = (x - H_{kk})\,p_k - \sum_{i<k} H_{ik} \Bigl(\prod_{j=i+1}^{k} H_{j,j-1}\Bigr) p_i$$

列 $k$ の手順では、行 $k + 1$ 以降から列 $k$ の値が 0 でない行を選んで行 $k + 1$ に置きます (行と列を同時に入れ替えます)。$f_i = H_{ik} / H_{k+1,k}$ ($i \ge k + 2$) とします。行 $i$ から行 $k + 1$ の $f_i$ 倍を引き (左から $L^{-1}$)、列 $i$ の $f_i$ 倍を列 $k + 1$ に足します (右から $L$)。この手順が `hessenberg` です。浮動小数点数では、要に行 $k + 1$ 以降で絶対値が最大の行を選びます。

法が合成数の `ZMod` では、列に単元 (法と互いに素な値) があるとは限らないので、要で割れない列があります。列に単元の行があれば、その行を要の行 $p = k + 1$ に置いて (行と列を同時に入れ替えます)、体と同じく $f_i$ で割り算で消します。単元の無い列だけ、0 でない行を要の行 $p = k + 1$ に置いたあと、残りの行 $i$ の列 $k$ の値を、1 本ずつ互除法の組み換えで 0 にします。$a = H_{pk}$、$b = H_{ik}$ とし、$x a + y b = g = \gcd(a, b)$ となる $x, y$ で作った行列式 1 の行列 $\begin{pmatrix} x & y \\ -b/g & a/g \end{pmatrix}$ を行 $p$ と行 $i$ に左から掛け、その逆行列を列 $p$ と列 $i$ に右から掛けます (相似変換なので特性多項式は変わりません)。列 $k$ の残りは 0 になり、要の値は $g$ になります。$g$ は単元でなくてよいので、この道は割り算を使いません。組み換えの行列の行列式は 1 でなければなりません。行列式が $-1$ だと相似変換にならず、$-A$ の特性多項式になります (定数項だけは同じなので、行列式を定数項で求める使い方では気づけません)。

法が素数かどうかは `linalg_internal::zmat::prime_mod` で見分けます (`det.hpp` と同じ。`ZMod<0>` は最後に調べた法を覚えています)。単元かどうかは `inv_gcd` の $\gcd$ が 1 かで判定します (`det.hpp` の `unit_inv` と同じ)。法が素数なら、0 でない値はどれも単元なので、単元を探さず、互除法の道も通りません。法が合成数でも、列に単元があれば体と同じ手間で消せます。

`characteristic_polynomial` の `ZMod` の道は、この手順を核に埋め込んだ速い形で、`hessenberg` を呼びません。この道は法が素数のときだけ使います。法が合成数の `ZMod` と、`ZMod` でない型は、`hessenberg` を呼んでから漸化式を回します。`ZMod` は行列を $2M$ 未満の u32 で持ちます。列の操作では、全部の行で「行の列 $k + 2$ 以降と $f$ の内積」を列 $k + 1$ へ足します。そこで行 $k + 2$ 以降は、行の更新と内積を 1 回の読み書きで済ませます。行の更新は、掛ける数を行ごとに決まった値として Shoup の方法で $2M$ 未満に直し、内積は u64 にためて 4 回ごとに畳みます。漸化式の和は、多項式を u64 で持って 8 本ずつまとめて足します。`hessenberg` のほうは、どの型も同じ素朴な形です。

procon-judge の yosupo-characteristic-polynomial で書き比べた zmod_hess32 を写し、法を定数から変数に変えました。写し元は x64-gcc の Xeon 8573C で 30.72 ms と首位で、前の首位 (116.25 ms) の 3.8 倍の速さです。lib-neo の提出は、手元の M2 で写し元より 2% ほど速くなりました。記録は algo-notes の notes/linear-algebra.md にあります。
