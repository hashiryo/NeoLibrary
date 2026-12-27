---
title: ZMod の値の列の内積
documentation_of: ../../neo/base/core/algebra/dot.hpp
---

`ZMod<M>` ($1 \le M < 2^{30}$) の値の列 2 本の内積を求めます。`Z` は法が定数の `ZMod<M>` でも、実行時に法を決める `ZMod<0>` でも使えます。1 つずつ掛けて足すより、10 倍から 16 倍ほど速くなります。

```cpp
template <class Z> requires is_zmod_v<Z> Z dot(const Z* a, const Z* b, std::size_t n);              // Σ a[i] b[i]
template <class Z> requires is_zmod_v<Z> Z dot(const std::vector<Z>& a, const std::vector<Z>& b);
template <class Z> requires is_zmod_v<Z> Z dot_rev(const Z* a, const Z* b, std::size_t n);          // Σ a[i] b[n - 1 - i]
```

`dot(vector, vector)` は、2 本の長さが違うと assert で止まります。幾何の `dot(Point, Point)` (`neo/base/core/geo/Point.hpp`) とは引数の型が違うので、どちらも読み込んで両方を呼べます。

`dot_rev(a, b, n)` は、`a` と `b` の先頭 $n$ 項どうしの積の $x^{n-1}$ の係数です。$f_n = \sum_{i<n} f_i\, g_{n-1-i}$ のように、求めた値を次の項で使う漸化式を、$O(N^2)$ のまま速く回せます。

```cpp
using Z = ZMod<998244353>;
// カタラン数: C_0 = 1、C_n = Σ_{i<n} C_i C_{n-1-i}
std::vector<Z> C(11);
C[0] = 1;
for (int n = 1; n <= 10; ++n) C[n] = dot_rev(C.data(), C.data(), n);
std::cout << C[10] << '\n';  // 16796
```

$N$ が 10 万を超えるなら、[relaxed (オンライン) の畳み込み](../poly/relaxed.md) を使います。

## 中身

積は 64 bit の欄に、あふれない数だけ足します。値は $2M$ 未満で持っているので、1 つの欄には 4 個まで足せます。そのあと下の 32 bit と上の 32 bit に分け、それぞれを別の欄にためます。こちらは項が $2^{31}$ 個まであふれません。法での還元は、列の長さによらず最後の 2 回だけです。

8 個に満たない端は、要る欄だけを読む命令 (`vpmaskmovd`) で読みます。

行列とベクトルの積、Berlekamp–Massey、疎行列の行列式、特性多項式、二項係数の前からの和も、同じ関数 `dot_internal::sum` を使います。値が $M$ 未満だと分かっている列では、1 つの欄に 16 個まで足します。

procon-judge の self-modulo-dot (長さ 512 の内積を $512^2$ 回) の、x64-gcc での計算時間です。

| 法 | CPU | 1 つずつ掛けて足す | `dot` |
| --- | --- | ---: | ---: |
| 998244353 (定数) | EPYC 9V45 | 143.5 ms | 8.8 ms |
| $2^{30}$ 未満 (実行時) | Xeon 6975P-C | 153.7 ms | 14.6 ms |
