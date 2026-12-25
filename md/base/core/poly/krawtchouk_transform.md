---
title: Krawtchouk 変換
documentation_of: ../../neo/base/core/poly/krawtchouk_transform.hpp
---

多項式 $f(x) = \sum_{i=0}^{N} f_i x^i$ を $\sum_{i=0}^{N} f_i (1 - x)^i (1 + x)^{N-i}$ に移す Krawtchouk 変換と、その逆変換です。入出力は係数の列で、長さ $d = N + 1$ に対して $N$ を決めます。

```cpp
template <class Conv, class K>
std::vector<K> krawtchouk_transform(const std::vector<K>& f);
template <class Conv, class K>
std::vector<K> inverse_krawtchouk_transform(const std::vector<K>& f);
```

`f` の長さを $d$ とすると、どちらも長さ $d$ の列を返します。空列なら空を返します。手間は $O(M(d))$ で、$M$ は畳み込みの手間です。`K` は体で、$|f|$ は法 (標数) より小さいことが要ります。`inverse_krawtchouk_transform` は、これに加えて `K(2)` が逆元を持つこと (法が 2 でないこと) が要ります。

核はテンプレート引数 `Conv` で受け、省くと include した核のうち `K` を受け持つ既定の核になります。

## 中身

$y = (1 - x)/(1 + x)$ とおくと、$(1 + x)^N f(y) = \sum_i f_i (1 - x)^i (1 + x)^{N-i}$ です。$y - 1 = -2x/(1 + x)$ なので、$f(1 + y)$ の係数に $(-2)^i$ を掛けて逆順に並べ、$x$ を 1 だけずらして $x$ の係数に戻し、逆順に読みます。$f(1 + y)$ と、ずらした列の係数は [taylor_shift](taylor_shift.md) で求めます。

Krawtchouk 変換を 2 回行うと $2^N$ 倍になります。逆変換は変換した列に $2^{-N}$ を掛けます。

AtCoder ARC133 F の遷移行列の固有関数が Krawtchouk 多項式で、変換したあとに固有値を掛けて戻すと K 回の操作後の分布が求まります。手元 (M2、`pj run --env local`、22 ケース) の最大は、この関数を使う提出が 46 ms、写しが 182 ms でした (入力と出力を含む値)。
