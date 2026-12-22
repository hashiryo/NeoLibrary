---
title: monomial 基底と Newton 基底の行き来
documentation_of: ../../neo/base/core/poly/newton_basis.hpp
---

$f(X) = \sum a_i X^i$ を点 $p$ の Newton 基底 $f = \sum b_i \prod_{j<i}(X - p_j)$ に直す変換と、その逆向きの変換です。

```cpp
template <class Conv, class K>
std::vector<K> monomial_to_newton(const std::vector<K>& a, const std::vector<K>& p);
template <class Conv, class K>
std::vector<K> newton_to_monomial(const std::vector<K>& b, const std::vector<K>& p);
```

- `monomial_to_newton(a, p)`: $a$ の多項式を、点 $p$ の Newton 基底の係数 $b$ に直します。
- `newton_to_monomial(b, p)`: $b$ を Newton 基底の係数とする多項式の、単項式の係数を返します。
- 手間はどちらも $O(M(n) \log n)$。点 $p$ は何でもよく、相異なる必要もありません。
- $n$ は 2 の冪に切り上げて、余りの葉は $X$ で埋めます ($p_i = 0$ と同じ)。答えの先頭 $n$ 個だけを読みます。
- 核はテンプレート引数 `Conv` で受け、畳み込みと `fps::div` に渡します。省くと既定の核になります。

## 中身 (monomial_to_newton)

Newton 基底から monomial 基底への写像 $T\colon b \mapsto f$ は下三角です ($Q_i = \prod_{j<i}(X - p_j)$ の $X^i$ の係数が 1)。この転置を降ろして $T^{-1} f$ を作ります。

部分積木 (葉が $X - p_i$) は、平らな配列に段ごとに並べます。一番下の段 (8 点ずつ) は点から Horner の形で直接作り、その上は子の多項式どうしの積で積み上げます。

子はどちらも最高次の係数が 1 なので、次数 cap の親の係数は cap + 1 個になり、そのまま掛けると巡回の長さが 2 cap になります。長さ cap の巡回の積では最高次の 1 が $X^0$ に折り返すので、積からは 1 次から cap - 1 次までだけを取り、$X^0$ の係数は子の定数項の積、$X^{\mathrm{cap}}$ の係数は 1 と置きます。積は [Spectrum](../convolve/spectrum.md) で取り、右の子の変換は、降りる段の積にもそのまま使います。

根の多項式 $P$ の反転で $\operatorname{rev}(f)$ を 1 回だけ割り (`fps::div`)、$g = \operatorname{rev}(\operatorname{rev}(f)/\operatorname{rev}(P))$ を作ります。そのあと木を上から下ります。節の多項式 $h$ に右の子の多項式を掛け、高い側の半分を左の子へ渡します (長さ cap の巡回の積で、折り返しは低い側の半分にしか来ません)。残りは右の子へ渡します。8 点以下の区間は畳み込みを呼ばずに直接降ろします。葉に着いた $h$ の定数項が $b_i$ です。

出典: Library Checker の conversion_from_monomial_basis_to_newton_basis の correct.cpp (2026-11-29 に参照)。2026-12-04 に、節ごとに vector を 2 本ずつ確保する形から、平らな配列の部分積木と 8 点以下の直接の形に直しました。

procon-judge の yosupo-conversion-from-monomial-basis-to-newton-basis ($N \le 131072$) で測っています。積の長さを半分にし、右の子の変換を使い回す形は、手元 (M2) で前の形の 1.5〜1.7 倍でした (2026-12-22)。平らな配列にする前の形では、Xeon 6975P-C の x64-gcc (run 46172008852) の合計が 643.9 ms でした。

## 中身 (newton_to_monomial)

区間を半分に分け、後半の多項式に前半の部分積木 $\prod_{j < mid}(X - p_j)$ を掛けて足す、を下から繰り返します。8 点以下の区間は、$q = \prod (X - p_k)$ と $f = \sum b_k \prod_{j<k}(X - p_j)$ を Horner の形で直接作ります。

`sample_shift.hpp` の `sample_points_interpolate` は、階乗の冪の基底から単項式の基底へ戻るのにこの関数を使います。
