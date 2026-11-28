---
title: monomial 基底から Newton 基底への変換
documentation_of: ../../neo/base/core/poly/newton_basis.hpp
---

$f(X) = \sum a_i X^i$ を、点 $p$ の Newton 基底 $f = \sum b_i \prod_{j<i}(X - p_j)$ に直します。

```cpp
template <class Conv, class K>
std::vector<K> monomial_to_newton(const std::vector<K>& a, const std::vector<K>& p);
```

- 手間は $O(M(n) \log n)$。点 $p$ は何でもよく、相異なる必要もありません。
- 核はテンプレート引数 `Conv` で受け、畳み込みと `fps::inv` に渡します。省くと既定の核になります。

## 中身

Newton 基底から monomial 基底への写像 $T\colon b \mapsto f$ は下三角です ($Q_i = \prod_{j<i}(X - p_j)$ の $X^i$ の係数が 1)。この転置を降ろして $T^{-1} f$ を作ります。

まず部分積木 (葉が $X - p_i$) を昇冪で作ります。$n$ は 2 の冪に切り上げて、余りの葉は $X$ で埋めます。根の多項式 $P$ の反転の逆数を 1 回だけ `fps::inv` で作り、$\operatorname{rev}(f)$ との積で $g = \operatorname{rev}(\operatorname{rev}(f)/\operatorname{rev}(P))$ を作ります。

そのあと木を上から下ります。節の多項式 $h$ に右の子の多項式を掛け、高い側の半分を左の子へ渡します。残りは右の子へ渡します。葉に着いた $h$ の定数項が $b_i$ です。

出典: Library Checker の conversion_from_monomial_basis_to_newton_basis の correct.cpp (2026-11-29 に参照)。

procon-judge の yosupo-conversion-from-monomial-basis-to-newton-basis ($N \le 131072$) で測りました。Xeon 6975P-C の x64-gcc (run 46172008852) の合計は 643.9 ms です。
