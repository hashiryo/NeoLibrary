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
- 核はテンプレート引数 `Conv` で受け、畳み込みと `fps::div` に渡します。省くと既定の核になります。

## 中身 (monomial_to_newton)

Newton 基底から monomial 基底への写像 $T\colon b \mapsto f$ は下三角です ($Q_i = \prod_{j<i}(X - p_j)$ の $X^i$ の係数が 1)。この転置を、[点の部分積木](point_tree.md)の上で降ろして $T^{-1} f$ を作ります。

根の多項式 $P = \prod (X - p_j)$ の反転 $P^*$ で $\operatorname{rev}(f)$ を 1 回だけ割り (`fps::div`)、先頭の $n$ 項 $v$ を作ります。そのあと木を上から下ります。左の子には $v$ と右の子の多項式 $P_R^*$ の積の上側を、右の子には $v$ の先頭の項をそのまま渡します。葉に着いた値が $b_i$ です。

核が変換の口を持つときは、続いた点 $n / 8$ 個ずつの部分木 8 つを並べて同時に回します。点の数は 2 の冪に切り上げ、余りの葉は点 0 とみなします (答えは変わりません)。

出典: Library Checker の conversion_from_monomial_basis_to_newton_basis の correct.cpp (2026-11-29 に参照)。

procon-judge の yosupo-conversion-from-monomial-basis-to-newton-basis ($N \le 131072$) で測っています。

## 中身 (newton_to_monomial)

区間を半分に分け、後半の多項式に前半の積 $\prod_{j < mid}(X - p_j)$ を掛けて前半の多項式に足す、を下から繰り返します。反転した多項式で書くと、上の降ろし方のちょうど逆の計算になるので、同じ木で回します。

`sample_shift.hpp` の `sample_points_interpolate` は、階乗の冪の基底から単項式の基底へ戻るのにこの関数を使います。
