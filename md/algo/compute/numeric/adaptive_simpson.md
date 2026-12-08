---
title: 数値積分 (適応 Simpson)
documentation_of: ../../neo/algo/compute/numeric/adaptive_simpson.hpp
---

関数 $f$ の区間 $[a,b]$ 上の定積分を、適応 Simpson 法で数値的に求めます。

```cpp
template <class R, class F> R adaptive_simpson(const F& f, R a, R b, R eps, int max_depth);
```

`f` は `R` を受け取って `R` を返す関数です (ラムダで渡してかまいません)。`eps` は区間全体で許す絶対誤差の目安、`max_depth` は細分の深さの上限です。`R` は `double` か `long double` で、`a`、`b`、`eps` も同じ型で渡してください。

## 誤差の評価

区間 $[l,r]$ と中点 $m$ について

$$S(l,r) = \frac{r-l}{6}\left(f(l) + 4f(m) + f(r)\right)$$

と置きます。$S(a,m) + S(m,b)$ と $S(a,b)$ の差が

$$\left|S(a,m) + S(m,b) - S(a,b)\right| \le 15\varepsilon$$

なら、その区間は十分細かいとみなして

<!-- textlint-disable ja-technical-writing/max-comma -->

$$S(a,m) + S(m,b) + \frac{S(a,m) + S(m,b) - S(a,b)}{15}$$

<!-- textlint-enable ja-technical-writing/max-comma -->

を足します。そうでなければ、許す誤差を半分にして左右の区間を細分します。15 は Richardson 補外の係数で、差の $1/15$ がその区間の誤差の見積もりになることから来ています。

## 呼び出し回数

最初に $f(a)$、$f(m)$、$f(b)$ の 3 回を呼びます。細分するかどうかの判定に左右の中点の 2 回が要るので、細分しない場合でも 5 回です。細分するたびに 2 回ずつ増えます。3 次以下の多項式では Simpson の式が厳密なので、5 回で止まります。滑らかな関数では 20 回から 400 回程度、$[0,1]$ の $\sqrt{x}$ のように端で微分が発散する関数では数千回程度です。

## 深さの上限

`max_depth` に当たった区間は、そこまでの近似をそのまま足して止まります。上限が小さいと速い代わりに誤差が残ります。すでに収束した区間は上限まで細分しないので、上限を大きくしても呼び出し回数は増えません。

差が丸めの限界 (32 機械イプシロン × 左右の Simpson の絶対値の和) に達した区間も止めます。`eps` を型の精度より小さくしても、これ以上細分しても意味がないためです。

再帰はせず、自前のスタックで深さ優先にたどるので、作業用のスタックは `max_depth + 1` 個で足ります。

## 使い方

```cpp
long double f(long double x) { return std::sqrt(x * x * x + 1); }
long double I = adaptive_simpson(f, 0.0L, 1.0L, 1e-12L, 30);
```

`double` で使うときは、`0.0`、`1.0`、`1e-9` のようにすべて `double` の値で渡します。
