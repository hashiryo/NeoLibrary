---
title: 長い累積の積を 4 本に分ける
documentation_of: ../../neo/base/core/util/running_product.hpp
---

階乗の表のような長い累積の積を、区間を 4 つに分けた 4 本の漸化式で作る内部の道具です。

1 本の漸化式では、掛け算が前の掛け算の結果を待つので、1 回ずつしか進みません。4 本に分けると互いの結果を待たないので、同時に進みます。各区間の中の積を作ったあと、それより前の区間の積を掛けて仕上げます。

```cpp
namespace running_product_internal {
template <class K, class F> void prefix(K* out, int n, K init, const F& term);
template <class K, class F> void suffix(K* out, int n, K init, const F& term);
template <class K, class F> K product(int n, const F& term);
template <class K> void factorials(K* fact, K* ifact, int n);
}
```

`K` は `*=` と `K(1)` を持つ型で、積の順を入れ替えるので可換である必要があります。`factorials` では `K` が `inv()` も持つ必要があります。`term(i)` は i 番目の項を返します。

| 関数 | 結果 |
| --- | --- |
| `prefix(out, n, init, term)` | `out[i] = init term(0) term(1) ... term(i)` |
| `suffix(out, n, init, term)` | `out[i] = init term(n - 1) term(n - 2) ... term(i + 1)` |
| `product<K>(n, term)` | `term(0) term(1) ... term(n - 1)` |
| `factorials(fact, ifact, n)` | `fact[i] = i!`、`ifact[i] = 1 / i!` (`n >= 1` で、n は標数以下) |

## 使う場所

`Factorial`、`sample_shift.hpp`、`taylor_shift`、`multivariate_compose` が、階乗と逆階乗の表や冪の列にこれを使います。

## 測った値

procon-judge の CI (x64-gcc、EPYC 9V45) で、`Factorial` の表を作る所が重い yosupo-binomial-coefficient-prime-mod は、最大が 139 → 80 ms になりました。self-nt-factorial-fixed は 117 → 66 ms です。一方、taylor shift は時間の大半が畳み込みなので、差は出ませんでした。
