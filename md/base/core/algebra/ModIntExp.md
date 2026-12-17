---
title: 指数を λ(M) で持つ modint
documentation_of: ../../neo/base/core/algebra/ModIntExp.hpp
---

法 $M$ ($1 \le M < 2^{30}$) の元を、値と一緒に指数 ($\lambda(M)$ で割った余り) としても持つ型です。

```cpp
template <unsigned long long M> struct ModIntExp {
 using Z = ZMod<M>;
 using Exp = ModIntExp<lambda_like(M)>;
 ModIntExp(unsigned long long x);  // 値 x mod M、指数 x mod λ(M)
 unsigned long long val() const;
 ModIntExp pow(ModIntExp y) const;
 ModIntExp pow_exp(Exp e) const;
};
```

値は `ZMod<M>`、指数は `ModIntExp<lambda_like(M)>` に持ちます。指数の側も同じ型なので、累乗の指数を小さい法へ落とす再帰が型で書けます。$M = 1$ では値も指数も常に 0 なので、型は何も持ちません。型は λ の列をたどった段の数だけ `ZMod<M>` を持つので、998244353 では 60 byte です (ZMod は 4 byte、λ の列は 14 段)。

`pow(y)` は $x^y$ で、指数は $y$ の値 $\bmod \lambda(M)$ を使います。このとき指数が 0 なら $\lambda(M)$ とみなします。指数が $\lambda(M)$ の正の倍数なら $\lambda(M)$ に置き換えても $a^E \bmod M$ は変わらないためで、テトレーションの再帰がこの形になります。ちょうど 0 の累乗 ($x^0 = 1$) はこの型では表せないので、呼ぶ側で分けます。`pow_exp(e)` は指数の側の型を直接受けます。

```cpp
// a ↑↑ b を ModIntExp<M> で (値 mod M と指数 mod λ(M) を同時に持つ)
template <unsigned long long M> constexpr ModIntExp<M> tetration_exp(unsigned long long a, unsigned long long b) {
 using E = ModIntExp<M>;
 if constexpr (M == 1) return E();
 if (b == 0) return E(1);
 if (b == 1) return E(a);
 if (b == 2) return E(ZMod<M>(a).pow(a), tetration_exp<lambda_like(M)>(a, 2));
 return E(ZMod<M>(a), ModIntExp<lambda_like(M)>(a)).pow_exp(tetration_exp<lambda_like(M)>(a, b - 1));
}
```

$b = 2$ の段だけ指数を $a$ そのものにします。$a \bmod \lambda(M)$ に落とすと、$a$ と $M$ が互いに素でないときに値が変わるためです (`mod_tetration` の実行時の版と同じ扱い)。この形のテトレーションは `tetration.hpp` の `tetration_exp` にあり、値と指数の両方が要るときに使います。値だけでよいときは、指数の側の累乗が要らないぶん `tetration.hpp` の `mod_tetration<M>` のほうが速いです。

`self-nt-tetration-fixed` ($n = 5 \times 10^5$、法 998244353 固定) の手元の Apple M2 Max の最大ケースで、`tetration_exp<998244353>` で書いたテトレーションが 785.5 ms、値だけをたどる `mod_tetration<998244353>` が 268.0 ms でした。指数の側をたどる再帰が、段ごとに値の側と同じだけの累乗をするためです。`self-constexpr-mod-tetration` の static_assert と、120 個の法について実行時の版・素直な塔との一致も確かめています。
