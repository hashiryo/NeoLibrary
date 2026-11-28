---
title: テトレーション
documentation_of: ../../neo/algo/compute/nt/tetration.hpp
---

$a$ の $b$ 回のテトレーション $a \uparrow\uparrow b$ を $m$ で割った余りを返します。法を実行時に受ける版と、型で固定する版があります。

```cpp
constexpr unsigned long long mod_tetration(unsigned long long a, unsigned long long b, unsigned long long m);
template <unsigned long long M> constexpr unsigned long long mod_tetration(unsigned long long a, unsigned long long b);
```

$a \uparrow\uparrow 1 = a$、$a \uparrow\uparrow b = a^{a \uparrow\uparrow (b-1)}$ で、$0^0 = 1$、$b = 0$ は 1、$m = 1$ は 0 です。型で固定する版は $M < 2^{30}$ で使います。

指数をそのまま作れないので、指数を $L(m)$ で割った余りに落とします。$L$ は、$2^e$ では $e \le 3$ のとき $\varphi(2^e)$、$e \ge 4$ のとき $\lambda(2^e) = 2^{e-2}$、奇数の素数べきでは $\varphi(p^e)$ とし、素数べきごとの値を lcm で束ねたものです。$L(m)$ は $\log_2 m$ 以上なので、$a$ と $m$ が互いに素でなくても、指数が $L$ 以上なら $a^E \bmod m$ は $E \bmod L$ で決まります。再帰の結果が 0 のときは、真の指数が $L$ の正の倍数なので $L$ を使います。

実行時の版は、$m < 2^{32}$ の因数分解を 65536 未満の素数の表で確保なしに試し割りします。テトレーションの再帰では法が小さくなるので、この道が大半です。素数は先に `is_prime` で分けます。表は constexpr の段数に収まらないので実行時に作り、定数評価のときは `factorize_pairs` の道を通します。

型で固定する版は、$L$ の計算を `lambda_like` で定数にし、再帰を `ModIntExp<M>` の型で書きます。$a \uparrow\uparrow b$ の値 $\bmod M$ と、その値 $\bmod \lambda(M)$ を 1 つの型に持たせるので、一段上ではそれを指数としてそのまま渡せます。$b = 2$ の段だけ指数を $a$ そのものにします ($a \bmod \lambda(M)$ に落とすと、$a$ と $M$ が互いに素でないときに値が変わるため)。`ZMod<M>` の掛け算は法が定数なので、法を読み直さずに済みます。型は λ の列の段の数だけ `ZMod<M>` を持つので、998244353 では 60 byte です。

`self-nt-tetration-fixed` ($n = 5 \times 10^5$、法 998244353 固定) の手元の Apple M2 Max で、型で固定する版が最大 867 ms、実行時の版が 1468 ms、今の Library が 1540 ms でした。CI の同じ回 (x64 は AMD EPYC 9V74、arm は Neoverse-N2) では、最大ケース / 合計が、型で固定する版で x64-gcc 992 / 1493 ms、x64-clang 913 / 1344 ms、arm-gcc 919 / 1382 ms、arm-clang 756 / 1141 ms、実行時の版で 894 / 1310 ms、853 / 1286 ms、980 / 1477 ms、1163 / 1752 ms でした。arm では型で固定する版が速く (arm-clang で 1.5 倍)、x64 では実行時の版が 1 割ほど速いです。`yosupo-tetration-mod` ($T = 10^3$、$m \le 10^9$) の実行時の版は最大ケース 3 ms で、今の Library も 3 ms でした。`self-oeis-mod-tetration` の 3 組の OEIS の値と `self-constexpr-mod-tetration` の static_assert も通しています。
