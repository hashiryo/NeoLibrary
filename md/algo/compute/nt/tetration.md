---
title: テトレーション
documentation_of: ../../neo/algo/compute/nt/tetration.hpp
---

$a$ の $b$ 回のテトレーション $a \uparrow\uparrow b$ を $m$ で割った余りを返します。法を実行時に受ける版と、型で固定する版があります。

```cpp
constexpr unsigned long long mod_tetration(unsigned long long a, unsigned long long b, unsigned long long m);
template <unsigned long long M> constexpr unsigned long long mod_tetration(unsigned long long a, unsigned long long b);
template <unsigned long long M> constexpr ModIntExp<M> tetration_exp(unsigned long long a, unsigned long long b);
```

$a \uparrow\uparrow 1 = a$、$a \uparrow\uparrow b = a^{a \uparrow\uparrow (b-1)}$ で、$0^0 = 1$、$b = 0$ は 1、$m = 1$ は 0 です。型で固定する版は $M < 2^{30}$ で使います。

指数をそのまま作れないので、指数を $L(m)$ で割った余りに落とします。$L$ は、$2^e$ では $e \le 3$ のとき $\varphi(2^e)$、$e \ge 4$ のとき $\lambda(2^e) = 2^{e-2}$、奇数の素数べきでは $\varphi(p^e)$ とし、素数べきごとの値を lcm で束ねたものです。$L(m)$ は $\log_2 m$ 以上なので、$a$ と $m$ が互いに素でなくても、指数が $L$ 以上なら $a^E \bmod m$ は $E \bmod L$ で決まります。再帰の結果が 0 のときは、真の指数が $L$ の正の倍数なので $L$ を使います。$b = 2$ の段だけは指数を $a$ そのものにします ($a \bmod L$ に落とすと、$a$ と $m$ が互いに素でないときに値が変わるためです)。

実行時の版は、$m < 2^{32}$ の因数分解を 65536 未満の素数の表で確保なしに試し割りします。テトレーションの再帰では法が 2 のべきの段を何段も通るので、2 のべきは試し割りの前に `std::countr_zero` で抜き、残りの試し割りは 32 bit の割り算で行います。素数は先に `is_prime` で分けます。表は `inline constexpr` で定数評価のうちに組み (奇数だけの篩を 4096 個ずつの区間に分けて別々に評価し、1 本の表に詰めます。gcc の `-fconstexpr-ops-limit=2097152` に 1 回の評価が収まるようにするためです)、実行のときは読むだけにします。定数評価のときは表を作らず、`factorize_pairs` の道を通します。

累乗は、$m < 2^{30}$ の段では法ごとに 1 回だけ求めた Barrett の前計算 $X = \lfloor (2^{64}-1)/m \rfloor$ で還元し、1 段を掛け算 3 回で回します。値は $2m$ 未満のまま持ち ($(2m)^2 < 2^{62}$ なので 64 bit に収まります)、ループのあとに 1 回だけ $m$ 未満に直します。$m \ge 2^{30}$ では $\bmod$ を u128 の `%` で取ります。

型で固定する版は、$\lambda$ の列を `lambda_like` で定数にし、値だけをたどる再帰で書きます。法が定数なので、Barrett の前計算も、$a \bmod M$ の還元 (定数の割り算が掛け算とシフトになります) も、コンパイルのうちに決まり、割り算の命令が消えます。

値と指数を同時に持つ版が要るときは `tetration_exp<M>` を使います。`ModIntExp<M>` を返すので、一段上の累乗にそのまま渡せます。累乗のたびに指数の側 (と、その指数の側の指数の側) も累乗するため、値だけでよい `mod_tetration<M>` より重くなります。

`self-nt-tetration-fixed` ($n = 5 \times 10^5$、法 998244353 固定) の手元の Apple M2 Max (負荷 5 前後) の最大ケースで、実行時の版が 1348.0 ms から 468.4 ms、型で固定する版が 785.5 ms から 268.0 ms になりました。参照実装は 1000.6 ms と 1004.3 ms で、前の版の実行時の版は参照実装の 1.3 倍でした。$n = 5 \times 10^5$ の 1 問あたり、除算が 336 回から 29 回に減り、掛け算が 176 回から 528 回に増えます (x86_64 の `-S` の命令の数。arm では割り算が特に高いので、掛け算に置き換えるだけで 3 倍近く速くなります)。`yosupo-tetration-mod` ($T = 10^3$、$m \le 10^9$) と `yuki-181` ($M \le 2000$)、`self-oeis-mod-tetration`、`self-constexpr-mod-tetration` も、手元の全ケースで前の版より遅くなっていません。
