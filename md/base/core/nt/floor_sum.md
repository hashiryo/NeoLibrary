---
title: 線形関数の床の和と、床関数の累乗和
documentation_of: ../../neo/base/core/nt/floor_sum.hpp
---

線形関数の床の和 $\sum_{i=0}^{n-1} \lfloor (a i + b) / m \rfloor$ と、その族の関数を並べています。

```cpp
long long floor_sum(long long n, long long m, long long a, long long b);

template <class Z, int K1, int K2> struct FloorSumPower {
 static std::array<std::array<Z, K2 + 1>, K1 + 1>
 solve(unsigned long long n, unsigned long long a, unsigned long long b, unsigned long long c, int k1, int k2);
};

template <class Z> struct GeometricFloorSum {
 static Z solve(unsigned long long n, unsigned long long a, unsigned long long b, unsigned long long c, const Z& A, const Z& B);
};

unsigned long long min_of_mod_of_linear(unsigned long long n, unsigned long long m, unsigned long long a, unsigned long long b);
unsigned long long max_of_mod_of_linear(unsigned long long n, unsigned long long m, unsigned long long a, unsigned long long b);
```

## `floor_sum`

AtCoder Library の floor_sum と同じ約束で、$0 \le n < 2^{32}$、$1 \le m < 2^{32}$ を受け、範囲の外は assert で止めます。$a$ と $b$ は負の値も $m$ 以上の値も受けます。和は $2^{64}$ で割った余りを long long にして返します。

先に $a$ と $b$ を $m$ の剰余に直し、残りは互除法で求めます。1 段では、$a n + b$ を $m$ で割った商と余り、$\lfloor a/m \rfloor$、$\lfloor b/m \rfloor$ の 3 つの割り算をします。商を $a$ と $b$ を割る前の値から求めるので、3 つは互いに待ちません。AtCoder Library の形は $a \bmod m$ と $b \bmod m$ を作ってから割るので、割り算 2 回ぶんが 1 段の待ちになります。手間は $(a \bmod m, m)$ の互除法の段の数で、$O(\log m)$ です。procon-judge の yosupo-sum-of-floor-of-linear ($10^5$ 問) では、x64 の CI のランナーで最大 7 ms ほどでした。AtCoder Library と同じ形の 1.4 倍、今の Library の FloorSumTable の 29 倍ほどの速さです。

## `FloorSumPower`

$$\sum_{i=0}^{n-1} i^{k_1} \left\lfloor \frac{a i + b}{c} \right\rfloor^{k_2}$$

を $0 \le k_1 \le K_1$、$0 \le k_2 \le K_2$ のすべての組についてまとめて計算し、`ret[k1][k2]` の形の表で返します。$n$、$a$、$b$ は 0 以上、$c$ は 1 以上です。和の数え方は `floor_sum` と同じで、$i = 0$ から $n-1$ までです。$Z$ は環で、`ZMod` か、あふれない大きさの整数の型を渡します。

万能欧幾里得 (All-Purpose Euclid) を使います。$\lfloor (a i + b)/c \rfloor$ の列を、U (床が 1 増える) と R (位置が 1 進む) の列に直し、その列の積をモノイドで持つと、位置 $i$ の床の値が R の番号の所に並びます。ノードは U と R の個数と、積のモーメント $v[i][j] = \sum_{R} p^i f^j$ (R を通るたびに、そのときの位置 $p$ と床の値 $f$ の積を足したもの) です。2 つの列をつなぐときは、右のモーメントの位置と床を左の個数だけずらすので、二項定理 $(x + c)^i = \sum_k \binom{i}{k} x^k c^{i-k}$ で配り直します。段の数は Euclid と同じく $O(\log(a + b + c))$ で、手間は $O(K_1^2 K_2^2 \log(a + b + c))$ です。

個数を `Z` で持つのは、$a n$ が $2^{31}$ を超えると 32 bit の整数があふれるためです。

## `GeometricFloorSum`

$$\sum_{i=0}^{n-1} A^i B^{\lfloor (a i + b)/c \rfloor}$$

を返します。$n$、$a$、$b$ は 0 以上、$c$ は 1 以上で、$Z$ は環 (`ZMod` か整数の型) です。同じ万能欧幾里得で、ノードを (A の累乗、B の累乗、和) の 3 つ組にすると、1 段で $O(1)$、全体で $O(\log(a + b + c))$ になります。今の Library の `RingFloorSum` に当たります。

## `min_of_mod_of_linear` と `max_of_mod_of_linear`

$$\min\{(a x + b) \bmod m \mid 0 \le x < n\}, \qquad \max\{(a x + b) \bmod m \mid 0 \le x < n\}$$

を求めます。$1 \le n$、$1 \le m < 2^{32}$ が前提です。$a$ と $b$ は、$m$ 以上なら $m$ で割った余りに直してから計算します。直したあとで $a (n-1) + b < 2^{64}$ であることも前提です。

$a x + b$ が $m$ を初めて超える $x$ を、商 $y = \lfloor (a x + b)/m \rfloor$ ごとに選ぶと、余りは $a - 1 - ((m y + a - 1 - b) \bmod a)$ になります。$y$ は $1 \le y \le \lfloor (a(n-1) + b)/m \rfloor$ を動きます。最大も同じ形で、$m y$ を初めて超える直前の $x$ を選ぶと余りは $m - 1 - ((m y - b - 1) \bmod a)$ です。どちらも法が $m$ から $a$ に下がるので、Euclid と同じ段数で終わります。最小は $x = 0$ のときの $b$ と、$x = n - 1$ のときの $(a(n-1) + b) \bmod m$ とも比べます。手間は $O(\log m)$ です。

procon-judge の yosupo-min-of-mod-of-linear ($T = 10^5$) と loj-138 ($T = 1000$、$k_1, k_2 \le 9$) の提出が使っています。
