---
title: 乗法的関数の表
documentation_of: ../../neo/base/core/nt/multiplicative_table.hpp
---

最小素因数の表と、それを使う小さい数の素因数分解、乗法的関数の $0$ から $N$ までの表を作ります。

```cpp
struct LeastPrimeFactorTable {
 explicit LeastPrimeFactorTable(int N);
 [[gnu::always_inline]] int operator[](int n) const;
 std::vector<std::pair<int, int>> factorize(int n) const;
};
template <class T, class F> std::vector<T> multiplicative_table(int N, const F& f);
template <class T, class F> std::vector<T> completely_multiplicative_table(int N, const F& f);
template <class T = int> std::vector<T> mobius_table(int N);
template <class T = int> std::vector<T> totient_table(int N);
```

`LeastPrimeFactorTable` は $1 \le n \le N$ の最小素因数の表です。`operator[](n)` は $n$ の最小素因数を返し、$n = 1$ では 1 を返します (今の Library の `least_prime_factor(1)` は、表の初期値の 0 を返していました)。範囲の外の $n$ では assert で止まります。`factorize(n)` は $(\text{素数}, \text{指数})$ を素数の昇順に返します。

表を作る 4 つの関数は、添字 0 を使わず、$1 \le n \le N$ の値 `ret[n]` を返します。`ret[0]` は `T()` で、今の Library と同じです。$N = 0$ では大きさ 1 の表を返します (今の Library は範囲の外に書いていました)。

- `multiplicative_table(N, f)`: 乗法的関数の値。`f(p, e)` が $p^e$ での値です。`f` は素数べきごとに 1 回だけ呼びます (呼び出しは $\pi(N) + O(\log N)$ 回)。合成数 $n = p^e m$ の値は、先に埋まっている `ret[p^e]` と `ret[m]` の積で作ります。
- `completely_multiplicative_table(N, f)`: 完全乗法的関数の値。`f(p, 1)` を $f(p)$ として、$f(p^e) = f(p)^e$ で全 $n$ に配ります。
- `mobius_table<T>(N)`: $\mu(n)$。$\mu(1) = 1$ で、平方因子を持つ $n$ は 0 です。
- `totient_table<T>(N)`: $\varphi(n)$。

## 中身

奇数だけの線形篩で、奇数 $n = 2i + 1$ の最小素因数 $p$、その冪 $p^e$、指数 $e$、$p$ の冪で割った残り $n / p^e$ を 1 回の走査で作ります。どの合成数も 1 回だけ書くので、割り算を使わずに $O(N)$ です。表は前から埋めるので、$n / p^e$ と $p^e$ の値は $n$ より前にそろっています。

`multiplicative_table` が `f(p, e)` を呼ぶのは、$n$ が素数 (指数 1) か素数べき ($n = p^e$、$2$ の冪を含む) のときだけです。$n = p^e m$ ($m > 1$) では $f$ を呼ばず、`ret[n / p^e] * ret[p^e]` で作ります。$f$ が重い関数 ($\sigma_k$ の $1 + p^k + \cdots + p^{ek}$ など) のときも、呼ぶ側が $p^k$ の表を持つ必要はありません。

2 はどの表でも別に扱います。奇数 $m$ について $\mu(2m) = -\mu(m)$ と $\varphi(2m) = \varphi(m)$、偶数 $m$ について $\varphi(2m) = 2\varphi(m)$ で、$2^t$ の部分を最後に配ります。

`mobius_table` と `totient_table` は、篩の走査の中で値を直接書くので、最小素因数の表を別に持ちません。

## 前提と計算量

$N \ge 1$ で、どの表も $O(N)$ です。作業の配列は、`LeastPrimeFactorTable` が奇数の個数の int 3 本と unsigned char 1 本で、$N = 10^6$ なら 6.5 MB ほどです。`mobius_table` と `totient_table` は int 1 本ずつです。

`T` は `+=` と `*` と整数からの構成を持つ型です。`mobius_table` は $-1$ を入れるので、符号なしの整数では型の最大値になります。符号付きの整数か ZMod を渡してください。`totient_table` の値は $N$ 以下で、途中の積も $N$ 以下なので、$T$ が $N$ を表せる幅なら桁あふれしません。$N$ が int に収まる範囲で使ってください。

```cpp
// 1 から N までの phi を long long で並べる
auto phi= totient_table<long long>(N);

// f(p, e) = p^e の表 (n 自身)
auto id= multiplicative_table<long long>(N, [](int p, int e) {
 long long v= 1;
 for(int k= 0; k < e; ++k) v*= p;
 return v;
});

// n の素因数分解
LeastPrimeFactorTable lpf(N);
for(auto [p, e]: lpf.factorize(n)) { ... }
```

今の Library は最小素因数の表をグローバル変数 (`lf`、`lfe`、`lfw`) に持ち、`factorize(n)` をグローバルの関数にしていました。NeoLibrary の `factorize` (大きい数の素因数分解、`neo/algo/compute/nt/factorize.hpp`) と名前がぶつかるので、表は型に閉じ込め、素因数分解はそのメンバにしています。返す組の型も、今の Library の `(int, short)` ではなく `(int, int)` です。
