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

- `multiplicative_table(N, f)`: 乗法的関数の値。`f(p, e)` が $p^e$ での値です。`f` は素数べきごとに多くて 1 回だけ呼びます。合成数 $n = p^e m$ の値は、$f(p^e)$ と、先に埋まっている `ret[m]` の積で作ります。
- `completely_multiplicative_table(N, f)`: 完全乗法的関数の値。`f(p, 1)` を $f(p)$ として、$f(p^e) = f(p)^e$ で全 $n$ に配ります。
- `mobius_table<T>(N)`: $\mu(n)$。$\mu(1) = 1$ で、平方因子を持つ $n$ は 0 です。
- `totient_table<T>(N)`: $\varphi(n)$。

## 中身

$2^{15}$ 個ずつの区画で、奇数だけを篩います。$\sqrt N$ 以下の奇素数の冪 $q = p^e$ ($N$ 以下) に番号を付け、$q$ の奇数倍の欄に番号を書きます。素数は大きい順、同じ素数の冪は小さい順に書くので、最後に残るのは、最小素因数のいちばん大きい冪です。印の無い欄は、1 と、$\sqrt N$ より大きい素数です。

乗法的関数の値は、$n$ の欄の冪を $q$ として $f(n) = f(n/q) f(q)$ で求めます。$q$ は $n$ を割り切るので、$n/q$ は $q$ の $2^{32}$ を法とする逆元を掛けるだけで求まります。印の無い欄は番号 0 ($q = 1$) として同じ式を通すので、合成数かどうかで分岐しません。偶数 $2^k m$ ($m$ は奇数) の値は $f(2^k) f(m)$ です。

$f(p^e)$ を呼ぶのは、$\sqrt N$ 以下の素数の冪ごとに 1 回と、$\sqrt N$ より大きい素数ごとに 1 回だけです。$f$ が重い関数 ($\sigma_k$ の $1 + p^k + \cdots + p^{ek}$ など) のときも、呼ぶ側が $p^k$ の表を持つ必要はありません。`completely_multiplicative_table` は、冪を使わず素数だけで篩い、$f(n) = f(n/p) f(p)$ とします。

`mobius_table` と `totient_table` は、$\mu(p^e)$ と $\varphi(p^e)$ を渡した `multiplicative_table` です。

`LeastPrimeFactorTable` は、奇数ごとの番号 (16 bit) と、冪ごとの $(p, e)$ と逆元を持ちます。`factorize` は、番号を引いて $(p, e)$ を書き、逆元を掛けて残りに進みます。割り算はしません。

## 前提と計算量

どの表も $O(N \log \log N)$ です。`LeastPrimeFactorTable` の記憶は $N$ byte ほどで、ほかの表は、答えのほかに $O(\sqrt N)$ と区画 1 つ分の作業の配列だけを使います。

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
