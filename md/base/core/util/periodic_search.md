---
title: 周期数列の極値探索 (Fibonacci 探索)
documentation_of: ../../neo/base/core/util/periodic_search.hpp
---

周期 n の数列 f ($f(i+n)=f(i)$) の極小点か極大点を 1 つ、Fibonacci 探索で求めます。AtCoder Algorithm Lectures の「極値探索アルゴリズム」9.2 節の算法です。

$f(i-1)\geq f(i)\leq f(i+1)$ (添字は $n$ を法とし、等号を含む) を満たす $i$ を極小点といい、不等号を逆にしたものを極大点といいます。単峰 (最小値の所だけ平らでよく、そこへ向かって狭義に減り、そこから狭義に増える) な周期数列では、極小点はすべて最小点です。

```cpp
template <class F> auto periodic_local_min(const F& f, long long n);            // (添字, f(添字))
template <class F> auto periodic_local_max(const F& f, long long n);            // (添字, f(添字))
template <class Less> long long periodic_local_min_by(const Less& less, long long n);  // 添字
template <class Less> long long periodic_local_max_by(const Less& less, long long n);  // 添字
```

値の形は [fibonacci_search](../../algo/optimize/search/fibonacci_search.md) と同じく、添字と f(添字) の組を返します。添字は 0 以上 n 未満です。`n == 1` のときは 0 を返し、f を 1 回だけ呼びます。

比べる形は、`less(i, j)` が $f(i) < f(j)$ を返すように渡し、添字だけを返します。値を作らずに比べたいとき (凸多角形の頂点の内積を外積で比べるなど) に使います。極小点と極大点のどちらも同じ `less` を渡します。

f と less を呼ぶ回数は、$F_k\geq n$ となる最小の正整数 $k$ 以下です。$F_0=0$、$F_1=1$ の Fibonacci 数で、$n=2\cdot 10^5$ なら $k=28$ です。f は 0 以上 n 未満の添字でだけ呼び、同じ添字を 2 度呼びません。

$n$ は $F_{90}=2880067194370816120$ 以下に限ります。`fibonacci_length` と `fib_search` の中で作る $2n$、$n+F_{k+1}$、$l+r-m$ が `long long` に収まる上限です。$n=F_{90}$ では $n+F_{91}=F_{92}=7540113804746346429$ が `long long` に収まり、$n=F_{90}+1$ では $n+F_{92}$ が $F_{93}=12200160415121876738$ を超えます。上限を超えると先頭の `assert` で止まります。

## 使い方

```cpp
// 円環に並んだ値の最小
vector<long long> a = {3, 1, 4, 1, 5, 9, 2, 6};
auto [i, ai] = periodic_local_min([&](long long j) { return a[j]; }, (long long)a.size());

// 凸多角形の頂点を、方向 d に射影したときの最大 (内積の最大)
auto [k, val] = periodic_local_max([&](long long j) { return dot(ps[j], d); }, (long long)ps.size());

// 値を返さず、添字どうしの比較だけで最大を求める
long long k2 = periodic_local_max_by([&](long long i, long long j) { return dot(ps[i], d) < dot(ps[j], d); }, (long long)ps.size());
```

## 中身

$g(i)=f(i \bmod n)$ ($0\leq i\leq 2n$) とし、それ以外は $+\infty$ とします。$F_k\geq n$ となる最小の $k$ を取り、$l=n-F_k$、$m=n$、$r=n+F_{k+1}$ から始めます。核は記事 6.1 節の `Fibonacci_Search_For_Fibonacci_Length` で、左右の区間の長さが隣り合う Fibonacci 数であることを保ったまま 3 点を更新します。$g$ は周期 $n$ なので、$i$ と $i+n$ の両方が評価されることがあります。f には同じ添字を 2 度渡さないよう、一度取った値を覚えて使い回します。

極大点は値の符号を反転して求めず、比較の向きだけを変えます。符号なしの型と、最小値の近くの値で壊れるためです。範囲の外は、最小なら $+\infty$、最大なら $-\infty$ として扱います。

## 注意

- `less` は f の値の狭義の順序 (f(i) < f(j)) にしてください。等号を含む比較を渡すと壊れます。
- 単峰でない周期数列では、返すのは極小点 (極大点) の 1 つで、最小点 (最大点) とは限りません。
