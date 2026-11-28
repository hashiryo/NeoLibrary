---
title: 商の列挙と floor(N/i) の配列
documentation_of: ../../neo/base/core/nt/quotient.hpp
---

$\lfloor N/i \rfloor$ が同じになる $i$ の区間を列挙する関数と、$F(n) = \sum_{i=1}^n f(i)$ を $n \in S = \{\lfloor N/x \rfloor \mid 1 \le x \le N\}$ の所だけ持つ配列です。

```cpp
std::vector<std::tuple<unsigned long long, unsigned long long, unsigned long long>>
enumerate_quotients(unsigned long long N);
// (q, l, r): i in (l, r] のとき floor(N/i) = q

template <class T> struct CumSumQuotient {
 explicit CumSumQuotient(unsigned long long N);
 T& operator[](unsigned long long n);  // n in S
 T operator()(unsigned long long n) const;
 void add(unsigned long long i, T v);  // f(i) <- f(i) + v
 T sum(unsigned long long n) const;    // F(n)
 T sum() const;                        // F(N)
 // +=、-=、単項 -、スカラー倍、2 つの + と -
};
```

`enumerate_quotients` は区間を $q$ の昇順で返します。$N = 10$ なら `(1, 5, 10)`、`(2, 3, 5)`、`(3, 2, 3)`、`(5, 1, 2)`、`(10, 0, 1)` の 5 つです。区間の数は $\lfloor 2\sqrt{N} \rfloor$ ほどで、計算量は $O(\sqrt{N})$ です。

`CumSumQuotient` は $n \le K = \lfloor\sqrt N\rfloor$ を `X[n]`、$n > K$ を `X[K + N/n]` に置きます。`add(i, v)` は $F(n)$ を $n \ge i$ の所へ足します。今の Library の `add` は $i > K + N/i$ のときに何もしないため、$i$ が $N/j$ の形の大きい値だと $F(N)$ が変わらない不具合がありました。ここでは `X[K + j]` ($j \le N/i$) と `X[i..K]` の両方を足す形にして、どの $i$ でも正しく動きます。`sum()` も $N = 1$ で `X[K + 1]` が $F(N)$ と違う位置になるので、$N$ の位置を引きます。

$N = 10^{12}$ で 1999999 個の区間が出ます。`add` は $O(\sqrt N)$、$n$ を引くのは $O(1)$、2 つの配列の加減算は $O(\sqrt N)$ です。

`enumerate_quotients` の return は `std::reverse(ret.begin(), ret.end()); return ret;` と書いています。`return std::reverse(...), ret;` と書くと、return の式が id-expression でないので暗黙の move が効かず、ret がコピーされます。$N = 10^{12}$ ではコピーが 48 MB になり、CI の x64 のメモリが 95 MB になっていました (今の Library は 52 MB)。直した版は手元の Apple M2 Max で 95 MB から 48 MB、CI の x64-gcc (AMD EPYC 9V74) で 95 MB から 49 MB になりました。

procon-judge の `yosupo-enumerate-quotients` ($N = 10^{12}$) の手元の Apple M2 Max で、新しい実装は最大 300 ms、今の Library は 368 ms でした。`CumSumQuotient` は `self-nt-cum-sum-quotient` で、$N \le 200$ の素朴な累積和と、2 つの配列の加減算を突き合わせています。

CI の同じ CPU モデル (Intel Xeon 6975P-C) の x64-gcc では、古い版が 104 ms、95 MB で、今の Library が 88 ms、52 MB でした。区間を 1 つ作るのに `N / l` と `N / q` で整数の割り算を 2 回使うのに対し、今の Library は double の割り算 1 回で区切るためです。区間 1 つあたりの割り算を 1 回にした版も procon-judge の `_shared/nt/quotient_alt.hpp` に置いて書き比べています。別の回に当たった AMD EPYC 9V74 の x64-gcc で、その版の合計が 748 ms、今の版が 866 ms でした (1 割ほど速い)。
