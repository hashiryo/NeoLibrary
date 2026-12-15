---
title: ラベル付きグラフの数え上げ
documentation_of: ../../neo/algo/count/graph/labeled_graph_count.hpp
---

頂点に 1 から $n$ の番号が付いた (頂点を区別する) 単純無向グラフの数を、法 $P$ で求めます。自己ループと多重辺はありません。$T$ は `ZMod<P>` などの体で、$P$ は素数です。

```cpp
template <class T> T labeled_graph_count(int n);
template <class T> std::vector<T> labeled_graph_counts(int n);
template <class T, class Conv = convolve_internal::Auto> T connected_labeled_graph_count(int n);
template <class T, class Conv = convolve_internal::Auto> std::vector<T> connected_labeled_graph_counts(int n);
template <class T> T labeled_graph_count_with_edges(int n, long long m);
```

| 関数 | 返すもの | 時間 |
| --- | --- | --- |
| `labeled_graph_count<T>(n)` | $n$ 頂点のグラフの数 $2^{n(n-1)/2}$ | $O(\log n)$ |
| `labeled_graph_counts<T>(n)` | 上の $n = 0, 1, \dots, N$ の列 (引数の $N$ まで) | $O(N)$ |
| `connected_labeled_graph_count<T>(n)` | $n$ 頂点の連結なグラフの数 | $O(M(n))$ |
| `connected_labeled_graph_counts<T>(n)` | 上の $n = 0, 1, \dots, N$ の列 | $O(M(N))$ |
| `labeled_graph_count_with_edges<T>(n, m)` | $n$ 頂点で辺がちょうど $m$ 本のグラフの数 $\binom{n(n-1)/2}{m}$ | $O(\min(m, e - m))$ ほど |

返す列の 0 番目は、グラフの数が 1 (辺の無いグラフ)、連結なグラフの数が 0 です。

```cpp
using Mint = ZMod<998244353>;
auto c = connected_labeled_graph_counts<Mint>(6);
// c[1] = 1, c[2] = 1, c[3] = 4, c[4] = 38, c[5] = 728, c[6] = 26704
Mint g = labeled_graph_count_with_edges<Mint>(4, 2);  // C(6, 2) = 15
```

連結なグラフの数は指数型母関数の log で求めるので、核を `Conv` で受けます。使う側で `neo/base/core/convolve/ntt.hpp` などの核を include してください。法が 998244353 のような $2^{20} \mid P - 1$ の素数なら NTT で $O(N \log N)$ になり、$N = 10^6$ でも 1 秒未満です (手元の Apple M2 Max で 0.2 秒)。$N$ は法 $P$ より小さいことが要ります ($i!$ の逆元を作るため。998244353 なら $N < 998244353$ で、目安は $10^6$)。

辺の数がちょうど $m$ 本の数は、Lucas の定理で $P$ 進の桁ごとに求めるので、$n$ が $P$ より大きくてもかまいません。時間は桁ごとの $\min(m_i, e_i - m_i)$ の和に比例し、$m$ が小さいか $e - m$ が小さいときに速いです。

辺の数と連結を両方決めた数 ($n$ 頂点、$m$ 辺の連結なグラフの数) は用意していません。2 変数の母関数の log が要り、今の 1 変数の FPS の口では書けないためです。

## 中身

全体の数は $2^{\binom{n}{2}}$ です。列は、$2^{i-1}$ を掛けながら $g_i = 2^{\binom{i}{2}}$ を作ります。

連結なグラフの数は、指数型母関数 $G(x) = \sum_{i \ge 0} 2^{\binom{i}{2}} \frac{x^i}{i!}$ を使って $C(x) = \log G(x)$ とし、$c_i = i! [x^i] C$ で出します。$G(0) = 1$ なので `fps::log` がそのまま使えます。$c_0 = 0$、$c_1 = 1$、$c_2 = 1$、$c_3 = 4$、$c_4 = 38$、$c_5 = 728$、$c_6 = 26704$ になります。

辺の数がちょうど $m$ 本の数は $\binom{n(n-1)/2}{m}$ で、Lucas の定理で $P$ 進の桁ごとに $\binom{e_i}{m_i}$ を掛けます。桁の $\binom{a}{b}$ は $\min(b, a - b)$ 回の掛け算と $b!$ の逆元で求めます。$m_i > e_i$ の桁があれば 0 です。

n = 0 から 6 までの全グラフの列挙と、$c_n = 2^{\binom{n}{2}} - \sum_{k=1}^{n-1} \binom{n-1}{k-1} c_k 2^{\binom{n-k}{2}}$ の漸化式 ($N = 2000$) で答えを確かめ、辺の数つきの数はパスカルの三角形 ($e \le 1770$) と、$m \le 10$ の直接の積で確かめています。
