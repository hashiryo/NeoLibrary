---
title: relaxed (オンライン) の畳み込み
documentation_of: ../../neo/base/core/poly/relaxed.hpp
---

係数を 1 つずつ受け取り、積の係数を次数の順に返す畳み込みです。計算量は $O(n \log^2 n)$ ($n$ は `next` を呼んだ回数) です。

```cpp
template <class K, class Conv> struct relaxed::SemiRelaxedConvolution;
template <class K, class Conv> struct relaxed::Convolution;
template <class Conv, class K> std::vector<K> relaxed::exp(const std::vector<K>& f, int n);
template <class Conv, class K> std::vector<K> relaxed::inv(const std::vector<K>& f, int n);
```

- `relaxed::SemiRelaxedConvolution<K, Conv> s(g)`: $g$ を構築で全部受け取り (オフライン)、`s.next(f_i)` が $(f g)_i$ を返します。
- `relaxed::Convolution<K, Conv> s`: $f$ と $g$ の両方を `s.next(f_i, g_i)` で受け取り、$(f g)_i$ を返します。
- `relaxed::exp<Conv>(f, n)` と `relaxed::inv<Conv>(f, n)`: `fps::exp` と `fps::inv` と同じ値の先頭 $n$ 項。どちらも上の畳み込みの上で係数を 1 つずつ決めます。

どちらもまだ渡していない次数の係数は 0 として扱います。`next` は何回でも呼べて、$i$ 回目 (0 始まり) の呼び出しが $i$ 次の係数を返します。長さ 0 は `next` を 1 回も呼ばないことで、`SemiRelaxedConvolution` の $g$ は空でもかまいません。$f$ と $g$ の長さが違う場合も、短い側を 0 で埋めた積の係数になります。あとから渡す係数が前の次数に影響することはありません。

係数の型 `K` が先頭のテンプレート引数です。クラステンプレートは既定の引数のあとに既定の無い引数を置けないためです。`SemiRelaxedConvolution<Z>` は include した核が既定になり、`SemiRelaxedConvolution<Z, NttScalar>` のように核を名指しすることもできます。

`t` 回目の呼び出しで $2^k \mid t$ となる大きさ $2^k$ の $f$ のブロック ($t - 2^k$ から $t$ の手前まで) と、$g$ のブロック ($2^k$ から $2^{k+1}$ の手前まで) の積を 1 回の畳み込みで足します。両方がオンラインのときは転置の対も $t \ge 2^{k+1}$ で取ります。$t = 2^{k+1}$ のときは同じ正方形になるので 1 回だけです。0 次の行と列 ($f_0 g_j$ と $f_i g_0$) は `next` の中で直接足します。分割は hly1204 さんの記事 (UOJ のブログ 7319) の平方分割を、再帰でなく `next` の反復に落としたものです。

内部では核の `convolve_range` を呼びます。核が変換の作り置きの口 (`Transform`、`forward`、`pointwise_mul`、`pointwise_mul_add`、`inverse`) も持つときは、先に渡し終えた側のブロックの変換を 1 回だけ作って使い回します。半オンラインは $g$ のブロック ($2^k$ から $2^{k+1}$ の手前まで) の変換、両方オンラインは $f$ と $g$ の両方のブロックの変換を作り置きします。対角の積 ($t = 2^{k+1}$) は変換 2 つを掛けるだけで、転置の対は 2 つの積を 1 回の逆変換にまとめます。変換の口を持たない核 (`Naive` など) では `convolve_range` だけで動きます。

ブロックの積のうち、短い側が 32 項以下のときは核を呼ばずに直接の二重ループで足します。核の `convolve_range` は呼ぶたびに幅 $m + 64$ の作業の配列を作り直すので、`next` が 1 つずつ渡す小さいブロックではその手間が掛け算より大きくなります。`ZMod` のときは値を法未満に直して `unsigned long long` にため、16 項ごとに法で畳みます。

どちらかのブロックがすべて 0 の積は計算しません。`f` は 0 でない最後の係数の次を覚えておき、ブロックの終わりがそれ以下なら飛ばします。`g` のブロックは最初に使うときにすべて 0 かを見て、0 ならそのあとも飛ばします。両方がオンラインの版も同じで、`f` と `g` の両方で見ます。短い多項式を 0 で埋めた列を渡すと積の大半が 0 になるので、この場合は大きく速くなります。計算量は飛ばす分だけ軽くなり、最悪は $O(n \log^2 n)$ のままです。

手元の Apple M2 Max で、self-ntt-relaxed-convolution の 31 ケースの合計は、半オンライン (lib-neo) が 772.0 ms から 361.1 ms (0.47 倍)、両方オンライン (lib-neo-full) が 1522.3 ms から 540.9 ms (0.36 倍) になりました (前の版と交互に回した 4 回の最小値、load average 19〜42)。

`exp` と `inv` は、オフライン側を $(k f_k)$ と $(f_{k+1})$ にできるので、半オンラインの 1 本で書けます。両方オンラインの版より 1.6〜1.7 倍速いです。

## 連立の不動点に使うとき

木やグラフの上の DP で、頂点ごとの列を連立の不動点として決めるときは、2 つに気をつけます。1 つは、`next` に渡す係数の列と、返り値を足す列を分けることです。`next` が返すのは渡した係数までの積の係数なので、同じ列に足し込むと、まだ決めていない係数が混ざります。もう 1 つは、次数 k の係数を全頂点で決めてから、その係数を `next` に渡すことです。k 次の係数は k - 1 次までの返り値だけで決まりますが、1 つの頂点の k 次の係数を渡すと、その `next` の k 次の返り値がその場で入れ替わり、同じ辺を共有する別の頂点の k 次の係数を読むときに混ざります。

```cpp
// 道ごとに半オンラインの畳み込みを 2 本持ち、d[s][k] を次数の順に決める (abc213-h の形、初期条件は省く)
// feed[s]: d[s] を渡す畳み込み、read[s]: 返り値を d[s] に足す畳み込み、last[e]: 畳み込み e が返した最新の係数
for (int k = 0; k <= T; ++k) {
  for (int s = 0; s < N; ++s)  // 先に全頂点の k 次の係数を決める (k - 1 次までの返り値だけを見る)
    for (int e : read[s]) d[s][k] += last[e];
  for (int s = 0; s < N; ++s)  // 決めてから渡す。next が k 次の返り値を返す
    for (int e : feed[s]) last[e] = (e & 1) ? from_b[e >> 1].next(d[s][k]) : from_a[e >> 1].next(d[s][k]);
}
```
