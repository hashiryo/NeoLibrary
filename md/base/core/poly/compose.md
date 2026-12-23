---
title: 合成と power projection
documentation_of: ../../neo/base/core/poly/compose.hpp
---

$f(g) \bmod x^n$ と、その転置に当たる power projection を求めます。どちらも手間は $O(M(n) \log n)$ ($M$ は畳み込みの手間) です。

```cpp
template <class Conv, class K> std::vector<K> compose(const std::vector<K>& f, const std::vector<K>& g, int n);
template <class Conv, class K> std::vector<K> power_projection(const std::vector<K>& g, const std::vector<K>& w, int len);
```

- `compose<Conv>(f, g, n)`: $f(g(x)) = \sum_k f_k\, g(x)^k$ の先頭 $n$ 項。
- `power_projection<Conv>(g, w, len)`: $\sum_i w_i [x^i] g(x)^k$ を $k = 0, 1, \dots, len - 1$ について求めます。$w$ の $m$ 番目だけを 1 にすると、$[x^m] g^k$ が全部の $k$ についてまとめて出ます。
- どちらも $g$ の定数項は 0 であることが要ります。$g$ の定数項が 0 でなければ、先に $f$ を $g(0)$ だけずらして ($f(g_0 + h) = \sum_j f^{(j)}(g_0)/j! \cdot h^j$)、$h = g - g_0$ と合成します。
- 核はテンプレート引数 `Conv` で受けます。省くと、include した核のうち `K` を受け持つ既定の核になります。

## 中身

Kinoshita–Li の方法です。power projection の答えは、$P(x) = \sum_i w_i x^{n-1-i}$ と置くと $[x^{n-1}]\, P(x) / (1 - y\, g(x))$ の $y^k$ の係数です。分母 $Q$ と分子 $P$ の両方に $Q(-x, y)$ を掛けると、分母は $x^2$ の式になり、分子は次数の偶奇が $n - 1$ と同じ項だけが効きます。そこで

<!-- textlint-disable ja-technical-writing/max-comma -->
$$Q'(x^2, y) = Q(x, y)\, Q(-x, y), \qquad x^{par}\, P'(x^2, y) = P(x, y)\, Q(-x, y) \text{ の偶奇が par の項}$$
<!-- textlint-enable ja-technical-writing/max-comma -->

と置き換えると、x の幅が半分に、y の次数が 2 倍になります。これを x の幅が 1 になるまで繰り返します。$g(0) = 0$ なので最後に残る分母は 1 で、割り算は要りません。

合成は、この計算を逆順に転置したものです。先に分母を全部の段について作り、$f$ の係数を y の側に置いて、幅 1 の段から元の幅まで戻します。1 段の転置は「$x$ を $x^2$ に広げ、$Q(-x, y)$ を掛け、y の上半分を取る」になります。

2 変数の多項式は、x の幅を $h$ として、$x^i y^j$ の係数を添字 $2 h j + i$ に置いた 1 本の配列で持ちます。段の計算には 2 通りの方法があり、核と長さで選びます。

- 核が積を変換と積と逆変換に分けて回せるとき ([ntt.md](../convolve/ntt.md) の「変換の使い回し」) は、分母の変換を 1 回だけ作り、[ntt_compose.hpp](../convolve/ntt_compose.md) の `descend` と `ascend` で段を続けて回します。長さ $4n$ (2 の冪に切り上げ) が $P - 1$ を割るときに使い、法が 998244353 なら $n \le 2^{21}$ です。
- それ以外のとき (任意の法など) は、`convolve` と `convolve_range` だけで回します。分母の定数項が 1 なのを使って $Q = 1 + y R$ と持ち、積の長さを $4n$ に収めます。

核を分けて回す方法では、$n$ を 2 の冪に切り上げた数が 128 以上なら、両端の段だけを 1 変数の短い変換で回します。1 本に並べる配列は長さが $4n$ 要り、その半分は 0 を置くための場所です。短い変換ではその分が要らず、変換の量が全体で 2 割近く減ります。

- 最初の 2 段は、$y$ の次数が 1 と 2 しかないので、$y^j$ の係数ごとに $x$ の多項式を変換します。power projection で $w$ の 0 でない項が 1 つだけのとき (合成の逆はいつもそうです) は、分子の $y^0$ の係数が $x$ の冪 1 つなので、その分の積は、分母の係数をずらすだけで求めます。
- 最後の 3 段は、$x$ の幅が 8、4、2 しかないので、$x^i$ の係数ごとに $y$ の多項式を変換します。
- どちらも、係数どうしの積は総当たりで足します。
