---
title: 形式的冪級数
documentation_of: ../../neo/base/core/poly/fps.hpp
---

形式的冪級数の先頭 $n$ 項を求める道具です。

```cpp
template <class Conv, class K> std::vector<K> fps::inv(const std::vector<K>& f, int n);
template <class Conv, class K> std::vector<K> fps::div(const std::vector<K>& p, const std::vector<K>& f, int n);
template <class Conv, class K> std::vector<K> fps::log(const std::vector<K>& f, int n);
template <class Conv, class K> std::vector<K> fps::exp(const std::vector<K>& f, int n);
template <class Conv, class K> std::vector<K> fps::pow(const std::vector<K>& f, unsigned long long k, int n);
template <class Conv, class K> std::vector<K> fps::sqrt(const std::vector<K>& f, int n);
```

- `fps::inv<Conv>(f, n)`: $f g \equiv 1 \pmod{x^n}$ を満たす $g$ の先頭 $n$ 項。`f[0]` は逆元を持つことが要ります。
- `fps::div<Conv>(p, f, n)`: $p / f$ の先頭 $n$ 項。`f[0]` は逆元を持つことが要ります。`inv` で $1/f$ を作ってから掛けるより速いです。
- `fps::log<Conv>(f, n)`: $\log f$ の先頭 $n$ 項。`f[0] = 1` が要ります。
- `fps::exp<Conv>(f, n)`: $\exp f$ の先頭 $n$ 項。`f[0] = 0` が要ります。
- `fps::pow<Conv>(f, k, n)`: $f^k$ の先頭 $n$ 項 ($k \ge 0$)。`f[0] = 0` のときは、0 でない最初の次数 $v$ として $x^{vk}$ を外に出します。$0^0$ は 1 です。
- `fps::sqrt<Conv>(f, n)`: $\sqrt f$ の先頭 $n$ 項。平方根が無ければ空を返します。`f[0]` は 1 でなくてもかまいません (0 のときは、0 でない最初の次数 $v$ が偶数なら $x^{v/2}$ を外に出します)。残りの定数項の平方根は、`K` が `ZMod` なら値の小さい方を取り、平方根が無ければ空を返します。`K` が `ZMod` でない型では、定数項が 1 のときだけ扱います (それ以外は `assert` に反します)。

`f` と `p` は $n$ 項より短くても長くてもかまいません (足りない係数は 0 と見ます)。どの関数も $n \ge 1$ が要ります。核はテンプレート引数 `Conv` で受けます。省くと、include した核のうち `K` を受け持つ既定の核になります。

## 中身

どれも先頭の 32 項を漸化式で求め、そこから Newton 法で項の数を倍々に伸ばします。1 段は巡回の積だけで書き、列の変換を [Spectrum](../convolve/spectrum.md) に覚えて使い回します。作業場は、最後の段の大きさで最初に 1 回だけ取ります。変換の前後の足し引きや添字の掛け算は、[elementwise.hpp](elementwise.md) で 8 レーンずつ回します。以下、$\theta f$ は $x f'$ ($i$ 次の係数の $i$ 倍) で、1 段は $m$ 項から $2m$ 項へ伸ばします。

- `inv`: $f g = 1 + x^m e$ のとき $g (2 - f g) = g - x^m g e$ です。$e$ を $f g$ の $m$ 次から $2m - 1$ 次までで求め、$g$ の $m$ 次から $2m - 1$ 次までを $-g e$ の先頭にします。
- `div`: 商を $k$ 項ずつの区画 $q_0, q_1, \ldots$ に分け、前から求めます。$1/f$ は先頭 $k$ 項だけ作ります。$q_j$ は、$p - f (q_0 + x^k q_1 + \cdots)$ の区画 $j$ に $1/f$ を掛けたものの先頭 $k$ 項です。$f$ の窓と $q_i$ の変換を覚えておき、積を変換のまま足し合わせてから 1 回で戻します。区画を増やすと、変換は少し減りますが、積が増えます。$k$ は 2 の冪で、区画が 7 つまでになる最小のものにします ($n$ が 2 の冪なら 4 つです)。変換を使い回せない核では 2 つに分けます。$f$ の届かない窓は飛ばします。
  $f$ の次数 $d$ が $k / 2$ 以下なら、区画 $j$ に届くのは、1 つ前の区画の末尾 $d$ 項だけです。その $d$ 項と $f$ の、長さ $2d$ ほどの積で済ませます。窓を覚えないので、区画は $4d$ 項ほどに縮めて、いくつにでも分けられます。40 万項を 50 次の多項式で割る計算は、手元の M2 で 21 ms から 4.2 ms になりました。
- `log`: $\theta \log f = \theta f / f$ を `div` の方法で求め、$i$ 次の係数を $i$ で割ります。
- `exp`: $g = \exp f$ と $h = 1/g$ を並べて伸ばします。$D$ を $\theta f$ の先頭 $m$ 項とすると、$g D - \theta g$ は $x^m e$ の形になり、$g$ の残りは $g \cdot \theta^{-1}(\theta f + x^m h e)$ の $m$ 次から上です。$g D$ を $x^m - 1$ で割った余り $r$ は $\theta g + e$ なので、$h e$ は $h r - D$ の先頭 $m$ 項として求まります。$h$ は段の初めには $m/2$ 項まで持ち、`inv` の 1 段で $m$ 項に伸ばしてから使います。
- `pow`: 0 でない最初の次数を外に出した残りを $u$ とすると、$\theta (k \log u) = k\, \theta u / u$ です。これを `div` の方法で求め、そのまま `exp` の方法に渡します。$u$ の定数倍はこの式に効かないので、定数の $k$ 乗は `exp` の初めの値に入れます。
- `sqrt`: $s = \sqrt u$ と $h = 1/(2s)$ を並べて伸ばします。$s$ の残りは $(u - s^2) h$ の先頭です。$s^2$ の先頭 $m$ 項は $u$ と分かっているので、$s^2$ は長さ $m$ の巡回の積で足ります。

核が変換の口を持つときは、`exp` と `sqrt` の最後の段だけ、求める項を前半と後半に分けて、長さ $m$ の変換だけで回します。変換の計算の量はほとんど変わりませんが、長さが半分になるのでキャッシュに載りやすくなります。

$n$ が 2 の冪のとき、長さ $n$ の変換 1 本を単位にすると、変換の量は `inv` が 10、`div` と `log` が 11.5、`exp` が 15、`pow` が 26.5、`sqrt` が 9.5 です (変換どうしの積は数えていません)。`inv` で $n$ が 2 の冪でないときは、最後の段で伸ばす項が少なければ、使い回す変換より短い変換で積を作り直します。

核を差し替えると、998244353 でも $10^9 + 7$ でも動きます。変換を持たない核では、`Spectrum` が積のたびに `convolve_range` を呼ぶので、同じ関数がそのまま動きます。
