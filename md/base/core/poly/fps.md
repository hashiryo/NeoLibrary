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
- `fps::sqrt<Conv>(f, n)`: $\sqrt f$ の先頭 $n$ 項。平方根が無ければ空を返します。`f[0]` は 1 でなくてもかまいません (0 のときは、0 でない最初の次数 $v$ が偶数なら $x^{v/2}$ を外に出し、定数 $c$ の平方根は `ZMod` なら `sqrt_mod` で求めます)。

`f` と `p` は $n$ 項より短くても長くてもかまいません (足りない係数は 0 と見ます)。核はテンプレート引数 `Conv` で受けます。省くと、include した核のうち `K` を受け持つ既定の核になります。

## 中身

どれも先頭の 32 項を漸化式で求め、そこから Newton 法で項の数を倍々に伸ばします。$m$ 項から $2m$ 項への 1 段は長さ $2m$ の巡回の積だけで書き、列の変換を [Spectrum](../convolve/spectrum.md) に覚えて使い回します。以下、$\theta f$ は $x f'$ ($i$ 次の係数の $i$ 倍) です。

- `inv`: $f g = 1 + x^m e$ のとき $g (2 - f g) = g - x^m g e$ です。1 段で $e$ を $f g$ の $m$ 次から $2m - 1$ 次までで求め、$g$ の $m$ 次から $2m - 1$ 次までを $-g e$ の先頭にします。
- `div`: $1/f$ は先頭 $\lceil n/2 \rceil$ 項だけ作ります。それを $p$ に掛けて商の前半を作り、$p - f q$ の残りにもう一度 $1/f$ を掛けて後半にします。
- `log`: $\theta \log f = \theta f / f$ を `div` で求め、$i$ 次の係数を $i$ で割ります。
- `exp`: $g = \exp f$ と $h = 1/g$ を並べて伸ばします。先頭 $m$ 項が揃った $g$ について、$\theta g - g\, \theta f$ は $x^m$ から始まり、それに $h$ を掛けたものから $g$ の残りが求まります。$h$ は同じ段で `inv` の 1 段を回して伸ばします。
- `pow`: 0 でない最初の次数を外に出し、先頭を 1 にした級数を `log` と `exp` で $k$ 乗し、定数の $k$ 乗を掛けて戻します。
- `sqrt`: $s = \sqrt u$ と $h = 1/s$ を並べて伸ばします。先頭 $m$ 項が揃った $s$ について、$s$ の残りは $(u - s^2) / (2s)$ の先頭です。

$n$ が 2 の冪のとき、長さ $n$ の変換 1 本を単位にすると、変換の本数は `inv` が 10、`div` と `log` が 13、`exp` が 17、`pow` が 30、`sqrt` が 11 です (変換どうしの積は数えていません)。$n$ が 2 の冪でないときは、最後の段で伸ばす項が少なければ、使い回す変換より短い変換で積を作り直します。

核を差し替えると、998244353 でも $10^9 + 7$ でも動きます。変換を持たない核では、`Spectrum` が積のたびに `convolve_range` を呼ぶので、同じ関数がそのまま動きます。
