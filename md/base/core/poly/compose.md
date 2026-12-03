---
title: 合成
documentation_of: ../../neo/base/core/poly/compose.hpp
---

$f(g) \bmod x^n$ を求めます。

```cpp
template <class Conv, class K>
std::vector<K> compose(const std::vector<K>& f, const std::vector<K>& g, int n);
```

- `compose<Conv>(f, g, n)`: $f(g) \bmod x^n$ の $n$ 項の係数。手間は $O(M(n) \log n)$。
- $g$ の定数項は 0 であることが要ります。$g$ の定数項が 0 でなければ、先に $f$ を $g(0)$ だけずらして ($f(g_0 + h) = \sum_j f^{(j)}(g_0)/j! \cdot h^j$)、$h = g - g_0$ と合成します。
- 核はテンプレート引数 `Conv` で受け、畳み込みの共通の口と、核が持つ変換の口 (`dft`、`idft`、`even_dft`) に渡します。省くと、include した核のうち `K` を受け持つ既定の核になります。

## 中身

Kinoshita–Li の転置の power projection です。$g$ の分母

$$q_t(x, y) = \prod_{j < 2^t} (1 - y\, g(\omega^j x^{1/2^t}))$$

を $t = 0$ から順に作ります。$q_{t+1}$ は $q_t(\sqrt{x}, y) q_t(-\sqrt{x}, y)$ の偶数次の部分です。

y の次数が 2 倍になるので、y は Kronecker 置換で 1 本の配列に潰します。

そのあと $t$ を大きい方から 0 まで下げながら、$q_t$ を逆向きに掛けて窓を取ります。これが転置の段で、$f$ の係数が答えの係数に移ります。

分母を作る段は、核の口に合わせて 2 本の道を持ちます。

- 核が変換の口 (`dft`、`idft`、`even_dft`) を持ち、$n \ge 32$ で $4m \le 2^{20}$ のとき ($m$ は $n$ 以上の最小の 2 の冪): 変換の値を段から段へ持ち越します。段の配列は x を下位に置いた 1 本の配列で、1 段は `dft(4m)`、評価点の対の入れ替えで作る $Q_t(-x)$ の点ごとの積、`even_dft`、`idft(2m)` の 3 回の変換で済みます。次の段の順変換は要りません。
- それ以外のとき (核に変換の口が無い、`Naive` に回る法、`ntt_friendly` でない素数、実行時の法など): 段ごとに [x の次数][y の次数] の並びを stride で 1 本に潰し、範囲の積 (`convolve_range`) を組み直します。

転置の段はどちらの道でも `convolve_range` で回します。`Ntt` の核の変換の口は `ntt_friendly` な素数にしか無いので、変換を使えない法では範囲の積の道になります。
