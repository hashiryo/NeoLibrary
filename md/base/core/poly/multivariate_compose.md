---
title: 多変数の多項式への合成
documentation_of: ../../neo/base/core/poly/multivariate_compose.hpp
---

1 変数の多項式 $f$ に $k$ 変数の多項式 $g$ を代入した $f(g(x_1, \dots, x_k))$ を、各変数 $x_j$ の次数が $n_j$ 未満の項に切り詰めて求めます。$N = \prod n_j$ として、手間は $O(N \log^2 N)$ (変数の数も係数に掛かる) です。

```cpp
template <class Conv, class K>
std::vector<K> multivariate_compose(const std::vector<int>& dim, const std::vector<K>& f, std::vector<K> g);
```

- `dim` は各変数の大きさ $n_j$ です。
- `g` は $N$ 個の係数で、$x_1^{e_1} \cdots x_k^{e_k}$ の係数が添字 $e_1 + n_1 (e_2 + n_2 (e_3 + \cdots))$ にあります。[multivariate_convolve](../convolve/multivariate.md) と同じ並びです。定数項は何でもかまいません。
- `f` は係数の列で、長さは何でもかまいません (法より短いこと)。
- 返り値は、`g` と同じ並びの $N$ 個です。
- 掛け算は `multivariate_convolve` を使うので、`K` は法がコンパイル時に決まった ntt_friendly な `ZMod` に限ります。核は使う側が [ntt.hpp](../convolve/ntt.md) などで include します。
- 変換の長さは $8N$ 以下なので、法が 998244353 なら $N \le 2^{20}$ が目安です。

## 例

$x, y$ の次数がどちらも 2 未満の項で、$g = 1 + x + y$ と $f(t) = t^2$ を合成します。$(1 + x + y)^2$ を切り詰めると $1 + 2x + 2y + 2xy$ です。

```cpp
using Z = ZMod<998244353>;
std::vector<Z> g = {1, 1, 1, 0};  // 1, x, y, xy の順
auto h = multivariate_compose({2, 2}, std::vector<Z>{0, 0, 1}, g);  // {1, 2, 2, 2}
```

すべての大きさが 2 なら、集合冪級数への合成 ([composite.hpp](../set_fps/composite.md) の `sps::poly_comp`) と同じ問題です。

## 中身

[zhoukangyang の記事](https://www.cnblogs.com/zkyJuruo/p/18809573) の 2025-04-15 の追記の方法です。$g_0$ を $g$ の $x_1 = 0$ の部分とすると、$g - g_0$ は $x_1$ で割り切れるので、次の式で $x_1$ だけの合成になります。

$$f(g) = \sum_{m < n_1} \frac{f^{(m)}(g_0)}{m!} (g - g_0)^m$$

係数の $f^{(m)}(g_0) / m!$ は変数が 1 つ少ない同じ問題なので、内側の変数から順に作ります。要る微分の本数は、残りの変数の $\sum (n_j - 1) + 1$ 本です。定数項は、先に $f$ をずらして ([taylor_shift](taylor_shift.md)) 消します。

変数は大きさの小さい順に外側に置きます。各段の合成は、まだ消していない内側の変数の多項式の環 $R$ を係数にした、$x$ の 1 変数の合成です。大きさで次のように選び分けます。

| 段 | 方法 |
| --- | --- |
| いちばん内側 ($R$ が定数) | [compose](compose.md) |
| 大きさ 2 | 掛け算 1 回 |
| 大きさ 40 以下 | Horner 法 |
| それより大きい | `compose` の汎用の道と同じ段を、係数を $R$ の要素にして回す Kinoshita–Li |

掛け算はどれも、必要な x の次数の範囲だけを求めます。多変数の畳み込みの graded の道 (次数の違う項を重みで分けて、1 変数の畳み込みを何回か足す) と同じ作りで、1 変数の畳み込みが範囲だけを取るので、全体の積を切り詰めるより変換の長さが半分で済みます。Horner 法では、$g - g_0$ が $x_1$ で割り切れることから、途中の値の次数を足す段ごとに 1 つずつ増やせます。

## 測った値

手元 (Apple M2、SIMDe) で $N = 2^{16}$ の乱数の入力を測ると、大きさが $256 \times 256$ で 0.12 秒、$16^4$ で 0.11 秒、$2^{16}$ (2 を 16 個) で 7 ms でした。$40^3$ ($N = 64000$) は 0.2 秒です。CI の x64-gcc (EPYC 9V74) では、procon-judge の self/poly/multivariate-composition の最大が $40^3$ の 120 ms で、$g$ の冪を区切って足す参照解は 1.8 秒でした。
