---
title: 最小平均閉路 (Karp)
documentation_of: ../../neo/algo/compute/graph/minimum_mean_cycle.hpp
---

有向の重みつきグラフの、閉路の平均重み (辺の重みの和 / 辺の数) の最小を求めます。自己ループと平行な辺も閉路とみなします。

```cpp
struct MeanCycle {
  long long num;  // 平均は num / den
  long long den;  // den > 0 で、gcd(|num|, den) = 1
};
template <EdgeRange Es, class Ws>
std::optional<MeanCycle> minimum_mean_cycle(int n, const Es& es, const Ws& w);
```

辺 i は `es[i]` の `[0]` から `[1]` へ向かう辺です。重みは整数で、歩行の重みの和が符号つき 64 bit に収まること。閉路が無ければ `std::nullopt` を返します。頂点は 0 から n - 1 の番号です。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}, {2, 0}, {0, 2}};
std::vector<long long> w = {3, 1, 2, 9};
auto r = minimum_mean_cycle(3, es, w);
// 閉路 0 -> 1 -> 2 -> 0 の平均は (3 + 1 + 2) / 3 = 2。r->num = 2、r->den = 1
```

時間は $O(n m)$、記憶は $O(n + m)$ です。$n$ は頂点の数、$m$ は辺の数です。

## 値の形

平均は有理数なので、既約分数 `num / den` で返します。浮動小数点で返すと、丸めのぶんだけ最小の閉路を取り違えることがあります。整数の重みでは、最小の閉路は単純閉路に取れて長さが $n$ 以下なので、平均の分母も $n$ 以下です。比べる所は 128 bit の交差積で行います。

## 中身

`dp[k][v]` を、ちょうど $k$ 本の辺を使い、始点をどこにしてもよい歩行の終点 $v$ での重みの和の最小とします (`dp[0][v] = 0`)。閉路の平均の最小は

$$\min_v \max_{0 \le k < n} \frac{dp[n][v] - dp[k][v]}{n - k}$$

です (Karp 1978)。`dp[n][v]` が有限でない $v$ は飛ばします。`dp[n][v]` がどの $v$ でも有限でないことと、閉路が無いことは同じです。$n$ 本の辺を使う歩行は、$n$ 頂点のグラフでは同じ頂点を 2 回通るので閉路を含み、逆に閉路があれば、その上を何周かしてちょうど $n$ 本にする歩行があります。

DP は 2 回りします。1 回目で `dp[n]` を作り、2 回目で `dp[0]` から `dp[n - 1]` を作り直しながら、$v$ ごとに比の最大を集めます。表を全部持たずに済むので、記憶は $O(n + m)$ です。

## 閉路そのもの

値だけを返します。閉路が要るときは、返ってきた平均を $\lambda = \text{num} / \text{den}$ として、辺の重みを $\text{den} \cdot w - \text{num}$ に直します。閉路の重みの和は $\text{den} \cdot L \cdot (\bar{w} - \lambda)$ ($\bar{w}$ は閉路の平均) になるので、平均が最小の閉路だけが重み 0 になり、ほかの閉路は正になります。この重みで重み 0 の閉路を探せば、最小平均の閉路が 1 本見つかります。
