---
title: 多角形の重心 (PolygonCentroid)
documentation_of: ../../neo/base/core/geo/PolygonCentroid.hpp
---

頂点を境界順に並べた多角形について、三角形の面積と重心の接頭和を前計算し、全体の重心と、2 頂点を結ぶ弦で切った部分多角形の重心を $O(1)$ で返します。

```cpp
template <class K> class PolygonCentroid {
  PolygonCentroid();
  explicit PolygonCentroid(const std::vector<Point<K>> &ps);

  Point<long double> centroid() const;          // 多角形全体の重心
  Point<long double> centroid(int u, int v) const;  // 弦で切った部分多角形の重心
};
```

`ps` は多角形の頂点を境界に沿った順に並べたものです。3 頂点以上を前提にします。頂点は時計回りでも反時計回りでもかまいません。

`centroid(u, v)` は、頂点 `u` から境界に沿って頂点 `v` まで進む鎖 (`u`、`u + 1`、...、`v`。添字は頂点数を法とする) と、弦 `v -> u` が囲む部分多角形の重心を返します。`u != v` で、部分多角形の面積が 0 でないときに呼びます。反時計回りの多角形では、頂点 `u` から頂点 `v` へ向かう直線の右側の部分多角形になります。

```cpp
std::vector<Point<long long>> ps = {{4, 1}, {1, 3}, {-3, 2}, {-1, -2}, {2, -1}};
PolygonCentroid<long long> pc(ps);
pc.centroid(1, 3);  // 添字 1 から 3 へ進む鎖が囲む三角形の重心 (-1, 1)
```

反時計回りのとき、部分多角形は頂点 `u` から `v` へ進む鎖と弦 `v -> u` でできるので、`centroid(u, v)` はそのまま右側の部分の重心になります。AtCoder ABC472 F (Centroid of a Slice) の提出が使います。

## 中身

多角形を、基準点 $P_0$ (頂点 0) と各辺が作る符号付きの三角形の和とみなします。辺 $i$ の三角形の 2 倍の面積は $\mathrm{cross}(P_i - P_0, P_{i+1} - P_0)$、重心は $P_0 + ((P_i - P_0) + (P_{i+1} - P_0)) / 3$ です。辺ごとに、この面積と「面積 × 重心の $P_0$ からのずれの分子」を求め、辺の順に接頭和を積みます。全体の重心は、接頭和の最後の値から求めます。

弦で切った部分多角形は、鎖の辺の接頭和の差に、弦 `v -> u` の三角形の寄与を足して求めます。添字が一周するときは、接頭和の後ろの部分と先頭の部分を足します。三角形の寄与は辺ごとに足し引きするだけなので、部分多角形の重心も接頭和の差と 1 つの弦の寄与で $O(1)$ に求められます。

$K$ が整数のときは、面積と重心の接頭和を 2 段広い整数 (int と long long なら `__int128`) で正確に持ちます。頂点 0 から遠い小さい部分多角形を切り出すと、鎖の寄与と弦の寄与が大きく打ち消し合いますが、整数で正確に足し引きしてから最後に `long double` に直すので、桁落ちしません。`K` が浮動小数のときは `wide_t<wide_t<K>>` (float なら long double) で計算します。

- 構築は $O(N)$ です。
- `centroid()` と `centroid(u, v)` は $O(1)$ です。

実装は自分で書きました。式は AtCoder の講座「多角形」([https://info.atcoder.jp/entry/algorithm_lectures/polygon](https://info.atcoder.jp/entry/algorithm_lectures/polygon)) の三角形の和による面積と重心の説明を参考にしました。公開のライブラリのコードは写していません。

乱択で、整数の頂点からなる凸多角形 300 個 (時計回りを含む) と、原点から遠い小さな正方形 20 個について、全体とすべての弦の切り方の重心を、靴ひも公式を直接計算した独立な実装と突き合わせました。誤差は $10^{-9}$ 倍の相対の範囲に収まりました。ABC472 F の入力例 1 の 2 つの問いの値とも一致しました。
