---
title: 線分アレンジメント
documentation_of: ../../neo/base/core/geo/SegmentArrangement.hpp
---

線分の集合を交点で分けて平面グラフを作ります。

```cpp
template <class K> class SegmentArrangement {
  explicit SegmentArrangement(const std::vector<Segment<K>>& ss);
  std::size_t vertex_size() const;
  std::size_t face_size() const;
  std::span<const int> out_edges(int v) const;
  Point<K> point(int v) const;
  int vertex(const Point<K>& p) const;
  int to_v(int e) const;
  int from_v(int e) const;
  int twin(int e) const;
  int next(int e) const;
  int prev(int e) const;
  int incident_face(int e) const;
  int component_e(int f) const;
  wide_t<K> area2(int f) const;
  wide_t<K> area(int f) const;
  bool is_outside(int f) const;
};
```

頂点は、線分の端点と、線分どうしの交点です。長さ 0 の線分は、辺の無い頂点になります。重なっている線分があっても、同じ 2 頂点を結ぶ辺は 1 本にまとめます。

- `out_edges(v)` は、頂点 $v$ から出る辺を反時計回りに並べたものです。辺は両方向に持ち、`twin(e)` は `e ^ 1` です。
- `next(e)` は、辺 $e$ の行き先で次に来る辺です。面は `next` をたどる閉路で、`incident_face(e)` がその番号、`component_e(f)` が面 $f$ の辺の 1 つです。
- `area2(f)` は面の面積の 2 倍で、囲む向きが反時計回りなら正、時計回りなら負です。`is_outside(f)` は面積が負かどうかで、連結成分ごとの外側の面を表します。
- `vertex(p)` は、点 $p$ にある頂点の番号です。頂点でない点を渡したときの値に意味はありません。

```cpp
std::vector<Segment<long double>> ss = {{{0, 0}, {2, 2}}, {{0, 2}, {2, 0}}, {{0, 0}, {2, 0}}};
SegmentArrangement<long double> sa(ss);
sa.vertex_size();         // 5。端点 4 個と交点 (1, 1)
sa.face_size();           // 2。三角形と、その外側
int v = sa.vertex({1, 1});
sa.out_edges(v).size();   // 4
```

`K` が整数のときは、交点の座標も整数になる入力で使います。そうでなければ、浮動小数か `Rational` を渡してください。

## 中身と計算量

線分の全ペアで交点を求め、交点がどの 2 本に乗るかを控えておいて、線分ごとの頂点の列を作ります。線分の数を $n$、交わるペアの数を $k$ として、$O(n^2 + k \log k)$ です。座標の範囲が離れているペアは、交点の計算の前に省きます。

浮動小数では、同じ交点でも、どの 2 本から計算したかで末尾の桁が変わります。座標を並べて、差が EPS (`Point.hpp` の `sgn` の $10^{-9}$) 以下で続く値を 1 つにそろえてから、同じ点をまとめます。
