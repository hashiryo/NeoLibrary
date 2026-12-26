---
title: 線分
documentation_of: ../../neo/base/core/geo/Segment.hpp
---

線分 $p q$ と、その上の点の判定・最近点・交点・距離を置きます。

```cpp
template <class K> struct Segment {
  Point<K> p, q;
  bool on(const Point<K>& r) const;
  Point<K> closest_point(const Point<K>& r) const;
  long double length() const;
  template <class In> static Segment read(In& in);   // p、q の 2 点を >>
  template <class Out> void write(Out& out) const;   // p、q の 2 点を "px py qx qy" で <<
};
template <class K> std::vector<Point<K>> cross_points(const Segment<K>& s, const Line<K>& l);
template <class K> std::vector<Point<K>> cross_points(const Segment<K>& s, const Segment<K>& t);
enum class Intersection { crossing, touching, disjoint, overlap };
template <class K> Intersection intersection(const Segment<K>& s, const Segment<K>& t);
template <class K> wide_t<K> dist2(const Segment<K>& s, const Point<K>& p);
template <class K> long double dist(const Segment<K>& s, const Point<K>& p);
template <class K> long double dist(const Segment<K>& s, const Segment<K>& t);
```

`on` は点が線分の上 (両端を含む) かどうかです。`closest_point` は線分上の最も近い点を返します。`cross_points` は 1 点で交わるならその点、交わらないなら空、同じ直線上で重なるなら重なりの端点を返します。

文字の形は、`p` と `q` の 2 点を `px py qx qy` の順に並べた形です。`read` と `write` は `In` と `Out` をテンプレートに取るので、`istream` と `ostream` にも `Scanner` と `Printer` にも使えます。`operator>>` と `operator<<` はこの 2 つを呼ぶ包みです。前の `p---q` の見やすい形はやめました。

`intersection` は 2 つの線分の位置関係を `crossing`、`touching`、`disjoint`、`overlap` の 4 つに分けます。`dist2` と `dist` は、点・直線・線分との距離です。

`K` が整数のとき、`on`、`intersection` と、`cross_points` が空かどうかは正確です。`closest_point` と `cross_points` が返す点、`dist2`、`dist` の扱いと座標の前提は、[Line](Line.md) の「整数の座標」と同じです。両端が同じ 1 点の線分も渡せます。
