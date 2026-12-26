---
title: 直線
documentation_of: ../../neo/base/core/geo/Line.hpp
---

直線 $p + t d$ と、その上の射影・交点・距離を置きます。

```cpp
template <class K> struct Line {
  Point<K> p, d;
  Line();
  Line(const Point<K>& p, const Point<K>& d);
  Line(K a, K b, K c);          // ax + by + c = 0
  int where(const Point<K>& q) const;   // +1: 左, 0: 上, -1: 右
  Point<K> project(const Point<K>& q) const;
  std::tuple<K, K, K> coef() const;
  template <class In> static Line read(In& in);   // 通る 2 点を >>
  template <class Out> void write(Out& out) const; // 通る 2 点を "x1 y1 x2 y2" で <<
};
template <class K> Line<K> line_through(const Point<K>& p, const Point<K>& q);
template <class K> bool is_parallel(const Line<K>& l, const Line<K>& m);
template <class K> bool is_orthogonal(const Line<K>& l, const Line<K>& m);
template <class K> std::vector<Point<K>> cross_points(const Line<K>& l, const Line<K>& m);
template <class K> Line<K> bisector(const Point<K>& p, const Point<K>& q);
template <class K> wide_t<K> dist2(const Line<K>& l, const Point<K>& p);
template <class K> long double dist(const Line<K>& l, const Point<K>& p);
template <class K> Affine<K> reflect(const Line<K>& l);
```

`where` は直線の左側を $+1$、直線上を $0$、右側を $-1$ とします。`project` は点の直線への射影です。`cross_points` は 1 点で交わるならその点、平行で交わらないなら空、同じ直線なら 2 点を返します。

文字の形は、直線が通る 2 点を `x1 y1 x2 y2` の順に並べた形です。`read` は 2 点を通る直線を作り (`line_through` と同じ)、`write` は `p` と `p + d` の 2 点を書きます。`read` と `write` は `In` と `Out` をテンプレートに取るので、`istream` と `ostream` にも `Scanner` と `Printer` にも使えます。`operator>>` と `operator<<` はこの 2 つを呼ぶ包みです。前の `p + td` の見やすい形はやめました。

`reflect(l)` は直線 `l` に対する折り返しのアフィン変換を返します。点 `p` の折り返しは `reflect(l)(p)` です。

`dist2` は距離の 2 乗、`dist` は距離です。

## 整数の座標

`K` が整数のとき、`where`、`is_parallel`、`is_orthogonal`、`==` と、`cross_points` が交わると答えるかどうかは正確です。`project` と `cross_points` が返す点は、格子点なら正確で、そうでなければ基準の点からのずれを切り捨てた点です。`dist2` は距離の 2 乗を切り捨てた値で、`dist` は切り捨てる前の値から計算します。座標の差が `K` に収まることと、`long long` では座標の絶対値が $10^9$ ほどまでであることを前提にします。

`ax + by + c = 0` の構築子、`bisector`、`reflect` は、途中の割り算が割り切れないと別の直線や点になるので、浮動小数の座標で使ってください。
