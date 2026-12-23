---
title: 角度と偏角の比較
documentation_of: ../../neo/base/core/geo/angle.hpp
---

角度の変換、回転、偏角の比較と並べ替えを置きます。

```cpp
long double radian_to_degree(long double r);
long double degree_to_radian(long double d);
long double normalize_radian(long double r);
template <class K> long double angle(const Point<K>& p);
template <class K> long double angle(const Point<K>& p, const Point<K>& q);
template <class K> Affine<K> rotate(long double theta);
template <class K> Affine<K> rotate(const Point<K>& p, long double theta);
template <class K> Affine<K> rotate90(const Point<K>& p);
template <class K> class AngleComp;
template <class K> void sort_by_angle(std::vector<Point<K>>& ps);
```

`angle(p)` は点の偏角、`angle(p, q)` は 2 点のなす角です。`rotate` は原点または点 `p` のまわりの回転のアフィン変換を返します。`rotate90` は点 `p` のまわりの 90 度回転です。

`AngleComp` は偏角の比較で、$-\pi < \theta \le \pi$ の順に並べます。座標が整数なら外積の符号で比べるので exact です。`SegmentArrangement` の辺の並べ替えに使います。

`sort_by_angle(ps)` は `ps` を `AngleComp` の順 (原点は偏角 0) に並べます。同じ向きの点どうしの順は決めません。整数の座標で絶対値が $2^{51}$ 以下の大きい列は、偏角の順を崩さない 31 bit の値 (象限ごとの比を `double` で求めたもの) を鍵に [radix_sort](../util/radix_sort.md) してから、鍵が同じ区間だけを `AngleComp` で並べ直します。鍵は偏角について単調なので、結果は `std::sort` と同じです。手元 (Apple M2) では、乱数の点 20 万個が 29 ms から 4 ms になりました。
