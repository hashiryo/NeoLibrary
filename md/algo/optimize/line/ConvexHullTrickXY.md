---
title: 方向で引く凸包チャート
documentation_of: ../../neo/algo/optimize/line/ConvexHullTrickXY.hpp
---

点 (a, b) を足しながら、方向 (x, y) での a x + b y の最大と最小を引きます。点を足す順も、問う方向の順も問いません。

```cpp
template <class T= long long> class ConvexHullTrickXY;
```

1 変数の x で引く凸包チャート ([LiChaoTree](LiChaoTree.md)、[MonotoneCHT](MonotoneCHT.md)) との違いは、問いが方向 (x, y) であることです。y ≠ 0 のときは、比 x / y の上で直線の包絡を引くことになります。y = 0 のときは、a の最大と最小から答えます。たとえば yukicoder No.2012 (Largest Triangle) の、a x + b y の形の積を x と y の組で問う形がこれです。

## 使い方

```cpp
ConvexHullTrickXY<long long> c;
c.insert(a, b);                   // 点 (a, b) を足す
long long mx= c.get_max(x, y);    // (a, b) についての a x + b y の最大
long long mn= c.get_min(x, y);    // (a, b) についての a x + b y の最小
```

三角形 O P_i P_j の面積の 2 倍は |x_i y_j - x_j y_i| です。点 (x_j, -y_j) を足して方向 (y_i, x_i) で引くと、x_j y_i - x_i y_j が出ます。

```cpp
ConvexHullTrickXY<long long> c;
for(int j= 0; j < n; ++j) c.insert(x[j], -y[j]);
long long ans= 0;
for(int i= 0; i < n; ++i) ans= std::max(ans, c.get_max(y[i], x[i]));
```

| 口 | 中身 |
| --- | --- |
| `insert(a, b)` | 点 (a, b) を足す。O(log n) |
| `get_max(x, y)` | a x + b y の最大。O(log n) |
| `get_min(x, y)` | a x + b y の最小。O(log n) |
| `empty()` | 点を 1 つも足していないか |

点を 1 つも足さないうちの問いは未定義です。

## 中身

上側の包絡を 2 本持ちます。最大はそのまま、最小は点の符号を反転した最大で持ちます。傾きの順を問わない動的な凸包チャートを、傾きを鍵にした `std::multiset` で持ち、足したときに要らなくなった直線を消します。消える直線は 1 本あたり高々 1 回なので、`insert` は償却 O(log n) です。

交点の位置は整数の比 (分子, 分母) で厳密に持ち、比べるときは `__int128` の積で交差して掛けます。今の Library の ConvexHullTrick_XY は交点を `long double` で持ちますが、こちらは座標が大きくても比較が狂いません。等しい傾きの直線は、切片の大きいほうだけを残します。

## オーバーフロー

- `T` は 64 bit までの符号付き整数です。
- `a x + b y` が `T` に収まる必要があります。
- 交点の比較で掛ける差の積 (b の差と a の差、b の差と y、a の差と x) が `__int128` に収まる必要があります。
- `insert` に渡す a と b は、符号を反転しても `T` に収まる必要があります (最小の値は渡せません)。

傾きの順を問わない 1 変数の凸包チャートは、この型の内部 (`convex_hull_trick_xy_internal::UpperHull`) にあります。今は公開していません。
