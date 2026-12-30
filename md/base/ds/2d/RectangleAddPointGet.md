---
title: 長方形の加算と点の取得
documentation_of: ../../neo/base/ds/2d/RectangleAddPointGet.hpp
---

座標を先に固定した形で、長方形 `[l, r) × [d, u)` への加算と、点 `(x, y)` の値の取得を交互にできます。

```cpp
template <class T = int, class W = long long> class RectangleAddPointGet;
RectangleAddPointGet(const std::vector<std::array<T, 4>>& rects);  // これから加算する長方形を全部渡す {l, d, r, u}
void add(T l, T d, T r, T u, W w);  // 長方形に w を足す
W get(T x, T y) const;              // 点 (x, y) の値
```

加算する長方形は、作る前に全部渡しておきます (四隅の座標を先に固定するため)。`add` に渡す長方形の四隅の座標は、作るときに渡した `rects` に含まれる座標と同じであることを前提にします。1 回の加算も取得も $O(\log^2 N)$ です。

座標の型 `T` は `int` に収まる値で使います (内部の座標の表が `int` で持つので、`long long` で `int` の範囲を越える座標を渡すと順序がずれて結果が狂います)。長方形は `l <= r` かつ `d <= u` を前提にします (逆順の長方形を渡すと、空として扱わずに差し引きの符号が逆になります)。

## 中身

長方形の加算を、差分の四隅 `(l, d) += w`、`(r, d) -= w`、`(l, u) -= w`、`(r, u) += w` の点加算に直します。点の値は x 以下 y 以下の四隅の和になるので、x を座標圧縮した 2 次元 BIT で引きます。x の各節が持つ y は 1 本の配列に、節ごとの BIT も 1 本の配列に詰め、x の添字は値の範囲を 65536 個に分けた表で引きます。

procon-judge の yosupo-rectangle-add-point-get で、手書きの参照 (四隅と 2 次元 BIT) の 1.4 倍速かったです (x64-gcc で 1298 ms 対 1788 ms)。同じ問題では、作用だけを載せた KD 木 ([KdTree](../kd/KdTree.md)) の方が 2 倍速いので、問いの形に合わせて選びます。全部の操作を先に渡せるなら、オフラインの [OfflineRectangleAddPointGet](OfflineRectangleAddPointGet.md) の方が速いです。
