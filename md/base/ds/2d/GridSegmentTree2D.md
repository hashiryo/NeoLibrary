---
title: 格子の密な 2 次元セグメント木
documentation_of: ../../neo/base/ds/2d/GridSegmentTree2D.hpp
---

$H$ 行 $W$ 列の格子の全部のマスに値を置き、1 点の代入と長方形の積を $O(\log H \log W)$ で行います。

```cpp
template <class M> class GridSegmentTree2D;
GridSegmentTree2D(int h = 0, int w = 0);                    // 全部のマスが ti()
GridSegmentTree2D(int h, int w, const F& f);                // マス (i, j) の値が f(i, j)
GridSegmentTree2D(const std::vector<std::vector<T>>& a);    // マス (i, j) の値が a[i][j]
int height() const;
int width() const;
T get(int i, int j) const;
void set(int i, int j, T x);
void mul(int i, int j, T x);                            // op(今の値, x) にする
T prod(int u, int l, int d, int r) const;               // 行 [u, d)、列 [l, r) の長方形の積。空なら ti()
T all_prod() const;
```

モノイドは構造体 `M` で渡します (`using T`、`static T ti()`、`static T op(T, T)`)。`op` は可換とします。構築は $O(HW)$ で、値を $4HW$ 個持ちます。

```cpp
struct Min {
 using T = int;
 static T ti() { return 1 << 30; }
 static T op(T a, T b) { return a < b ? a : b; }
};
std::vector<std::vector<int>> a = {{5, 2, 7}, {4, 9, 1}};
GridSegmentTree2D<Min> t(a);
t.prod(0, 0, 2, 2);  // 2。左上の 2 × 2
t.set(1, 2, 8);
t.prod(1, 0, 2, 3);  // 4。下の行
t.all_prod();        // 2
```

`prod` の引数は、上の行、左の列、下の行、右の列の順です。

## 使い分け

- マスの一部にしか値が無いなら、点を先に渡して圧縮する [PointSegmentTree2D](PointSegmentTree2D.md) を使います。
- 値が足し引きできて、1 点の加算と長方形の和だけなら、[Fenwick2D](Fenwick2D.md) のほうが速く、メモリも少なく済みます。

## 中身

行のセグメント木の節ごとに、列のセグメント木を 1 本の配列で持ちます。長方形の列を覆う節の番号は、どの行の節でも同じです。行と列を覆う節の番号を先に集めておけば、2 重のループで畳むだけになり、節ごとに分岐の予測が外れません。

もとは [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Segment_Tree_2D.cpp` (CC0-1.0) の写しで、口をほかの部品にそろえて書き直しました。1000 × 1000 の格子で、`prod` は写しの 2 倍速く、構築と `set` は同じです (手元の Apple M2 Max、gcc 15)。
