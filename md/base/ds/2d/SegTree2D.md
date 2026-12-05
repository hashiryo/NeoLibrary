---
title: 2 次元のセグメント木 (長方形の積)
documentation_of: ../../neo/base/ds/2d/SegTree2D.hpp
---

2 次元の点の集合について、長方形 `[l, r) × [d, u)` に入る点の値のモノイドの積を答えます。点の値は書き換えたり、モノイドで足したりできます。

```cpp
template <class M, class T = typename M::T> class SegTree2D;
SegTree2D(const std::vector<int>& x, const std::vector<int>& y, const std::vector<T>& v);  // 点 (x[i], y[i]) に値 v[i]
int size() const;
T get(int i) const;     // 点 i の値
void set(int i, T v);   // 点 i の (x, y) の値を v にする
void mul(int i, T v);   // op(今の値, v) にする
T prod(int l, int d, int r, int u) const;  // [l, r) × [d, u) の積。空なら ti()
```

モノイドは構造体 `M` で渡します (`using T`、`static T ti()`、`static T op`)。`op` は可換とします。同じ (x, y) の点が複数あっても、それぞれが別の点として残ります (値はまとまりません)。計算量は、構築が $O(N \log N)$、1 点の更新と長方形の積が $O(\log^2 N)$ です。

今の Library の `SegmentTree_2D` から移すときは 3 点が違います。座標は `int` で、点の座標は構築のときに `std::vector<int>` で渡します (`long long` の座標は `SegTree2DCoords` を使います)。`set` と `mul` は座標ではなく点の番号を受け、`get` も点の番号で受けます。`prod` の引数の順は今の Library と違います。

```cpp
prod(x_lo, y_lo, x_hi, y_hi);  // Neo の SegTree2D
prod(x_lo, x_hi, y_lo, y_hi);  // 今の Library の SegmentTree_2D
```

## 座標 (x, y) で点を引く

`SegTree2DCoords` は、座標の型 `X` をテンプレートにした同じ木です。`int` に収まらない座標 ($10^9$ を超える和など) も渡せます。

```cpp
template <class M, class T = typename M::T, class X = long long> class SegTree2DCoords;
SegTree2DCoords(const std::vector<X>& x, const std::vector<X>& y, const std::vector<T>& v);
int size() const;
void set(X x, X y, T v);   // 座標 (x, y) の点を v にする
void mul(X x, X y, T v);   // op(今の値, v) にする
T get(X x, X y) const;     // 座標 (x, y) の点の値。無ければ ti()
T prod(X l, X d, X r, X u) const;  // [l, r) × [d, u) の積。空なら ti()
```

```cpp
std::vector<long long> x = {-3, 5, -3}, y = {1, 2, 1};
std::vector<long long> v = {10, 20, 30};
SegTree2DCoords<Sum> st(x, y, v);  // Sum は ti() が 0、op が和のモノイド
st.get(-3, 1);         // 10 (同じ (x, y) の点のうち、点の番号が最小のもの)
st.mul(-3, 1, 5);      // (-3, 1) の点の値を 15 にする
st.prod(-4, 0, 4, 3);  // 15 + 30 + 20 = 65
```

同じ `(x, y)` の点が複数あるとき、`set`、`mul`、`get` が触るのは点の番号が最小の 1 つです。`prod` はその座標の点をすべて、別々の点として数えます。構築した点に無い座標を渡したときは、`set` と `mul` は何もせず、`get` は `ti()` を返します。

中では `SegTree2D` を座標の順位で作り、x と y の座標の一覧 (重複なし、昇順) を持ちます。範囲の境は `lower_bound` で順位に直します。1 点の更新と長方形の積は $O(\log^2 N)$ に座標の二分探索 $O(\log N)$ を足したもの、構築は $O(N \log N)$ です。点ごとに 12 byte (x と y の順位、並べ替えた番号) と、座標の一覧を持ちます。`SegTree2D` の側は `int` の座標と点の番号を受ける口のままで、そこを使う提出の機械語は変わりません。

## 中身

merge sort 木です。x を座標圧縮してセグメント木の葉に載せ、各節はその x の範囲に入る点を y の順に持ちます。節ごとに、その並びの上にモノイドのセグメント木を置きます。問いを降りるときは、親の並びの位置を子の位置へ写す表 (先頭から何個が左の子由来か) を使うので、節ごとの二分探索が要らず、二分探索は根の 2 回だけです。

節の並びは、全点を y の順に並べた 1 本の列を節ごとに切り出したものです。点の番号から各節の並びの位置へは、構築のときに作る表で直接引きます。根の y の並びは検索用に `int` で別に持ち、点ごとの (y, 番号) を全段に写した列は持ちません。

procon-judge の aoj 2842 (長方形の和) と joisc 2019 examination (右上の数え上げ) の大きいケースで、今の Library の SegmentTree_2D と並ぶか少し速いです。手元 (Apple M2 Max) で今の Library と交互に 3 回ずつ測った最小では、aoj の大きい 8 ケースの合計が 858.7 対 900.7 ms、joisc の大きい 11 ケースが 2124.9 対 2119.6 ms です。yuki 1625 (点の最大更新と長方形の最大) の 20 ケースは 3219.8 対 3368.6 ms です。KD 木より 2〜4 倍速いです。
