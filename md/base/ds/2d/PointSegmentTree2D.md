---
title: 2 次元のセグメント木 (長方形の積)
documentation_of: ../../neo/base/ds/2d/PointSegmentTree2D.hpp
---

2 次元の点の集合について、長方形 `[l, r) × [d, u)` に入る点の値の積を答えます。点は初めに全部渡し、値はあとから 1 点ずつ書き換えられます。座標は大きくても負でもかまいません。

```cpp
template <class M, class X = int, bool LIGHT = /* T が 8 byte 以下の軽い型か */> class PointSegmentTree2D;
PointSegmentTree2D(const std::vector<X>& x, const std::vector<X>& y, const std::vector<T>& v);  // 点 (x[i], y[i]) に値 v[i]
int size() const;
T prod(X l, X d, X r, X u) const;  // [l, r) × [d, u) に入る点の値の積。空なら ti()

// 点の番号 (渡した順) で指す
T get(int i) const;
void set(int i, T v);              // 点 i の値を v にする
void mul(int i, T v);              // op(今の値, v) にする

// 座標で指す
int find(X x, X y) const;          // (x, y) にある点の番号。無ければ -1
T get(X x, X y) const;             // 無ければ ti()
void set(X x, X y, T v);           // 無ければ何もしない
void mul(X x, X y, T v);
```

モノイドは構造体 `M` で渡します (`using T`、`static T ti()`、`static T op(T, T)`)。`op` は可換とします。座標の型 `X` は、大小を比べられる型なら何でもよく、`int` に収まらないときは `PointSegmentTree2D<M, long long>` のように渡します。

`LIGHT` は、演算が軽いとみなすかどうかです。既定では値の型の大きさで決めます。値が整数でも演算が重いとき (最大公約数など) は、`PointSegmentTree2D<M, int, false>` のように `false` を渡すと、演算の回数が少ない形になります。手元で、`long long` の最大公約数の `prod` と `set` が 1.5〜1.8 倍速くなりました。

値のモノイドが `monoid::Sum<W>` で、`W` が `+`、`-`、`+=`、`-=` を持つ型 (整数や `ZMod` など) で浮動小数でなく、座標の型 `X` が整数 (`bool` を除く) なら、和に特化した速い形に切り替わります。[PointAddRectangleSum](PointAddRectangleSum.md) と同じ wavelet matrix と段ごとの BIT で持ち、点の今の値と `(x, y, 番号)` の並びを別に持って `get`、`set`、`find` をそのまま使えるようにしています。この形では `LIGHT` は使いません。`std::pair` のように `+=` と `-=` を持たない型、浮動小数の重み、整数でない座標では、下の汎用の形のままです。

```cpp
struct Sum {
 using T = long long;
 static T ti() { return 0; }
 static T op(T a, T b) { return a + b; }
};
std::vector<long long> x = {-3, 5, -3}, y = {1, 2, 1}, v = {10, 20, 30};
PointSegmentTree2D<Sum, long long> t(x, y, v);
t.prod(-4, 0, 4, 3);  // 40。点 0 と点 2
t.set(1, 7);          // 点 1、つまり (5, 2) の値を 7 にする
t.mul(-3, 1, 5);      // (-3, 1) の点のうち、番号の小さい点 0 の値が 15 になる
t.prod(-4, 0, 6, 3);  // 52
```

例の `Sum` は利用者が定義した型なので汎用の形で動きます。`PointSegmentTree2D<monoid::Sum<long long>, long long>` のようにライブラリの `monoid::Sum` を渡すと、上の速い形に切り替わります。

同じ座標の点が複数あっても、値はまとめず、別々の点として数えます。座標で指したときに触るのは、番号が最小の 1 点です。

**引数の順に注意してください。** 今の Library の `SegmentTree_2D` は `prod(l, r, d, u)` ($x$ の範囲、$y$ の範囲の順) ですが、この型は `prod(l, d, r, u)` (左下の隅、右上の隅の順) です。

計算量は、構築が $O(N \log N)$、`prod`、`set`、`mul` が $O(\log^2 N)$ です。

## 使い分け

- 和のモノイドを使うなら、`monoid::Sum<W>` を渡すと和に特化した速い形に切り替わります (条件は上に書いたとおりです)。和だけを扱うなら [PointAddRectangleSum](PointAddRectangleSum.md) と [Fenwick2D](Fenwick2D.md) も使えます。
- 値を変えないなら、[RectangleSum](RectangleSum.md) と [RectangleCount](RectangleCount.md) を使います。
- 格子の全部のマスに値があるなら、[GridSegmentTree2D](GridSegmentTree2D.md) を使います。

## 中身

$x$ の座標を、値の種類の中での順位に直し、その bit を上から見て点を振り分けます。[WaveletMatrix](../range/WaveletMatrix.md) と同じ並べ方です。

- 段 $s$ の節は、順位の $2^s$ 個ずつの区間です。節の点は、段の配列の中で連続し、その中は $y$ の順に並びます。
- 左右への振り分けは、段ごとの bit の列と popcount で数えます。
- 段の配列 1 本の上に、区間の積を引く木を 1 つ置きます。どの節の中の範囲も、その木で引けます。
- 節の点が 16 個以下になる段で止め、そこから下は点を直接見ます。点が散らばっていれば、下の 4 段が要らなくなります。
- $x$ と $y$ のうち、値の種類が少ないほうを振り分けに使います。段の数は、少ないほうの種類の数の $\log_2$ です。

段の木は、8 byte 以下の軽い型では、64 byte に収まる数ずつまとめて持ちます。2 個ずつの木より、読む行の数とメモリが減ります。行列のように重い型では、演算の回数が少ない 2 個ずつの木にします。値が整数か浮動小数なら、端の半端な組は、範囲の外を単位元に替えて決まった回数で回します。回数が決まるので SIMD になり、分岐の予測も外れません。

まとめる数と、端の組の回し方は、procon-judge で書き比べて選びました。EPYC 9V74 の x64-gcc で、一番重いケースの計算の時間です。3 つの形は、提出の `seg2d_g1`、`seg2d_g3`、`seg2d_g3fix` です。

| 問題 | 2 個ずつ | 8 個ずつ | 8 個ずつ、決まった回数 | 今の Library |
| --- | --- | --- | --- | --- |
| yosupo-point-add-rectangle-sum (和) | 212 ms | 190 ms | 184 ms | 500 ms |
| yuki-1625 (最大) | 249 ms | 206 ms | 197 ms | 347 ms |

和だけの point-add-rectangle-sum は、[PointAddRectangleSum](PointAddRectangleSum.md) なら 130 ms です。

節ごとに木を持っていた前の版と、同じ型の CPU で比べた、一番重いケースの時間です。

| 問題 | この版 | 前の版 | 今の Library |
| --- | --- | --- | --- |
| joisc-2019-examination | 156 ms | 354 ms | 201 ms |
| hackerrank-grid-xor-query | 131 ms | 266 ms | 214 ms |
| yuki-924 (実行) | 358 ms | 792 ms | 811 ms |
| yuki-1649 (実行) | 838 ms | 1384 ms | 1333 ms |
| atcoder-s8pc-1-h (実行) | 750 ms | 2110 ms | 1740 ms |

上の 2 つの表の「今の Library」は、`monoid::Sum` の速い形を入れる前の汎用の形の値です。

`monoid::Sum` を渡したときの速さを、procon-judge の CI (run 53307216041、x64-gcc、AMD EPYC 9V45) で、切り替える前の写し (`old-neo-seg2d.hpp`) と同じ提出どうしで比べました。数は algo 時間の最大 / 合計 (ms) です。

| 問題 | 和の型 | 新しい形 (`monoid::Sum`) | 前の写し | 比 (最大 / 合計) |
| --- | --- | --- | --- | --- |
| yosupo-point-add-rectangle-sum | `monoid::Sum<long long>` | 116.8 / 691.2 | 139.2 / 917.0 | 0.84 / 0.75 |
| aoj-2842 | `monoid::Sum<Counts>` (int 2 つの組) | 176.9 / 1295.1 | 223.6 / 1570.3 | 0.79 / 0.82 |
| joisc-2019-examination | `monoid::Sum<int>` | 133.5 / 3137.5 | 167.6 / 3566.2 | 0.80 / 0.88 |

x64-clang でも新の方が速く (比は最大 0.64〜0.76、合計 0.72〜0.89)、arm の 2 環境でも最大は速くなりました (arm-gcc の比は 0.68〜0.78、arm-clang は 0.80〜0.91)。合計も arm-gcc は 0.70〜0.87 でしたが、arm-clang の joisc-2019-examination だけは 1.03 倍でした。
