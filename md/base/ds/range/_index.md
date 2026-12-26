---
title: 区間・配列
order: 10
---

`neo/base/ds/range/` の型を、答える問いの種類ごとに並べます。決まりと使い方は、型の名前のリンク先のページにあります。

## 区間の積（演算を渡す）

| 型 | 答える問い | 静的 / 更新あり | 1 回の計算量 |
| --- | --- | --- | --- |
| [SegmentTree](SegmentTree.md) | モノイドを渡して、区間の積。作用も渡せば区間への作用 | 更新あり | $O(\log N)$ |
| [segtree/ の速い木](SegmentTree.md) | `monoid::Min`、`monoid::Sum` などの標準の構造体を渡したときの中身 | 更新あり | 同上 |
| [StaticRangeProduct](StaticRangeProduct.md) | 静的な列の区間の積。`M` の法則で中の構造を選ぶ | 静的 | 選ばれる構造による (`prod` はどれも $O(1)$) |
| [SparseTable](SparseTable.md) | 冪等な演算の区間の積 | 静的 | 構築 $O(N \log N)$、`prod` $O(1)$ |
| [BlockSparseTable](BlockSparseTable.md) | 冪等な演算の区間の積 (16 個ずつの塊) | 静的 | 構築 $O(N \log (N / 16))$、`prod` $O(1)$ |
| [DisjointSparseTable](DisjointSparseTable.md) | 結合的な演算の区間の積 | 静的 | 構築 $O(N \log N)$、`prod` $O(1)$ |
| [BlockDisjointSparseTable](BlockDisjointSparseTable.md) | 結合的な演算の区間の積 (16 個ずつの塊) | 静的 | 構築 $O(N \log (N / 16))$、`prod` $O(1)$ |
| [Fenwick](Fenwick.md) | 1 点の更新と接頭辞の積 | 更新あり | `add` と `prod` が $O(\log n)$ |
| [DynamicSegmentTree](DynamicSegmentTree.md) | 添字の大きいセグメント木 (触った所だけ節を作る) | 更新あり | $O(\log n)$ |
| [MergeableSegmentTree](MergeableSegmentTree.md) | 触った所だけ節を作り、2 本の木の併合と 1 本の木の分裂ができるセグメント木 | 更新あり | 点の更新と分裂が $O(\log n)$、併合は 2 本の節の数に比例 |
| [PersistentSegmentTree](PersistentSegmentTree.md) | 永続のセグメント木。`set` と `mul` が新しい版を返す | 更新あり (永続) | 版を写すのが $O(1)$、更新で $O(\log n)$ 個の節が増える |
| [PersistentLazySegmentTree](PersistentLazySegmentTree.md) | 永続の遅延セグメント木。`apply` と `copy_range` が新しい版を返す | 更新あり (永続) | 版を写すのが $O(1)$、更新で $O(\log n)$ 個の節が増える |

## 区間の値の多重集合で決まるもの

| 型 | 答える問い | 静的 / 更新あり | 1 回の計算量 |
| --- | --- | --- | --- |
| [WaveletMatrix](WaveletMatrix.md) | 区間の $k$ 番目、値の範囲に入る個数、前後の値 | 静的 | 構築 $O(N \log \sigma)$、1 回 $O(\log \sigma)$ |
| [WaveletMatrixSum](WaveletMatrixSum.md) | 上の問いに加えて、値の範囲に入る重みの和 | 静的 | 構築 $O(N \log \sigma)$、1 回 $O(\log \sigma)$ |
| [DynamicWaveletMatrix](DynamicWaveletMatrix.md) | 挿入・削除・変更と、区間の $k$ 番目、個数、前後の値 | 更新あり | $O(L \log N)$ |
| [DynamicWaveletMatrixSum](DynamicWaveletMatrixSum.md) | 挿入・削除・変更と、区間の重みの和 | 更新あり | $O(L \log N)$ |
| [RangeFrequency](RangeFrequency.md) | 区間に値 $x$ が出てくる回数。$x$ が出てくる位置の一覧 | 静的 | 構築 $O(N \log N)$、`freq` $O(\log N)$ |
| [RangeCountDistinct](RangeCountDistinct.md) | 区間の相異なる値の数 | 静的 | 構築 $O(N \log N)$、`query` $O(\log N)$ |
| [RangeMode](RangeMode.md) | 区間の最頻値とその回数 | 静的 | $O(1)$ から $O(\sqrt{N})$ |
| [range_mex](range_mex.md) | 区間の mex (含まれない最小の非負整数)。区間はまとめて渡す | 静的 (オフライン) | 全部で $O((N + Q) \log K)$ ($K$ は区間の長さの最大) |

## 区間の並びで決まるもの

| 型 | 答える問い | 静的 / 更新あり | 1 回の計算量 |
| --- | --- | --- | --- |
| [RangeLIS](RangeLIS.md) | 区間の最長増加部分列の長さ | 静的 | 構築 $O(N \log N)$、`query` $O(\log N)$ |
| [RangeInversions](RangeInversions.md) | 区間の転倒数 | 静的 | 構築 $O(m(V + N) + NB)$、`query` $O(B)$ ($B$ は $\sqrt{N}$ の前後) |

## そのほか

| 型 | 答える問い | 静的 / 更新あり | 1 回の計算量 |
| --- | --- | --- | --- |
| [RangeMin](RangeMin.md) | 32 bit の符号なし整数の列の区間最小 | 静的 | 構築 $O(N)$、`min` $O(1)$ |
| [sliding_window_extrema](sliding_window_extrema.md) | 幅 $k$ の窓を 1 つずつずらしたときの最小と最大。2 次元の窓の版もある | 静的 | 全部で $O(N)$ |
| [RangeLinearAddRangeMin](RangeLinearAddRangeMin.md) | 区間に 1 次関数を足すことと、区間最小 | 更新あり | `add` と `min` が償却 $O(\log^2 N)$、`get` が $O(\log N)$ |
| [RangeAddRangeGcd](RangeAddRangeGcd.md) | 区間への加算と、区間の最大公約数 | 更新あり | $O(\log N \log M)$ ($M$ は値の絶対値の上限) |
| [KineticSegmentTree](KineticSegmentTree.md) | 区間に 1 次関数を足すことと、区間最大 (最小) | 更新あり | `add` と `prod` が償却 |
| [SortedPerBucket](SortedPerBucket.md) | 区間の `chmin`、`chmax`、加算、和、個数 | 更新あり | $O(B + n / B)$ |
| [IntervalMap](IntervalMap.md) | 区間への値の代入と 1 点の取得。同じ値が続く区間の並びとして持つ | 更新あり | 取得が $O(\log r)$、代入が $O(\log r)$ と消える境界の数 ($r$ は区間の数) |
| [SubsetSum](SubsetSum.md) | 1 点への加算と、部分集合の和 | 更新あり | 償却 $O(\sqrt{n 2^n})$ |
| [SubsetIntervalSum](SubsetSum.md) | 区間 ($a \subseteq c \subseteq b$) への加算と、その和 | 更新あり | 償却 $O(\sqrt{n 2^n})$ |
| [PersistentArray](PersistentArray.md) | 永続配列。`set` が新しい版を返す | 更新あり (永続) | 1 回 $O(\log_M N)$ 個の節を写す |
| [DynamicBitset](DynamicBitset.md) | 長さを実行時に決めるビット列。論理演算、シフト、1 の個数と位置 | 更新あり | 1 bit の操作が $O(1)$、全体の操作が $O(N / 64)$ |
| [DynamicBitVector](DynamicBitVector.md) | ビット列への挿入・削除と、先頭から $k$ 個の 1 の数 | 更新あり | 償却 $O(\log m)$ (塊の割れと外れで $O(m)$) |
| [DynamicBitVectorSum](DynamicBitVectorSum.md) | 重みつきのビット列への挿入・削除と、先頭から $k$ 個の 1 の数、区間の 0 と 1 の重みの和 | 更新あり | 償却 $O(\log m)$ (塊の割れと外れで $O(m)$) |
