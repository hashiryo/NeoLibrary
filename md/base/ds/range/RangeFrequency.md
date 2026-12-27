---
title: 区間に値 x が出てくる回数 (静的な列)
documentation_of: ../../neo/base/ds/range/RangeFrequency.hpp
---

整数の列 $a$ について、$a_l, \ldots, a_{r-1}$ の中に値 $x$ が何回出てくるかを答えます。$x$ が出てくる位置の一覧も引けます。列は作ったあと変えられません。

```cpp
template <class T = int> class RangeFrequency;
explicit RangeFrequency(std::vector<T> a);
int freq(int l, int r, T x) const;            // a[l], ..., a[r - 1] のうち x に等しいものの数
std::span<const int> positions(T x) const;    // x が出てくる位置 (昇順)。無ければ空
int size() const;
```

`freq(l, r, x)` は $0 \le l \le r \le N$ で使います。`T` は整数の型です。$x$ は列に出てこない値でもよく、そのときは 0 を返します。構築は $O(N \log N)$、1 回の `freq` は $O(\log N)$ です。

```cpp
RangeFrequency<int> rf({3, 1, 4, 1, 5, 1});
rf.freq(0, 6, 1);   // 3
rf.freq(2, 5, 1);   // 1
rf.freq(0, 6, 2);   // 0
rf.positions(1);    // {1, 3, 5}
```

`x` 以下の個数や $k$ 番目の値も引きたいときは [WaveletMatrix](WaveletMatrix.md) を使います。`freq` は WaveletMatrix にもありますが、ちょうど $x$ の個数だけを引くなら、こちらのほうが速くなります。

## 中身

値ごとに出てくる位置を昇順に並べ、1 本の配列につなぎます。答えは、$x$ の位置の列で $r$ 未満のものの数から、$l$ 未満のものの数を引いたものです。

- 値の番号は、値の範囲を最大 65536 個の区間に分けた表で狭めてから、二分探索で引きます。値と、その位置の列の始まりは、同じ配列に並べて置きます。
- 32 回以上出てくる値は、位置の範囲も出てくる回数の 8 分の 1 ほどの区間に分け、区間ごとの始まりを表に持ちます。一様に散らばる値なら、探す範囲が 16 個ほどになります。
- 残りが 16 個以下になったら、AVX2 の比較でまとめて数えます。偏った列でも、それまでは二分探索で狭めるので $O(\log N)$ です。

procon-judge の yosupo-static-range-frequency ($N, Q \le 5 \times 10^5$) で、構築とクエリを合わせた時間の最大は、EPYC 9V74 の x64-gcc で 17.7 ms でした。同じ回に、WaveletMatrix の `freq` は 64.5 ms、値の番号の引き方は同じで、位置の列を表と AVX2 なしで二分探索する形は 30.4 ms でした。

位置の列は、4 byte の整数なら [argsort](../../core/util/argsort.md) で値の順に並べた添字をそのまま使います。ほかの型は [compress](../../core/util/compress.md) で番号に直してから、番号ごとに置きます。
