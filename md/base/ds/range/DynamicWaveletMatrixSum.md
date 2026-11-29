---
title: 動的 wavelet matrix (区間の重みの和)
documentation_of: ../../neo/base/ds/range/DynamicWaveletMatrixSum.hpp
---

列に位置を指定して挿入・削除・値の変更ができ、重みの和を返せる wavelet matrix です。重みは値そのもの (`T`) です。

```cpp
template <class T = int, int L = std::numeric_limits<T>::digits + (std::is_signed_v<T> ? 1 : 0)> class DynamicWaveletMatrixSum;
explicit DynamicWaveletMatrixSum(std::vector<T> a);
int size() const;
void insert(int k, T x);
T erase(int k);
void set(int k, T x);
T access(int k) const;
T kth_smallest(int l, int r, int k) const;
T kth_largest(int l, int r, int k) const;
int count_lt(int l, int r, T x) const;
int count_le(int l, int r, T x) const;
int count(int l, int r, T lo, T hi) const;
int freq(int l, int r, T x) const;
std::pair<int, T> count_sum_lt(int l, int r, T x) const;   // x 未満の個数と重みの和
std::pair<int, T> count_sum_le(int l, int r, T x) const;
std::pair<int, T> count_sum(int l, int r, T lo, T hi) const;  // [lo, hi) の個数と重みの和
T sum(int l, int r) const;                // 区間の重みの和
T sum_smallest(int l, int r, int k) const;  // 小さい方から k 個の和
T sum_largest(int l, int r, int k) const;
int min_count_ge(int l, int r, T k) const;
```

`T` は整数の型で、`L` の意味と値の範囲は [DynamicWaveletMatrix](DynamicWaveletMatrix.md) と同じです。

値は正で、和が `T` に収まる範囲で使います。`min_count_ge(l, r, k)` は、大きい方から選んで和が $k$ 以上になる最小の個数です。総和が $k$ 未満なら $-1$ を返します。この口は値が正であることを前提にします。途中の和が負になる形では使えません。

計算量は、挿入・削除・変更と問いのどれも $O(L \log N)$ です。`sum` は最後の段の Fenwick を引いて求めるので、k 番目より軽いです。

```cpp
DynamicWaveletMatrixSum<unsigned long long, 40> wm(a);  // yuki 925
DynamicWaveletMatrixSum<long long, 31> wm2(b);          // ABC 467 G
long long s= wm2.sum(l, r);
long long t= wm2.sum_largest(l, r, k);
int c= wm2.min_count_ge(l, r, k);
```

各段の 0/1 の列は [DynamicBitVectorSum](DynamicBitVectorSum.md) (256 bit の塊と Fenwick) で持ちます。構築では、値も bit と同じ順に並べ直して重みにします。encoded key を重みにすると、符号付きの和がずれます。

yuki 925 (`T` が `unsigned long long` で $L = 40$) の CI (run 46161021757、EPYC 9V74) では、pbds とバケットの提出が 2499 ms (x64-gcc) と 2790〜3595 ms (x64-clang) のとき、同じ作りの提出が 2520 ms と 1330 ms でした。gcc は同等で、clang は 2.1〜2.7 倍速い値です。ABC 467 G 相当 (self-dwm-min-count-sum) では、計測区間の最大が 844 / 458 ms (x64-gcc / x64-clang) で、平方分割の参照の 869 / 873 ms に対してです (run 46161021757、Xeon 6975P-C)。
