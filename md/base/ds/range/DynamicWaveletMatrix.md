---
title: 動的 wavelet matrix (挿入・削除・変更)
documentation_of: ../../neo/base/ds/range/DynamicWaveletMatrix.hpp
---

列に位置を指定して挿入・削除・値の変更ができる wavelet matrix です。区間の $k$ 番目、値の範囲に入る個数、前後の値を答えます。`DynamicWaveletMatrixSum` は、値の和も答えます。

```cpp
template <class T = int, int L = std::numeric_limits<T>::digits + (std::is_signed_v<T> ? 1 : 0), bool SUM = false> class DynamicWaveletMatrix;
template <class T, int L> using DynamicWaveletMatrixSum = DynamicWaveletMatrix<T, L, true>;

DynamicWaveletMatrix();
explicit DynamicWaveletMatrix(const std::vector<T>& a);
int size() const;
void insert(int k, T x);   // 位置 k (0 <= k <= n) の前に挿む
T erase(int k);            // 位置 k (0 <= k < n) を消し、消した値を返す
void set(int k, T x);      // 位置 k の値を x にする
T access(int k) const;     // operator[] も同じ
T kth_smallest(int l, int r, int k) const;
T kth_largest(int l, int r, int k) const;
int count_lt(int l, int r, T x) const;            // x 未満の個数
int count_le(int l, int r, T x) const;            // x 以下の個数
int count(int l, int r, T lo, T hi) const;        // [lo, hi) に入る個数。lo >= hi なら 0
int freq(int l, int r, T x) const;                // ちょうど x の個数
std::optional<T> max_lt(int l, int r, T x) const;  // 無ければ nullopt
std::optional<T> max_le(int l, int r, T x) const;
std::optional<T> min_ge(int l, int r, T x) const;
std::optional<T> min_gt(int l, int r, T x) const;

// ここから下は DynamicWaveletMatrixSum だけ
T sum(int l, int r) const;                                    // 区間の和
std::pair<int, T> count_sum_lt(int l, int r, T x) const;      // x 未満の個数と和
std::pair<int, T> count_sum_le(int l, int r, T x) const;
std::pair<int, T> count_sum(int l, int r, T lo, T hi) const;  // [lo, hi) の個数と和
T sum_smallest(int l, int r, int k) const;                    // 小さい方から k 個の和
T sum_largest(int l, int r, int k) const;
int min_count_ge(int l, int r, T k) const;                    // 大きい方から選んで和が k 以上になる最小の個数。無ければ -1
```

`T` は整数の型で、既定の `L` は符号を含めた bit の数です (`int` なら 32)。値は `T` の順序を保つように $L$ bit の符号なしの順位に写します。`T` が符号付きなら値は $-2^{L-1}$ 以上 $2^{L-1}$ 未満、符号なしなら 0 以上 $2^L$ 未満でなければなりません。$L$ を小さくすると段が減って速くなるので、値の幅が分かっているときは指定します。

`kth_smallest` と `kth_largest` は $0 \le k < r - l$ で使います。和は `T` に収まる範囲で使います。`min_count_ge` は、値が正であることが前提です。

```cpp
DynamicWaveletMatrix<int, 17> wm(a);  // 値は -2^16 以上 2^16 未満
wm.set(k, x);
int v = wm.kth_smallest(l, r, i);
int c = wm.count(l, r, lo, hi);
wm.insert(k, x);

DynamicWaveletMatrixSum<long long, 31> ws(b);
long long s = ws.sum_largest(l, r, k);
int m = ws.min_count_ge(l, r, s);
```

組み立ては $O(NL)$、挿入・削除・変更と問い合わせは、どれも各段で塊を 1〜2 個見て、$L$ 段ぶんかかります ([DynamicBitVector](DynamicBitVector.md) の計算量を参照)。

## 中身

各段の 0/1 の列を [DynamicBitVector](DynamicBitVector.md) で持ちます。挿入と削除は、上の段から順に、その段での位置に bit を挿し (消し)、前にある 1 の数から次の段の位置を決めます。

`set` は、新しい値と前の値の上の bit が同じ段では、位置が変わらないのでその場で書き換えます。初めて違った段から下だけ、消す・挿すを行います。

`DynamicWaveletMatrixSum` は、各段に値そのものを重みとして持たせます。ある段の区間のうち 0 の側の和は、その段の区間の和から、次の段の 1 の側の区間の和を引いて求めます。段ごとに要る和は区間 1 つ分なので、1 の数と同じ手間で求まります。

procon-judge の yuki-925 ($N, Q \le 65535$、値は 40 bit)、self-dwm-insert-kth、self-dwm-delete-kth、self-dwm-shift-count、self-dwm-min-count-sum で、平方分割の実装と比べています。
