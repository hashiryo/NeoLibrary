---
title: 動的 wavelet matrix (挿入・削除・変更)
documentation_of: ../../neo/base/ds/range/DynamicWaveletMatrix.hpp
---

列に位置を指定して挿入・削除・値の変更ができる wavelet matrix です。区間の $k$ 番目、値の範囲に入る個数、前後の値を答えます。

```cpp
template <class T = int, int L = std::numeric_limits<T>::digits + (std::is_signed_v<T> ? 1 : 0)> class DynamicWaveletMatrix;
DynamicWaveletMatrix();
explicit DynamicWaveletMatrix(std::vector<T> a);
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
```

`T` は整数の型で、既定の `L` は符号を含めた bit の数です (`int` なら 32)。値は `T` の順序を保つように $L$ bit の符号なしの順位に写します。`T` が符号付きなら値は $-2^{L-1}$ 以上 $2^{L-1}$ 未満、符号なしなら 0 以上 $2^L$ 未満でなければなりません。$L$ を小さくすると段が減って速くなるので、値の幅が分かっているときは指定します。

計算量は、挿入・削除・変更と問いのどれも $O(L \log N)$ です。`set` は `erase` と `insert` を続けて行います。`kth_smallest` と `kth_largest` は $0 \le k < r - l$ で使います。

```cpp
DynamicWaveletMatrix<int, 17> wm(a);  // 値は 0 以上 2^17 未満
wm.set(k, x);
int v= wm.kth_smallest(l, r, i);
int c= wm.count(l, r, lo, hi);
wm.insert(k, x);
```

各段の 0/1 の列は [DynamicBitVector](DynamicBitVector.md) (256 bit の塊と Fenwick) で持ちます。値の幅が 17 bit の問題 (Luogu P4278、CF 455D) では平方分割の参照と勝つか並びます。30 bit の問題 (CodeChef ARRQRS) では段が増えて負けます。procon-judge の self-dwm-insert-kth ($L = 17$) では、同じ形の提出が平方分割の参照 1176 ms に対して 413 ms でした (Xeon 6975P-C の x64-gcc、run 46155054564)。self-dwm-delete-kth ($L = 30$) では参照 144 ms に対して 228 ms です。
