---
title: 区間の積 (結合法則だけ、16 個ずつの塊)
documentation_of: ../../neo/base/ds/range/BlockDisjointSparseTable.hpp
---

静的な列について、区間の積を答えます。演算が結合的なら何でも使えます。非可換でもかまいません。列は作ったあと変えられません。

```cpp
template <class M> class BlockDisjointSparseTable;
explicit BlockDisjointSparseTable(const std::vector<T>& a);
int size() const;
T prod(int l, int r) const;  // op(a[l], ..., a[r - 1])
```

`M` は `using T` と `static T op(T, T)` を持つ struct で渡します。`op` は結合的であることが要ります (冪等でなくてよい)。単位元は要りません (空の区間は問わない)。`prod(l, r)` は $0 \le l < r \le N$ で使います。

```cpp
struct MatMul {
 using T= std::array<long long, 4>;  // 行優先の 2 x 2
 static T op(const T& x, const T& y) {
  return {x[0] * y[0] + x[1] * y[2], x[0] * y[1] + x[1] * y[3],
          x[2] * y[0] + x[3] * y[2], x[2] * y[1] + x[3] * y[3]};
 }
};
BlockDisjointSparseTable<MatMul> st(mats);
auto p= st.prod(l, r);  // A[l] * A[l + 1] * ... * A[r - 1]
```

列を 16 個ずつの塊に分け、塊の中の左からの累積 `pre` と右からの累積 `suf` と、塊ごとの積の表を持ちます。塊の表には [DisjointSparseTable](DisjointSparseTable.md) を使います。表を作る所は [BlockSparseTable](BlockSparseTable.md) と同じで、塊の表だけが違います。

- 区間 `[l, r)` の両端が別の塊なら、`suf[l]`、間の塊の表、`pre[r - 1]` の 3 つの積で $O(1)$ です。順序は元の列のままなので、非可換でもかまいません。
- 同じ塊の中なら、その塊の 16 個以下を左から走査します。
- 構築は $O(N \log (N / 16))$、1 回の `prod` は $O(1)$ です (同じ塊の中は 16 回以下の `op`)。

表は値と `pre` と `suf` が $N$ 個ずつと、塊の表が $(N / 16) \log (N / 16)$ 個です。$N = 5 \times 10^5$、4 byte の値で 7.6 MB ほどで、DisjointSparseTable の $N \log N$ (40 MB) より小さくなります。値と `pre` と `suf` は 1 本の配列に詰め、1 MB 以上は 2 MB 境界に置いて huge page を頼みます (Linux のみ)。

同じ束 (EPYC 7763、x64-gcc) の yosupo-staticrmq ($N = Q = 5 \times 10^5$、最小) では、DisjointSparseTable の約 3.2 倍速く、RangeMin に 1.5 倍ほど負けました。$N$ が数十の列では、塊の表と確保の分で DisjointSparseTable より遅くなります。

- 冪等な演算なら、塊の表が軽い [BlockSparseTable](BlockSparseTable.md) のほうが速いです。
- 最小だけなら [RangeMin](RangeMin.md) のほうが速くて小さいです。
- `op` が重い演算なら、1 回の問いの `op` が 1 回で済む [DisjointSparseTable](DisjointSparseTable.md) のほうが速いことがあります。
- 前計算と記憶を軽くする形 (Sqrt Tree と、前計算 $O(N)$・問い $O(\alpha(N))$ の形) は、1 次関数の合成の self-range-product-affine ($N = Q = 5 \times 10^5$) で、前計算・記憶・問いのどれも BlockDisjointSparseTable に負けたので、置いていません。
