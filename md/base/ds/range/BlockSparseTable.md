---
title: 区間の積 (冪等な演算、16 個ずつの塊)
documentation_of: ../../neo/base/ds/range/BlockSparseTable.hpp
---

静的な列について、区間の積を答えます。演算が冪等なときだけ使えます。列は作ったあと変えられません。

```cpp
template <class M> class BlockSparseTable;
explicit BlockSparseTable(const std::vector<T>& a);
int size() const;
T prod(int l, int r) const;  // op(a[l], ..., a[r - 1])
```

`M` は `using T` と `static T op(T, T)` を持つ struct で渡します。`op` は冪等 ($\mathrm{op}(a, a) = a$) であることが要ります。単位元は要りません (空の区間は問わない)。`prod(l, r)` は $0 \le l < r \le N$ で使います。

```cpp
struct Max {
 using T= long long;
 static T op(T a, T b) { return a < b ? b : a; }
};
std::vector<long long> a= {3, 1, 4, 1, 5};
BlockSparseTable<Max> st(a);
long long m= st.prod(1, 4);  // max(1, 4, 1) = 4
```

列を 16 個ずつの塊に分け、塊の中の左からの累積 `pre` と右からの累積 `suf` と、塊ごとの積の表を持ちます。塊の表には [SparseTable](SparseTable.md) を使います。

- 区間 `[l, r)` の両端が別の塊なら、`suf[l]`、間の塊の表、`pre[r - 1]` の 3 つの積で $O(1)$ です。
- 同じ塊の中なら、その塊の 16 個以下を左から走査します。この走査も 3 つの積も結合法則だけで並ぶので、非可換でも順序は元の列のままです。
- 構築は $O(N \log (N / 16))$、1 回の `prod` は $O(1)$ です (同じ塊の中は 16 回以下の `op`)。

表は値と `pre` と `suf` が $N$ 個ずつと、塊の表が $(N / 16) \log (N / 16)$ 個です。$N = 5 \times 10^5$、4 byte の値で 7.5 MB ほどで、SparseTable の $N \log N$ (36 MB) より小さくなります。値と `pre` と `suf` は 1 本の配列に詰め、1 MB 以上は 2 MB 境界に置いて huge page を頼みます (Linux のみ)。

同じ束 (EPYC 7763、x64-gcc) の yosupo-staticrmq ($N = Q = 5 \times 10^5$) では、SparseTable の 2.1〜2.2 倍速く、RangeMin に 1.5 倍ほど負けました。RangeMin に負ける主な所は、同じ塊の中の問いです。走査の長さが問いごとに変わって分岐が当たらず、RangeMin の AVX2 の走査の約 5 倍かかります。$N$ が数十の列では、塊の表と確保の分で SparseTable より 3 倍ほど遅くなります。

- 最小だけなら [RangeMin](RangeMin.md) のほうが速くて小さいです。
- 冪等でない演算には [BlockDisjointSparseTable](BlockDisjointSparseTable.md) を使います。
- `op` が `gcd` のような重い演算なら、1 回の問いの `op` が 1 回で済む [SparseTable](SparseTable.md) のほうが速いことがあります。
