---
title: 区間の積 (冪等な演算、静的な列)
documentation_of: ../../neo/base/ds/range/SparseTable.hpp
---

静的な列について、区間の積を答えます。演算が冪等なときだけ使えます。列は作ったあと変えられません。

```cpp
template <class M> class SparseTable;
explicit SparseTable(const std::vector<T>& a);
int size() const;
T prod(int l, int r) const;  // op(a[l], ..., a[r - 1])
```

`M` は `using T` と `static T op(T, T)` を持つ struct で渡します。`op` は冪等 ($\mathrm{op}(a, a) = a$) であることが要ります。単位元は要りません (空の区間は問わない)。`prod(l, r)` は $0 \le l < r \le N$ で使います。構築は $O(N \log N)$、1 回の `prod` は $O(1)$ です。

```cpp
struct Max {
 using T= long long;
 static T op(T a, T b) { return a < b ? b : a; }
};
std::vector<long long> a= {3, 1, 4, 1, 5};
SparseTable<Max> st(a);
long long m= st.prod(1, 4);  // max(1, 4, 1) = 4
```

段 $k$ には幅 $2^k$ の区間の積を並べます。区間 `[l, r)` は $k = \lfloor \log_2 (r - l - 1) \rfloor$ の段から `[l, l + 2^k)` と `[r - 2^k, r)` の 2 つを引いて重ねます。冪等なら、重なった 2 区間の積がそのまま `[l, r)` の積になります。段は 1 本の配列に詰めます。段ごとに `std::vector` を持つ形より、クエリで段をたどる読み込みが 1 回少なくて済みます。1 MB 以上は 2 MB 境界に置いて huge page を頼みます (Linux のみ)。

表は $N \log N$ 個で、$N = 5 \times 10^5$、4 byte の値で 36 MB です。最小を引くだけなら [RangeMin](RangeMin.md) のほうが速くて小さいです。RangeMin は最小専用ですが、表が $O(N)$ で、クエリも速いです。この構造は最小以外の冪等な演算のためのものです。たとえば最大、gcd、and、or です。

`op` が冪等でないときは、[DisjointSparseTable](DisjointSparseTable.md) を使います。こちらは結合的なら何でも受けます。表の作りは同じくらいで、クエリで畳む回数が 1 回増えます。

冪等な演算でも、`op` が軽いなら [BlockSparseTable](BlockSparseTable.md) のほうが速くて表も小さいです。列を 16 個ずつの塊に分けるので、表が $N \log N$ から $3N + (N / 16) \log (N / 16)$ に減り、同じ束の yosupo-staticrmq で 2.1〜2.2 倍速いです。この構造が勝つのは `gcd` のような重い `op` のときです。塊の構造は 1 回の問いに `op` を 3 回まで使うためです。
