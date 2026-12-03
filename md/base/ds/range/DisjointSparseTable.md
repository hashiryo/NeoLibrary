---
title: 区間の積 (結合的な演算、静的な列)
documentation_of: ../../neo/base/ds/range/DisjointSparseTable.hpp
---

静的な列について、区間の積を答えます。演算が結合的なら何でも使えます。非可換でもかまいません。列は作ったあと変えられません。

```cpp
template <class M> class DisjointSparseTable;
explicit DisjointSparseTable(const std::vector<T>& a);
int size() const;
T prod(int l, int r) const;  // op(a[l], ..., a[r - 1])
```

`M` は `using T` と `static T op(T, T)` を持つ struct で渡します。`op` は結合的であることが要ります。

<!-- textlint-disable ja-technical-writing/max-comma -- 数式の引数の区切りを読点として数えるため -->
$$\mathrm{op}(\mathrm{op}(a, b), c) = \mathrm{op}(a, \mathrm{op}(b, c))$$
<!-- textlint-enable ja-technical-writing/max-comma -->

単位元は要りません (空の区間は問わない)。`prod(l, r)` は $0 \le l < r \le N$ で使います。構築は $O(N \log N)$、1 回の `prod` は $O(1)$ です。

最大を引く例です。

```cpp
struct Max {
 using T= long long;
 static T op(T a, T b) { return a < b ? b : a; }
};
std::vector<long long> a= {3, 1, 4, 1, 5};
DisjointSparseTable<Max> st(a);
long long m= st.prod(1, 4);  // max(1, 4, 1) = 4
```

行列の積を引く例です。並びの積は左から掛ける順で、$A_l A_{l+1} \cdots A_{r-1}$ になります。

```cpp
struct MatMul {
 using T= std::array<long long, 4>;  // 行優先の 2 x 2
 static T op(const T& x, const T& y) {
  return {x[0] * y[0] + x[1] * y[2], x[0] * y[1] + x[1] * y[3],
          x[2] * y[0] + x[3] * y[2], x[2] * y[1] + x[3] * y[3]};
 }
};
DisjointSparseTable<MatMul> st(mats);
auto p= st.prod(l, r);  // A[l] * A[l + 1] * ... * A[r - 1]
```

列を 2 の冪に切り上げ、段 $h$ では幅 $2^{h+1}$ の塊ごとに、真ん中から左へ畳んだ積と右へ畳んだ積を持ちます (段 0 は元の列そのもの)。区間 `[l, r)` は $j = r - 1$ として、$l$ と $j$ の最上位の違う bit の段から `d[l]` と `d[j]` の 2 つを畳みます。$l$ と $j$ が同じ塊の左右に分かれるのはその段だけなので、2 つの積は重なりません。冪等でない演算でも使えるのはこのためです。

段は 1 本の配列に、段ごとに 64 byte ずつ先頭をずらして詰めます。段の長さが 2 の冪なので、ずらさないと同じ添字の別の段が同じキャッシュの組に入ります。1 MB 以上は 2 MB 境界に置いて huge page を頼みます (Linux のみ)。

表は $N \log N$ 個で、$N = 5 \times 10^5$、4 byte の値で 40 MB です。冪等な演算なら [SparseTable](SparseTable.md) のほうがクエリで畳む回数が 1 回少なくて済みます。最小だけなら、表が $O(N)$ の [RangeMin](RangeMin.md) のほうが速くて小さいです。今の Library の DisjointSparseTable は演算を `std::function` で受けるので、そのまま写すより速いです。

結合法則だけで使える点は同じで、`op` が軽いなら [BlockDisjointSparseTable](BlockDisjointSparseTable.md) のほうが速くて表も小さいです。列を 16 個ずつの塊に分けるので、表が $N \log N$ から $3N + (N / 16) \log (N / 16)$ に減り、同じ束の yosupo-staticrmq で約 3.2 倍速いです。この構造が勝つのは `op` が重いときです。塊の構造は 1 回の問いに `op` を 3 回まで使うためです。
