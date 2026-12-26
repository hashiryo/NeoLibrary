---
title: 区間最小 (静的な列)
documentation_of: ../../neo/base/ds/range/RangeMin.hpp
---

32 bit の符号なし整数の列について、区間の最小を答えます。列は作ったあと変えられません。

```cpp
explicit RangeMin(const std::vector<unsigned>& a);
RangeMin(const unsigned* a, int n);             // a から n 個の列
template <class F> RangeMin(int n, F&& write);  // write(p) が p[0], ..., p[n - 1] に列を書く
unsigned min(int l, int r) const;  // min(a[l], ..., a[r - 1])
int size() const;
static constexpr int FLAT = 1 << 15;
unsigned flat_min(int l, int r) const;  // size() が FLAT 以下のときだけ使える、短い min
```

`min(l, r)` は $0 \le l < r \le N$ で使います。構築は $O(N + (N / 16) \log (N / 16))$、1 回の `min` は $O(1)$ です。

長さが $2^{15}$ 以下なら、列そのものに sparse table を載せます。表がキャッシュに収まるので、1 回の問い合わせは 2 か所を読むだけのこの形がいちばん速くなります。長さが $2^{15}$ (`FLAT`) 以下と分かっているときは、`min` の代わりに `flat_min` を使えます。答えは同じで、長い列の道を含まないぶん命令が少なく、並べ替えの比較関数のように何か所にも展開される関数の中で呼んでも、展開されたままになります。

それより長い列は 16 個ずつの塊に分け、塊の中で左から累積した最小と、右から累積した最小を持ちます。塊ごとの最小の列には sparse table を載せます。長さが 16 より大きい区間は、両端が必ず別の塊にあるので、両端の累積と、間の塊の sparse table の 2 か所を引いた min が答えです。長さが 16 以下の区間は、左端から 16 個を AVX2 で読んで、区間の外を最大値で埋めた min を返します。塊の境目をまたぐかどうかで分けないので、短い区間ばかりを引くときに分岐の予測が外れません。表は $N = 5 \times 10^5$ で 8 MB ほどで、1 MB 以上なら 2 MB 境界に置いて huge page を頼みます (Linux のみ)。

procon-judge の yosupo-staticrmq ($N = Q = 5 \times 10^5$) で測ると、構築とクエリを合わせた時間は、EPYC 7763 の x64-gcc で最大 4.2 ms ほどです。今の Library の SparseTable の 5.8 分の 1 にあたります。
