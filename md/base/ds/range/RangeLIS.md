---
title: 区間の最長増加部分列 (LIS)
documentation_of: ../../neo/base/ds/range/RangeLIS.hpp
---

列 `a` について、区間 `[l, r)` の最長増加部分列 (LIS) の長さ (狭義) を答えます。列は作ったあと変えられません。

```cpp
class RangeLIS;
template <class T>
explicit RangeLIS(const std::vector<T>& a);  // a は任意の列 (整数に限らず、== と < を持つ型ならよい)
int query(int l, int r) const;               // a[l, r) の最長増加部分列の長さ。0 <= l <= r <= N
```

`a` は任意の列です。整数 (`int`、`long long`、負の値を含む列) でも、`==` と `<` を持つ型 (`std::string` など) でもかまいません。区間は $0 \le l \le r \le N$ で使います。空の区間を渡すと 0 を返します。同じ値は 2 つとも選べません (狭義の増加)。計算量は、構築が $O(N \log N)$、1 回の `query` が $O(\log N)$ です。`a` が 0 以上 $N$ 未満の値の順列のときは並べ替えを省き、判定の $O(N)$ だけが増えます。

```cpp
std::vector<int> p = {2, 0, 3, 1};
RangeLIS lis(p);
lis.query(0, 4);  // 2 (2, 3 か 0, 3 か 0, 1)
lis.query(0, 2);  // 1 (2, 0)
lis.query(1, 4);  // 2 (0, 3 か 0, 1)

std::vector<int> a = {5, 1, 5, 2};
RangeLIS lis2(a);
lis2.query(0, 4);  // 2 (1, 2)。同じ 5 の 2 つは同時に入らない

std::vector<long long> b = {-3, 10, -3, 4};
RangeLIS lis3(b);
lis3.query(0, 4);  // 2 (-3, 4)
```

## 列を順列に直す

同じ値を含む列や、値域が広い列を使うときは、型の中で列を順列に直してから、順列のときと同じ道で作ります。値の昇順に添字を並べ、同じ値どうしでは後ろの添字を先に並べ、並べた順に 0 から順位を振ります。同じ値のうち前にあるものほど大きい番号になるので、同じ値の 2 つが同時に増加部分列へ入ることはなく、狭義の増加部分列の長さが変わりません。列が 0 以上 $N$ 未満の値の順列かは、値ごとに「$0$ 以上 $N$ 未満で、まだ出ていない」ことを見る $O(N)$ の判定で調べ、順列なら番号を振り直しません。

広義の増加 (同じ値を何個でも選べる) を求めるときは、同じ値どうしの並べ方を添字の昇順にします。同じ値のうち後ろにあるものほど大きい番号になるので、同じ値の 2 つを続けて選べます。型の中は狭義だけなので、広義を求めるときは列を作る側でこの順に並べ替えてから渡します。

```cpp
std::vector<int> a = {3, 3, 1, 3};
std::vector<int> ord(a.size()), p(a.size());
std::iota(ord.begin(), ord.end(), 0);
std::sort(ord.begin(), ord.end(), [&](int i, int j) { return a[i] == a[j] ? i < j : a[i] < a[j]; });
for (int k = 0; k < (int)a.size(); ++k) p[ord[k]] = k;
RangeLIS lis(p);
lis.query(0, 4);  // 3 (3, 3, 3)。狭義なら 2
```

## 中身

Tiskin の seaweed の行 `row` を作り、$l \le i < r$ の LIS を数え上げに直します。$l \le i < r$ の範囲の LIS を $\mathrm{LIS}_p(l, r)$ と書くと、次が成り立ちます。

$$\mathrm{LIS}_p(l, r) = \#\{i : 0 \le i < r,\ \mathit{row}[i] \le l\} - l$$

行の値は 1 以上 $N$ 以下 (位置 + 1) か 0 (糸が無い) なので、詰め直さずにそのまま順位として使える [WaveletMatrix](WaveletMatrix.md)`<int, false>` に載せ、`count_le` で数えます。

行は行列の積の doubling で作ります。単位 Monge の積を ant の掃き取りで統合する形で、分割統治で積む形より速く、$N = 10^5$ で 1.8 倍ほどでした。procon-judge の yosupo-static-range-lis-query ($N, Q \le 10^5$) の同じ束の x64-gcc (Xeon 6975P-C) で、この形 (doubling と WaveletMatrix) は 156.0 ms で首位でした。Library Checker の提出 382253 の写し (17 bit の wavelet) は 163.6 ms、分割統治で行を作る形は 278〜286 ms です。構築が全体の 9 割以上を占めるので、速さは行の作り方で決まります。記録は algo-notes の notes/non-monoid-range-queries.md にあります。
