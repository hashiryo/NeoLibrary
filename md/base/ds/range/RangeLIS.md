---
title: 区間の最長増加部分列 (LIS)
documentation_of: ../../neo/base/ds/range/RangeLIS.hpp
---

順列 `p` について、区間 `[l, r)` の最長増加部分列 (LIS) の長さを答えます。列は作ったあと変えられません。

```cpp
class RangeLIS;
explicit RangeLIS(const std::vector<int>& p);  // p は 0 以上 N 未満の値がちょうど 1 回ずつ出る列
int query(int l, int r) const;                 // p[l, r) の最長増加部分列の長さ。0 <= l <= r <= N
```

`p` は順列 (`0` 以上 `N` 未満の値がちょうど 1 回ずつ出る列) です。区間は $0 \le l \le r \le N$ で使います。空の区間を渡すと 0 を返します。計算量は、構築が $O(N \log N)$、1 回の `query` が $O(\log N)$ です。

```cpp
std::vector<int> p = {2, 0, 3, 1};
RangeLIS lis(p);
lis.query(0, 4);  // 2 (2, 3 か 0, 3 か 0, 1)
lis.query(0, 2);  // 1 (2, 0)
lis.query(1, 4);  // 2 (0, 3 か 0, 1)
```

## 順列でない列を使うとき

同じ値を含む列や、値域が広い列の狭義の増加部分列の長さも、順位を振って順列に直せば同じ型で求まります。値の昇順に添字を並べ、同じ値どうしでは後ろの添字を先に並べ、並べた順に 0 から順位を振ります。同じ値のうち前にあるものほど大きい番号になるので、同じ値の 2 つが同時に増加部分列へ入ることはなく、狭義の増加部分列の長さが変わりません。

```cpp
std::vector<int> a = {5, 1, 5, 2};
std::vector<int> ord(a.size()), p(a.size());
std::iota(ord.begin(), ord.end(), 0);
std::sort(ord.begin(), ord.end(), [&](int i, int j) { return a[i] == a[j] ? i > j : a[i] < a[j]; });
for (int k = 0; k < (int)a.size(); ++k) p[ord[k]] = k;
RangeLIS lis(p);
lis.query(0, 4);  // 2 (1, 2)。同じ 5 の 2 つは同時に入らない
```

広義の増加 (同じ値を何個でも選べる) を求めるときは、同じ値どうしの並べ方を添字の昇順にします。

## 中身

Tiskin の seaweed の行 `row` を作り、$l \le i < r$ の LIS を数え上げに直します。$l \le i < r$ の範囲の LIS を $\mathrm{LIS}_p(l, r)$ と書くと、次が成り立ちます。

$$\mathrm{LIS}_p(l, r) = \#\{i : 0 \le i < r,\ \mathit{row}[i] \le l\} - l$$

行の値は 1 以上 $N$ 以下 (位置 + 1) か 0 (糸が無い) なので、詰め直さずにそのまま順位として使える [WaveletMatrix](WaveletMatrix.md)`<int, false>` に載せ、`count_le` で数えます。

行は行列の積の doubling で作ります。単位 Monge の積を ant の掃き取りで統合する形で、分割統治で積む形より速く、$N = 10^5$ で 1.8 倍ほどでした。procon-judge の yosupo-static-range-lis-query ($N, Q \le 10^5$) の同じ束の x64-gcc (Xeon 6975P-C) で、この形 (doubling と WaveletMatrix) は 156.0 ms で首位でした。Library Checker の提出 382253 の写し (17 bit の wavelet) は 163.6 ms、分割統治で行を作る形は 278〜286 ms です。構築が全体の 9 割以上を占めるので、速さは行の作り方で決まります。記録は algo-notes の notes/non-monoid-range-queries.md にあります。
