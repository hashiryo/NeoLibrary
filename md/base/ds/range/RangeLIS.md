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

`a` は任意の列です。整数 (`int`、`long long`、負の値を含む列) でも、`==` と `<` を持つ型 (`std::string` など) でもかまいません。区間は $0 \le l \le r \le N$ で使います。空の区間を渡すと 0 を返します。同じ値は 2 つとも選べません (狭義の増加)。計算量は、構築が $O(N \log^2 N)$、1 回の `query` が $O(\log N)$ です。`a` が 0 以上 $N$ 未満の値の順列のときは並べ替えを省き、判定の $O(N)$ だけが増えます。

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

順列 $p$ について、$\mathrm{LIS}(l, r) = (r - l) - \#\{i \ge l : c_i < r\}$ となる組 $(i, c_i)$ があります (Tiskin の seaweed。$c_i$ は無いこともあり、同じ値は 2 度出ません)。長さ $r - l$ から、伸びなかった分を引く形です。列 `row` を $\mathit{row}[c_i] = i + 1$、ほかを 0 と置くと、次のように 1 種類の数え上げになります。

$$\mathrm{LIS}(l, r) = \#\{j : 0 \le j < r,\ \mathit{row}[j] \le l\} - l$$

値が 0 以上 $N$ 以下なので、詰め直さずにそのまま順位として使える [WaveletMatrix](WaveletMatrix.md)`<int, false>` に載せ、`count_le` で数えます。

組は、値で分ける分割統治で求めます。

1. 前からの最大値が位置と一致する所で列を切ります。そこをまたぐ値の大小は決まっているので、切れ目ごとに別に解けます。整列に近い列は、ここで小さく分かれます。
2. 値の小さい半分の部分列と大きい半分の部分列について、組を求めます。大きい値は小さい値の後ろにだけ続くので、LIS はどこかの位置で 2 つに分かれます。これは min-plus 積で、組の側では順列どうしの積 (単位 Monge の積) になり、$O(N \log N)$ で計算できます。
3. 要素が 2048 個以下になったら、$O(N^2)$ の計算に切り替えます。すべての左端の patience sorting を同時に進める形で、16 bit の値を AVX2 で 16 個ずつ回します。

作業領域は最大で int 35 N 個分です。初期化しないので、実際に使うのは乱数の順列で 6 割ほどです。

## 測った値

手元 (M2) で、2026-12-26 までの実装 (行列の積の doubling で行を作る形) と、構築の時間を同じプログラムで比べました。問い合わせは前と同じです。

| 入力 | 前 | 今 |
| --- | ---: | ---: |
| 乱数の順列 ($N = 1000$) | 1.50 ms | 0.24 ms |
| 乱数の順列 ($N = 10^5$) | 229 ms | 63 ms |
| 乱数の順列 ($N = 5 \times 10^5$) | 1604 ms | 553 ms |
| 逆順 ($N = 10^5$) | 131 ms | 29 ms |
| 整列済み ($N = 10^5$) | 188 ms | 1.4 ms |

CI の x64-gcc (EPYC 9V74) では、yosupo-static-range-lis-query ($N, Q \le 10^5$) の最大が 180 ms から 65 ms になりました。

## 出典

値で分ける方法は [Core-Sparse Monge Matrix Multiplication](https://doi.org/10.4230/LIPIcs.ESA.2025.74) (Gawrychowski, Gorbachev, Kociumaka) により、実装は reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Algorithm/Static_Range_LIS.cpp` (CC0-1.0) によります。
