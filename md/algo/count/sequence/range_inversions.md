---
title: 区間の転倒数 (クエリを先に全部読む)
documentation_of: ../../neo/algo/count/sequence/range_inversions.hpp
---

静的な列について、区間の転倒数のクエリをまとめて解きます。

```cpp
template <class T> std::vector<long long> range_inversions(const std::vector<T>& a, const std::vector<std::pair<int, int>>& qs);
```

`qs[i]` が `(l, r)` なら、戻り値の `i` 番目は、$l \le i < j < r$ かつ $a_i > a_j$ の組の数です。等しい値の組は数えません。`l` と `r` は $0 \le l \le r \le n$ を満たします。`T` は `<` で比べられる型なら何でもよく、8 バイトまでの整数なら基数ソートで、それ以外は比較で順位を付けます。

```cpp
std::vector<int> a = {3, 1, 2, 1};
auto ans = range_inversions(a, {{0, 4}, {1, 4}, {2, 2}});  // {4, 1, 0}
```

クエリを 1 つずつ受けて、その場で答える必要があるときは、[RangeInversions](../../../base/ds/range/RangeInversions.md) を使ってください。

## 仕組み

等しい値は添字の小さい順に並べて順位を付けます。こうすると順位は順列になり、等しい値の組は転倒に入りません。順位を $R$、区間 `[l, r)` の転倒数を `inv(l, r)` と書くと、次の式になります。

```text
inv(l, r) = inv(0, r) - inv(0, l) - (i < l <= j < r かつ R[i] > R[j] の組の数)
```

右端 $r$ を左から順に進めながら、位置 $i$ ごとに $c_i = \#\{j < r : R_j < R_i\}$ を持ちます。最後の項は、$c_0 + \cdots + c_{l-1}$ から $l(l-1)/2$ を引いた値です。

$r$ を 1 つ進めると、順位が $R_r$ より大きい位置の $c$ が 1 ずつ増えます。順位と位置の両方を $\sqrt{n}$ 個ほどの塊に分けて、次のように持ちます。

- 順位の塊ごと増える分は、塊の番号で引く表に足す。
- 端の塊の分だけ、位置ごとの値と、位置の塊ごとの和に足す。
- 和を求めるときは、位置の塊ごとの和と、「位置の塊の手前に、順位の各塊の位置がいくつあるか」の表を使う。

$r$ を進めるのも、クエリ 1 つも $O(\sqrt{n})$ です。表を足す所と積の和は、AVX2 で 8 個ずつ計算します。

AVX2 の命令を使うので、判定サイトで有効になっていなければ `#pragma GCC target` で有効にしてください ([simd](../../../base/core/util/simd.md))。

計算量は $O((n + q)\sqrt{n})$、記憶は $O(n)$ です。$n$ は $2 \times 10^6$ までを想定しています。手元 (M2、SIMDe) で、$n = q = 10^5$ が 30〜35 ms、$n = q = 10^6$ が 1.2〜1.6 秒でした (2026-12-23)。Mo's algorithm と Fenwick で解くと、$n = q = 10^5$ で 860 ms かかります。
