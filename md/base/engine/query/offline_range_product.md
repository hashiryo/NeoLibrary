---
title: オフラインの静的区間積 (分割統治)
documentation_of: ../../neo/base/engine/query/offline_range_product.hpp
---

静的な列と区間の問いをまとめて受け、問いの順に区間の積を返します。列を半分に分ける分割統治で、節の真ん中から左右へ積を伸ばしておき、真ん中をまたぐ問いはそこで 2 つの積の積として答えます。段ごとの表を全部は持たないので、記憶は列と問いの数に比例します。

```cpp
template <class M>
std::vector<typename M::T> offline_range_product(
    const std::vector<typename M::T>& a,
    const std::vector<std::pair<int, int>>& qs);
```

`M` は `using T`、`static T op(T, T)`、`static T ti()` を持つ struct で渡します。`qs[i] = {l, r}` は区間 `[l, r)` で、$0 \le l \le r \le N$ です。返すのは問いの順の積で、空の区間 `l = r` の答えは `ti()` です。

```cpp
std::vector<Aff> a = ...;
std::vector<std::pair<int, int>> qs = {{0, 3}, {1, 3}, {2, 2}};
auto ans = offline_range_product<AffMonoid>(a, qs);
// ans[0] = a[0] ∘ a[1] ∘ a[2]、ans[1] = a[1] ∘ a[2]、ans[2] = ti()
```

時間は積 `op` を合わせて $O((N + Q) \log N)$ 回、記憶は $O(N + Q)$ です。$N$ は列の長さ、$Q$ は問いの数です。

## 中身

1. 節 `[l, r)` の真ん中を `m` とし、`m - 1` から `l` へ後ろ向きの積 `buf[i] = a[i] ∘ ... ∘ a[m - 1]` と、`m` から `r - 1` へ前向きの積 `buf[i] = a[m] ∘ ... ∘ a[i]` を作ります。
2. 真ん中をまたぐ問い `[ql, qr)` (`ql < m < qr`) は `buf[ql] ∘ buf[qr - 1]` で答えます。
3. またがない問いは、子の節のどちらかへ送ります。幅が 1 の節まで来た問いは、その 1 点 `a[x]` が答えです。
4. 節に残った問いは、番号の列 `ids` の中で節ごとの範囲に詰め、左右の子へ振り分けます。問いの番号を並べ替えるだけで、問いごとの入れ物は作りません。

各段で節は列を重ならないように覆うので、段ごとの積の回数は $N$ 以下です。段の数は $\lceil \log_2 N \rceil$ なので、全体で $O(N \log N)$ 回です。問いは真ん中をまたぐまで子へ送られ、1 段で 1 回だけ番号が動くので、$O(Q \log N)$ 回です。

## 使いどころ

積が軽いモノイドでは、問いを 1 つずつ受ける [BlockDisjointSparseTable](../../ds/range/BlockDisjointSparseTable.md) や [StaticRangeProduct](../../ds/range/StaticRangeProduct.md) のほうが速い見込みです。こちらが利点になるのは、積が重いモノイド (2 × 2 行列など) で、$O(N \log N)$ の表を持たずに済むときです。
