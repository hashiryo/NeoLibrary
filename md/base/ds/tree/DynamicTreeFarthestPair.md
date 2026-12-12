---
title: 有効な 2 頂点の最遠距離 (木)
documentation_of: ../../neo/base/ds/tree/DynamicTreeFarthestPair.hpp
---

木 (辺の重みは 0 以上の整数) の上の有効・無効の切り替えを受け、有効な 2 頂点どうしの距離の最大を返します。

```cpp
template <class W = int> class DynamicTreeFarthestPair;
DynamicTreeFarthestPair(int n, const std::vector<std::array<int, 3>>& es);  // es は (u, v, w) の並び (0 始まり)
void set_active(int v, bool b);  // 頂点 v を有効 (true) にするか、無効 (false) にするか
long long farthest() const;      // 有効な頂点が無ければ -1、1 個なら 0、2 個以上なら距離の最大
```

```cpp
DynamicTreeFarthestPair<int> fp(n, es);
for (int v = 0; v < n; ++v) fp.set_active(v, true);
long long d = fp.farthest();     // 全部を有効にしたときの直径
fp.set_active(0, false);         // 頂点 0 を無効にする
```

頂点の番号の上のセグメント木に、区間の有効な頂点の直径の端点 2 つと、その距離を持ちます。2 つの区間を併せた集合の直径の端点は、それぞれの直径の端点 4 つの中にあります (木の距離は、重みが 0 以上のとき、三角不等式と 4 点条件を満たすため)。併合では、子の直径 2 つと、端点の 4 組の距離を比べます。距離は [LCA](LCA.md) で $O(1)$ です。

- 構築は $O(N \log N)$、更新は $O(\log N)$、問いは $O(1)$ です。
- 記憶は、セグメント木の端点 2 本 (`int`) と距離 (64 bit) がそれぞれ $2 \times 2^k$ 個 ($k$ は $N$ 以上の最小)、根からの重みつき距離が $N$ 個、LCA の表が $O(N)$ です。$N = 10^5$ で 5 MB ほどです。
- 有効な頂点が 0 個のときは -1、1 個のときは 0 を返します。洛谷 P2056 の出力の決まりに合わせています。
- 木であることを前提にします (辺の数が $n - 1$ で連結)。森は受けません。重みは 0 以上で、根からの距離の和が `W` に収まってください。足りないときは `W` を `long long` などに広げてください。
