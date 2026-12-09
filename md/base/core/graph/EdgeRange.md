---
title: 辺の並びの判定
documentation_of: ../../neo/base/core/graph/EdgeRange.hpp
---

アルゴリズムが辺の並びを受けるときの判定 (`EdgeRange`) です。辺の型を決め打ちせず、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます。

```cpp
template <class R> concept EdgeRange;  // 番号で引ける範囲で、要素を 2 つの端点に分けられる型の並び
```

`EdgeRange` は、`std::ranges::random_access_range` かつ `std::ranges::sized_range` で、要素の型が次のどちらかを満たす並びです。

- 集約でメンバが 2 つの型 (`Edge` や、メンバが 2 つの自前の struct)。`T{int(), int()}` で初期化できて、`T{int(), int(), int()}` では初期化できないことで見分けます。
- 要素数が 2 のタプルの口を持つ型 (`std::array<int, 2>`、`std::pair<int, int>`、`std::tuple<int, int>`)。

受ける並びの例です。

```cpp
std::vector<Edge> es;                    // 辺の型
std::vector<std::array<int, 2>> es;      // 配列
std::vector<std::pair<int, int>> es;     // pair
std::array<std::pair<int, int>, 3> es;   // 要素数が決まっている範囲
```

受けない並びの例です。

```cpp
std::vector<int> par;               // 親の列。要素が端点に分けられない
std::vector<std::array<int, 3>> x;  // 要素が 3 つ
std::vector<std::string> s;         // 端点に分けられない
```

辺の列と親の列の両方を受ける口 ([HeavyLightDecomposition](../../ds/tree/HeavyLightDecomposition.md) など) で、2 つを取り違えないようにするための判定です。要素の型がメンバ 2 つの struct なら `auto [u, v] = es[i];` で端点を読めます。`std::pair` を継承した型はメンバが基底にあるので、構造化束縛できず、受けません。

辺の型 (`Edge`) と、入力を読むときの入れ物 (`EdgeList`) は [辺の列](EdgeList.md) にあります。アルゴリズムのヘッダはこのヘッダだけを include するので、グローバルな `Edge` を持つ別のライブラリと同じ提出に混ぜても、名前がぶつかりません。
