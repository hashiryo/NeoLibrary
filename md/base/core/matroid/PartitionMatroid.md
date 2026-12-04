---
title: 分割マトロイド
documentation_of: ../../../neo/base/core/matroid/PartitionMatroid.hpp
---

要素をいくつかの組に分け、組ごとに選べる個数の上限を決めたマトロイドです。要素 $x$ は組 `part[x]` に属し、`part[x]` が $-1$ なら制限なしです。組 $c$ からは `cap[c]` 個まで選べます。

```cpp
PartitionMatroid(const std::vector<int>& part, const std::vector<int>& cap);
```

`build` は $O(|I|)$、`can_add`、`can_exchange`、`add`、`erase` は $O(1)$、`circuit` は同じ組で $I$ に入っている要素の数です。

## 中身

閉路は、x と同じ組で I に入っている要素の全部です。組ごとに、その組の要素の全数を入れる区画を最初に確保し、I に入っている分を区画の先頭から詰めて持ちます。組ごとの先頭の位置と、要素の区画の中の位置も持つので、`add` は区画の末尾に足すだけで、`erase` は区画の末尾との入れ替えで外せます。どちらも `can_add`、`can_exchange`、`circuit` をそのまま正しく保ちます (`Updatable`)。
