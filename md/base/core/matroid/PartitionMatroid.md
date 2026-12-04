---
title: 分割マトロイド
documentation_of: ../../../neo/base/core/matroid/PartitionMatroid.hpp
---

要素をいくつかの組に分け、組ごとに選べる個数の上限を決めたマトロイドです。要素 $x$ は組 `part[x]` に属し、`part[x]` が $-1$ なら制限なしです。組 $c$ からは `cap[c]` 個まで選べます。

```cpp
PartitionMatroid(const std::vector<int>& part, const std::vector<int>& cap);
```

`build` は $O(|I| + 組の数)$、`can_add`、`can_exchange`、`add` は $O(1)$、`circuit` は同じ組で $I$ に入っている要素の数です。

## 中身

閉路は、x と同じ組で I に入っている要素の全部です。`build` で組ごとの要素の列を作っておき、`circuit` はその列をそのまま返します。
