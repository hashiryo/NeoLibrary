---
title: GF(2) の線形マトロイド
documentation_of: ../../../neo/base/core/matroid/XorMatroid.hpp
---

64 bit のベクトルの集合で、$I$ のベクトルが xor で線形独立なものを独立とするマトロイドです。独立な集合は 64 個までです。

```cpp
XorMatroid(const std::vector<unsigned long long>& v);
```

`build` は $O(64 |I|)$ (I が今の並びと同じなら何もしません)、`can_add`、`can_exchange`、`circuit`、`add` は $O(64)$ です。

## 中身

`build` で I の基底を掃き出し、各行が I のどの要素の xor かを 64 bit の印で持ちます。x を基底で消して 0 になれば従属で、残った印が閉路です。

消した結果は覚えておき、基底が変わるまで使い回します。`add` は行を足すだけなので、従属だった要素の結果はそのまま使え、独立だった要素の結果だけが古くなります (add の回数の印を別に付けて見分けます)。`build` は I が今の並びと同じなら何もしないので、add した順の I を渡すと作業が省けます。
