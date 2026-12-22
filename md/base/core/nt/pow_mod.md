---
title: 累乗の核 (共通の部品)
documentation_of: ../../neo/base/core/nt/pow_mod.hpp
---

64 bit までの法での累乗です。[mod64.hpp](mod64.md) の `pow_mod` と [ラベル付きグラフの数え上げ](../../../algo/count/graph/labeled_graph_count.md) が使います。公開の名前ではないので、提出からは mod64.hpp の `pow_mod` を呼んでください。

```cpp
namespace pow_mod_internal {
constexpr unsigned long long pow_mod(unsigned long long a, unsigned long long e, unsigned long long p);
}
```

$a^e \bmod p$ を繰り返し二乗法で求めます。`constexpr` なので、定数の表を作るときにも使えます。
