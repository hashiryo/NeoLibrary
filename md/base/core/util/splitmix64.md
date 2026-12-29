---
title: splitmix64 の核 (乱数の共通の部品)
documentation_of: ../../neo/base/core/util/splitmix64.hpp
---

splitmix64 の生成器と、値の仕上げだけの `mix` です。公開の名前ではありません。`<random>` は読みません。

```cpp
namespace splitmix64_internal {
struct SplitMix64 {
 SplitMix64();
 explicit constexpr SplitMix64(unsigned long long seed);
 [[gnu::always_inline]] constexpr unsigned long long next();
};
[[gnu::always_inline]] inline constexpr unsigned long long mix(unsigned long long z);
}
```

`SplitMix64` は、状態 `x` に `0x9e3779b97f4a7c15` を足し、その値を 2 回のシフトと掛け算で混ぜて 64 bit の値を 1 つ返します。同じ種からは同じ列が出ます。既定の構築では状態 `x` を初期化しないので、値を入れてから使います。`mix(z)` は足し込みをせず、同じ混ぜ方で `z` の仕上げだけをします。

[HashMap](../../ds/hash/HashMap.md)、[ZobristHash](../../ds/hash/ZobristHash.md)、[Matrix](../linalg/Matrix.md)、[DFA](../../../algo/count/automata/DFA.md)、[discrete_log](../../../algo/compute/nt/discrete_log.md)、[primitive_root](../../../algo/compute/nt/primitive_root.md)、[poly_roots](../../../algo/compute/poly/poly_roots.md)、[linear_matroid_parity](../../../algo/optimize/matroid/linear_matroid_parity.md)、[max_cut](../../../algo/optimize/cut/max_cut.md)、[k_path](../../../algo/optimize/path/k_path.md)、[convex_hull_3d](../../../algo/compute/geo/convex_hull_3d.md)、[min_enclosing_circle](../../../algo/compute/geo/min_enclosing_circle.md)、[RootedTreeIsomorphism](../../../algo/compute/tree/RootedTreeIsomorphism.md)、[RollingHash](../../ds/string/RollingHash.md)、[OnlineDynamicConnectivity](../../ds/tree/OnlineDynamicConnectivity.md) の 15 本が、内部の名前空間からこのヘッダを読みます。

[rng](rng.md) は `<random>` を読む xorshift64 で、種を `std::random_device` から作ります。splitmix64 の式だけを使う所は、`<random>` を読まないこのヘッダを使います。
