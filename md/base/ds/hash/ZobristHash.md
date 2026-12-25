---
title: Zobrist ハッシュ (集合と多重集合の指紋)
documentation_of: ../../neo/base/ds/hash/ZobristHash.hpp
---

鍵 (`std::uint64_t`) から 2 つの 64 bit 値の組への対応を作り、集合や多重集合の指紋を計算します。対応表は持たず、鍵ごとに 1 回の計算で値を出します。

```cpp
class ZobristHash {
 public:
  struct Value {
    std::uint64_t first = 0;
    std::uint64_t second = 0;
    // ==、!=、^、^=、+、+=、-、-= (成分ごと。加減算は mod 2^64)
  };
  ZobristHash();                                                 // 乱数から種を選ぶ
  explicit constexpr ZobristHash(std::uint64_t seed) noexcept;  // 種を指定する
  constexpr Value operator()(std::uint64_t key) const noexcept;  // O(1)
};
```

集合の指紋は、集合に入れた鍵の値の `^` で作ります。多重集合の指紋は、追加と削除のたびに `+=` と `-=` で作ります。比べる 2 つの指紋は同じハッシュ (同じ種) で作ってください。指紋が一致しても衝突の可能性があるので、確実に比べたいときは、同じ鍵の組で作った指紋どうしを 1 回比べる用途にだけ使います。

鍵は `mix(key + first_seed_)` と `mix(key ^ second_seed_)` で混ぜ、2 つの種は `mix(seed + kSeedStep)` と `mix(seed + 2 * kSeedStep)` で作ります。`mix` は splitmix64 の仕上げです。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Zobrist_Hash.cpp` (CC0-1.0) の写しです。名前空間を外し、混ぜる式は `neo/base/core/util/splitmix64.hpp` の `mix`、`ZobristHash()` の種は [rng](../../core/util/rng.md) の `rng()` から作るようにしました。中のコメントと書式は元のままです。

AtCoder ABC250 E で、このクラスを使う提出が手元 (M2、20 ケースの最大) で 47 ms、写しが 81 ms でした。
