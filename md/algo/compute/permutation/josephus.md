---
title: ヨセフス問題 (最後に残る番号と除く順)
documentation_of: ../../neo/algo/compute/permutation/josephus.hpp
---

$n$ 人を輪に並べ、番号 0 の人を 1 人目として数え、`step` 人目を除いて直後から数え直すことを繰り返します。最後に残る番号と、除く順を求めます。

```cpp
std::uint64_t josephus_survivor(std::uint64_t n, std::uint64_t step);  // 最後に残る番号 (0 始まり)
std::vector<int> josephus_order(int n, std::uint64_t step);           // 除く順。末尾が最後に残る番号
```

`josephus_survivor` は、`step` が 1 か 2 なら $O(1)$、一般には $O(\min(n, \mathit{step} \log n))$ です。`josephus_order` は Fenwick 木で数えて $O(n \log n)$ です。`step` は正、`josephus_survivor` の `n` は 1 以上で、`josephus_order` の `n` は 0 でもかまいません (空を返します)。範囲外の `n` や `step` では `std::invalid_argument` を投げます。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Algorithm/Josephus.cpp` (CC0-1.0) の写しです。同梱の Fenwick 木が別の二重読み込みの防ぎを持つので、名前空間 `sirkit` を `josephus_internal` に改名し、外には上の 2 つを `using` で出しました。防ぎのマクロは `NEO_JOSEPHUS_` を頭に付けた名前にし (`SIRKIT_JOSEPHUS` のマクロが 1 本残っています)、入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

AOJ 0085 で、手元 (M2) では、この関数を使う提出が 4 ms、写しが 5 ms でした (テストデータは 1 ケース)。
