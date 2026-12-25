---
title: 列 (1 次関数の作用つき、葉に値の配列を持つ AVL 木)
documentation_of: ../../neo/base/ds/seq/DynamicAffineSequence.hpp
---

ひとつの法の下での列に、位置への挿入と削除、区間の反転、区間への 1 次関数 $x \mapsto a x + b$ の作用、区間の和を扱います。葉に値の配列 (最大 192 個) を持ち、葉を分け合うので、反転で値を移さずに済みます。

```cpp
template <std::uint32_t Mod = 998244353> class DynamicAffineSequence {
 public:
  DynamicAffineSequence();
  explicit DynamicAffineSequence(std::span<const std::uint32_t> values);  // 構築 O(n)
  int size() const;
  bool empty() const;
  void reserve(std::size_t count);
  void insert(int position, std::uint32_t value);
  void erase(int position);
  void reverse(int from, int to);
  void apply(int from, int to, std::uint32_t a, std::uint32_t b);
  std::uint32_t sum(int from, int to) const;
};
```

区間は半開区間 `[from, to)` です。`Mod` は $2 \le \mathrm{Mod} < 2^{30}$ で、値と係数は法 `Mod` で正規化します。`sum` は空区間なら 0 です。`insert`、`erase`、`reverse`、`apply`、`sum` は償却 $O(1 + \log(n+1))$ 時間です。`NDEBUG` でないときは、範囲の外の位置と区間で例外 (`std::out_of_range`) が飛びます。

木は高さで釣り合わせた二分木で、葉が値の配列を持ちます。隣り合う葉は配列を分け合うことがあり、区間の反転は両端の葉を値の配列を写さずに割って、間の部分木に反転の印を付けてつなぎ直します。葉の数が列の長さに比べて増えたときは、全体を 1 度ならしてから組み直します。反転が続くときは、木の高さの差の許しを広げます。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Dynamic_Affine_Sequence.cpp` (CC0-1.0) の写しです。名前空間を外し、入力の検査は `NDEBUG` のときに省くようにしました。SIMD は `simd.hpp` の道に合わせ、値の和と、塊の一部への作用 (作用前の和も同時に返す) を 8 個ずつ AVX2 で行います。中のコメントと書式は元のままです。

手元 (Apple M2 Max、SIMDe) で、Library Checker の dynamic_sequence_range_affine_range_sum の 33 ケースがすべて写しの提出と同じ答えになりました。同じ実行で、`max_03` (区間への作用だけ) は写しの 608 ms に対して 464 ms、`max_random_00` は 460 ms に対して 426 ms でした。x64-gcc の値は procon-judge の CI で測ります。
