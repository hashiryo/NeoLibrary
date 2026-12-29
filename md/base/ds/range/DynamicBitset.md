---
title: 動的なビット列 (DynamicBitset)
documentation_of: ../../neo/base/ds/range/DynamicBitset.hpp
---

長さを固定したビット列です。1 bit の読み書き、AND の 1 の数、シフト、1 の位置の探索を行います。

```cpp
class DynamicBitset {
 public:
  class reference;   // 非 const の [] が返す、代入と flip のできる proxy
  explicit DynamicBitset(std::size_t n = 0, bool value = false);
  explicit DynamicBitset(std::string_view text);   // 高位からの 01 文字列
  std::size_t size() const noexcept;
  std::span<const std::uint64_t> words() const noexcept;
  bool test(std::size_t pos) const;
  reference operator[](std::size_t pos);
  DynamicBitset& set(std::size_t pos, bool value = true);
  DynamicBitset& reset(std::size_t pos);
  DynamicBitset& flip(std::size_t pos);
  std::size_t count() const noexcept;
  std::size_t count(std::size_t l, std::size_t r) const;   // [l, r) の 1 の数
  std::size_t intersection_count(const DynamicBitset& other) const;
  bool intersection_parity(const DynamicBitset& other) const;
  DynamicBitset& shift_or(std::size_t shift);              // 自身に自身の左シフトを OR
  std::size_t find_first() const noexcept;                 // 最初の 1 の位置。無ければ size()
  std::size_t find_next(std::size_t pos) const noexcept;  // pos より後の最初の 1。無ければ size()
  std::size_t find_prev(std::size_t pos) const noexcept;  // pos より前の最後の 1。無ければ size()
  void resize(std::size_t n, bool value = false);
  std::string to_string() const;
  // ほかに &= |= ^= と & | ^ ~、==、<< <<= >> >>=、set() reset() flip() all() any() none() など
};
```

`n` bit を 0 で初期化するか、`value` を渡して全部同じ値にします。`DynamicBitset("1011")` のように 01 文字列からも作れます。このとき文字列の先頭が一番上の bit (位置 `n - 1`) です。

`intersection_count(other)` は 2 つの AND の 1 の数で、`intersection_parity(other)` はその偶奇です。1 bit の操作と `size()` は $O(1)$ で、全 bit の操作、2 項の演算、シフト、探索は $O(\lceil n / 64 \rceil)$ です。`NDEBUG` でないときは、範囲外の位置、長さの合わない 2 項の演算、`count(l, r)` の範囲の誤り、01 以外の文字を含む文字列が例外で止まります。

x86_64 の gcc と clang では、対応する CPU のとき POPCNT と AVX2 の経路を使います。clang で AVX2 が既定の対象なら、標準のループを自動でベクトル化する経路にします。arm では `__ARM_NEON` のときに Neon の経路を使います。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Dynamic_Bitset.cpp` (CC0-1.0) の写しです。名前空間 `sirkit` を `dynamic_bitset_internal` に改名し、外には `DynamicBitset` を `using` で出しました。二重読み込みの防ぎのマクロに `NEO_DYNAMIC_BITSET_` を付け直し、入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

AtCoder ABC258 G で、23 ケースの最大が手元 (M2、pj run --env local) で 280 ms、写しが 242 ms でした (入力と出力を含む値。写しは元のソースのまま入力の検査を省いて組んでいる)。
