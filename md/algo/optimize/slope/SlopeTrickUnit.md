---
title: 傾き 1 ずつの軽い slope trick
documentation_of: ../../neo/algo/optimize/slope/SlopeTrickUnit.hpp
---

傾きが整数で、折れ点が整数の位置にある区分線形な凸関数を、傾き 1 ずつの折れ点を 2 本のヒープに持って扱います。重みつきの折れ点、定義域の壁、窓の最小などを持つ汎用の [SlopeTrick](SlopeTrick.md) より機能は少ないものの、傾き 1 ずつで足りる問題では速く動きます。

```cpp
class SlopeTrickUnit {                                   // f(x) = 0 から始める
  struct Argmin { std::optional<std::int64_t> lower, upper; };   // 最小を取る閉区間 (欠けた端は無限大)
  void add_left_hinge(std::int64_t a);                   // f += max(a - x, 0)
  void add_right_hinge(std::int64_t a);                  // f += max(x - a, 0)
  void add_abs(std::int64_t a);                          // f += |x - a|
  void add_constant(std::int64_t c);                     // f += c
  std::int64_t min_value() const;                        // 最小値。O(1)
  Argmin argmin() const;                                 // O(1)
  void shift(std::int64_t a);                            // f(x) <- f(x - a)
  void shift(std::int64_t a, std::int64_t b);            // f(x) <- min_{x-b <= y <= x-a} f(y) (a <= b)
  void clear_right();                                    // f(x) <- min_{y <= x} f(y)
  void clear_left();                                     // f(x) <- min_{y >= x} f(y)
  std::int64_t eval(std::int64_t x) const;               // f(x)。O(k)
  void merge(const SlopeTrickUnit& g);                   // f += g
};
```

折れ点の数を $k$ として、折れ点を足す操作は償却 $O(\log k)$ です。`shift` は折れ点を走査せず、ずらし幅だけを変えます。座標と途中の和は `std::int64_t` に収まる必要があり、超えると `std::overflow_error` を投げます。`shift(a, b)` の a > b は検査有効時に `std::invalid_argument` を投げます。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Slope_Trick.cpp` (CC0-1.0) の写しです。元のクラス名 `SlopeTrick` が NeoLibrary の [SlopeTrick](SlopeTrick.md) とぶつかるので、名前空間 `sirkit` を `slope_trick_unit_internal` に改名し、外には `SlopeTrickUnit` という名前で出しました。二重読み込みの防ぎのマクロに `NEO_SLOPE_TRICK_UNIT_` を付け直し、入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

AtCoder ABC127 F で、手元 (M2) では、この型を使う提出が 31 ms、汎用の [SlopeTrick](SlopeTrick.md) を使う提出が 76 ms でした (どちらも入出力は Scanner と Printer)。
