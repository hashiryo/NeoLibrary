---
title: 2 次元のローリングハッシュ (RollingHash2D)
documentation_of: ../../neo/base/ds/string/RollingHash2D.hpp
---

文字の格子 H 行 W 列の前計算から、任意の部分長方形のハッシュを $O(1)$ で返します。法は [ローリングハッシュ](RollingHash.md) と同じ $2^{61} - 1$ で、行と列に別の基数を使います。

```cpp
class RollingHash2D {
  RollingHash2D();
  explicit RollingHash2D(const std::vector<std::string>& grid);
  template <class T> explicit RollingHash2D(const std::vector<std::vector<T>>& grid);
  int height() const;
  int width() const;
  std::uint64_t get(int xl, int xr, int yl, int yr) const;  // [xl, xr) x [yl, yr) のハッシュ
};
```

`get` は行の区間 `[xl, xr)` と列の区間 `[yl, yr)` の交わる部分長方形のハッシュを返します。`0 <= xl <= xr <= height()`、`0 <= yl <= yr <= width()` を前提にします。空の長方形のハッシュは 0 です。

文字列の版は文字を unsigned char の値として、`std::vector<T>` の版は値を $2^{61} - 1$ で割った余りとして扱います (負の値も数学の余りにするので、-1 は $2^{61} - 2$ です)。値が 0 の項があっても同じ大きさの部分長方形どうしなら比べられるので、ハッシュを比べるときは 2 つの部分長方形の縦と横の長さをそろえてください。同じ大きさの異なる 2 つの部分長方形のハッシュが一致する確率は、縦を $h$、横を $w$ として $(h + w) / (2^{61} - 1)$ 以下です。

- 構築は $O(HW)$ です。
- `get` は $O(1)$ です。
- 基数はプロセスごとに乱択し、すべてのインスタンスで同じものを使います。そのため、別々に作った格子の部分長方形どうしのハッシュも比べられます。基数はこの型のために別に取るので、[ローリングハッシュ](RollingHash.md) の文字列のハッシュとは一致しません。
- 格子の行の長さはそろえてください。空の格子では `height()` と `width()` は 0 です。

```cpp
std::vector<std::string> text = {"abcd", "efgh"};
std::vector<std::string> pat = {"bc", "fg"};
RollingHash2D rt(text), rp(pat);
const std::uint64_t h = rp.get(0, 2, 0, 2);
for (int x = 0; x + 2 <= 2; ++x)
  for (int y = 0; y + 2 <= 4; ++y)
    if (rt.get(x, x + 2, y, y + 2) == h) {
      // (x, y) に pat と同じ長方形がある
    }
```

AOJ ALDS1_14_C (Pattern Search) のように、格子の中から模様と同じ部分長方形を探すときに使います。同じ問題は [格子の模様の検索](../../../algo/count/string/grid_pattern_matching.md) の `find_grid_pattern` でも解けます。

## 中身

$h_i$ を `s[0, i)` のハッシュ、$p_i$ を基数の $i$ 乗として持つ [ローリングハッシュ](RollingHash.md) の式を行と列の 2 方向に延ばします。行 $x$ ごとに列方向の接頭ハッシュを作り、その行の接頭ハッシュを前の行の接頭ハッシュに行の基数を掛けて足します。格子の座標 $(x, y)$ の値は行の基数の $x$ 乗と列の基数の $y$ 乗の積の重みで足されます。部分長方形のハッシュは、2 次元の累積和と同じ包除で 4 つの項から $O(1)$ で求めます。

ハッシュの重みは部分長方形の中での行と列の位置で決まるので、長さの違う 2 つの部分長方形のハッシュを直接比べることはできません。同じ大きさなら、値が 0 の項があっても中身が同じときはハッシュが一致し、中身が違うときは上の確率でしか一致しません。

実装は自分で書きました。参考にした公開の実装は maspy の rolling_hash_2d、Nyaan の rolling-hash-2d、hitonanode の rolling_hash_2d で、コードは写していません。法と掛け算の式は [ローリングハッシュ](RollingHash.md) のヘッダのものを使っています。

乱択で、大きさ 12 までの格子 400 個について、すべての部分長方形のハッシュが中身の同じものどうしで一致し、中身の違うものどうしで一致しないことを確かめました。1 × 1 の部分長方形のハッシュが辺の値そのものになることも確かめました。
