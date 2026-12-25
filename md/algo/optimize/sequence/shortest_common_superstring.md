---
title: 最短共通超文字列
documentation_of: ../../neo/algo/optimize/sequence/shortest_common_superstring.hpp
---

文字列の列 `ss` をすべて部分文字列として含む最短の文字列 (最短共通超文字列、SCS) の長さを返します。文字列そのものは返しません。

```cpp
template <class Strings> int shortest_common_superstring(const Strings& ss);
```

`ss` は `std::vector<std::string>` や `std::vector<std::string_view>` のような、要素が文字列の列です。空の文字列は無視し、`ss` が空か空の文字列だけなら 0 を返します。文字は char の列として扱い、種類の数に上限は置きません。

前処理として、同じ文字列の重複と、ほかの文字列の部分文字列になっている文字列を落とします。どちらもあってもなくても答えは変わらないので、落としてから数えます。前処理のあとの本数が 20 を超える入力と、全長が `INT_MAX` を超える入力は `assert` で止まります。

## 中身

残った $k$ 本について、a の接尾辞で b の接頭辞にもなる最長の長さ (重なり) を、[接頭辞関数](../../../base/ds/string/prefix_function.md) の KMP で求めます。順序を 1 つ決めると、その順につないだ文字列の長さは、全長から隣り合う重なりの和を引いたものになります。重なりの和が最大になる順序をビット DP で求めます。状態は、最後に置いた文字列と、使った文字列の集合の組です。最後に置いた文字列のビットは集合に必ず立っているので、その 1 ビットを詰めて表に保存します。

時間は前処理が $O(N S)$、DP が $O(k^2 2^k)$ です。N は入力の本数、S は全長で、$k$ は前処理のあとの本数です。作業領域は $O(S + k 2^k + N^2)$ で、DP の表は $k = 20$ のとき $20 \times 2^{19}$ 個の int (約 42 MB) です。AtCoder ABC343 G などで、$N \le 20$、全長 $2 \times 10^5$ 以下の制約に使えます。

sirkit-cpp-library の `String/Shortest_Common_Superstring.cpp` (CC0-1.0) のアルゴリズムを、NeoLibrary の [prefix_function](../../../base/ds/string/prefix_function.md) を使って書き直しました。sirkit の版は同梱の接頭辞関数を持ち、文字列そのものを作って返しますが、このヘッダは NeoLibrary の接頭辞関数を読み、長さだけを返します。

## 測った値

AtCoder ABC343 G で、27 ケースの最大が手元 (M2、pj run --env local) で 264 ms、合計が 2468 ms でした (入出力を含む値)。写しは最大 297 ms、合計 2853 ms でした。写しと同じくビット DP を使うので、速さはほぼ並びます。
