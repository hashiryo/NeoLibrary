---
title: 重みつきの動的ビット列 (256 bit の塊と Fenwick)
documentation_of: ../../neo/base/ds/range/DynamicBitVectorSum.hpp
---

各 bit に重み `W` を持つビットの列です。位置を指定して bit と重みを挿入・削除でき、先頭から $k$ 個の 1 の数と、区間の 0 と 1 の重みの和を返せます。

```cpp
namespace dynamic_bit_vector_sum_internal {
template <class W> struct DynamicBitVectorSum;
int size() const;
int rank1(int k) const;
bool access(int k) const;
std::pair<bool, int> access_rank(int k) const;
W sum0(int l, int r) const;     // [l, r) の 0 の重みの和
W sum1(int l, int r) const;     // [l, r) の 1 の重みの和
W sum_all(int l, int r) const;  // [l, r) の重みの和
int insert_rank(int k, bool bit, W w);
EraseRes erase_rank(int k);     // EraseRes は bit、ones_before、weight
}
```

[重みつきの動的 wavelet matrix](DynamicWaveletMatrixSum.md) が各段の 0/1 の列を持つために使う内部の部品です。名前空間が `dynamic_bit_vector_sum_internal` なので、ふつうは直接使いません。

256 bit の塊を並べ、塊の列の上に Fenwick (bit の数、1 の数、0 と 1 の重みの和) を載せています。重みの配列をずらすのは `memmove` で、塊の中の部分和は分岐なしのマスク和で求めます。挿入と削除で bit が 64 bit の語の境目を越えるときは、越える重みを境目ごとに足し引きします。ここを落とすと和がずれます。

1 回の操作の計算量は [DynamicBitVector](DynamicBitVector.md) と同じです。
