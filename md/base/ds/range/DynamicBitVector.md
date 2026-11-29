---
title: 動的ビット列 (256 bit の塊と Fenwick)
documentation_of: ../../neo/base/ds/range/DynamicBitVector.hpp
---

ビットの列に位置を指定して挿入・削除ができ、先頭から $k$ 個の 1 の数を数えられる構造です。256 bit の塊を並べ、塊の列の上に Fenwick (塊ごとの bit の数と 1 の数) を載せています。

```cpp
namespace dynamic_bit_vector_internal {
struct DynamicBitVector;
int size() const;
int rank1(int k) const;                         // [0, k) の 1 の数
bool access(int k) const;                       // 位置 k の bit
std::pair<bool, int> access_rank(int k) const;  // 位置 k の bit と [0, k) の 1 の数
int insert_rank(int k, bool bit);               // 位置 k に挿し、挿入前の [0, k) の 1 の数を返す
std::pair<bool, int> erase_rank(int k);         // 位置 k を消し、消した bit と消す前の [0, k) の 1 の数を返す
}
```

[動的 wavelet matrix](DynamicWaveletMatrix.md) が各段の 0/1 の列を持つために使う内部の部品です。名前空間が `dynamic_bit_vector_internal` なので、ふつうは直接使いません。

挿入は $0 \le k \le n$、削除と問い合わせは $0 \le k < n$ の位置で使います。塊が満杯 (256 bit) になると 128 bit ずつに割り、空になると外します。64 bit の語の境目を越える bit は、塊の中の語の境目の累積を持たないので、Fenwick の下りで塊を探してから塊の中で数えます。

塊の数を $m$ とすると、1 回の操作は $O(\log m)$ です。塊が割れるときと外れるときは Fenwick を作り直すので $O(m)$ かかりますが、割れは 128 回の挿入に 1 回なので、ならした費用は小さいです。

二分木の BBST で持つより浅く、procon-judge の self-dwm-insert-kth などで速く動いています。
