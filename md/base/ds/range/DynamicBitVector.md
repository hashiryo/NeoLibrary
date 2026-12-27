---
title: 動的ビット列
documentation_of: ../../neo/base/ds/range/DynamicBitVector.hpp
---

ビットの列に位置を指定して挿入・削除・書き換えができ、先頭から $k$ 個の 1 の数を数えられる構造です。bit ごとに重みを持たせると、先頭から $k$ 個の重みの和も返します。

```cpp
namespace dynamic_bit_vector_internal {
template <class W = void> class DynamicBitVector;  // W は重みの型。void なら持たない
template <class F, class H> void build(int m, const F& bit, const H& weight);  // bit(i) と weight(i) から O(m) で組む
int size() const;
int rank1(int k) const;                    // [0, k) の 1 の数
Prefix prefix(int k) const;                // [0, k) の 1 の数 ones と重みの和 sum
Old access(int k) const;                   // 位置 k の bit、前にある 1 の数 ones、重み weight
int insert(int k, bool bit, W w);          // 位置 k に挿し、前にある 1 の数を返す
Old erase(int k);                          // 位置 k を消し、消したものを返す
Old replace(int k, bool bit, W w);         // 位置 k を書き換え、前のものを返す
}
```

[動的 wavelet matrix](DynamicWaveletMatrix.md) が各段の 0/1 の列を持つために使う内部の部品です。名前空間が `dynamic_bit_vector_internal` なので、ふつうは直接使いません。

## 中身

列を塊に切ります。重みなしは 256 bit まで、重みつきは 128 bit までです。塊は、語ごとの 1 の数の累積を 1 語に詰めて持ちます。塊を 32 個までの組にまとめ、bit の数と 1 の数を、組の前までと、組の中で塊の前までの累積で持ちます。

位置から塊を探すのは、累積の配列を AVX2 で比べて数えるだけです。挿したあとの更新は、後ろの欄に足すだけです。どちらも分岐しません。重みの和は組ごとと塊ごとに持ち (更新は 2 か所)、問い合わせのときに前の分を足します。

塊が埋まったら半分ずつに割り、組の中で 1 つずらして入れます。組も埋まっていたら、組を作り直します。塊の長さが容量の 1/4 を下回ったら、組の中の次の塊とまとめます。

列の長さを $n$、組の数を $g$ (重みなしで $n / 4000$、重みつきで $n / 2000$ ほど) とすると、1 回の操作は $g / 8$ 個のベクトルをなめる手間と、塊 1 つ分の手間です。$n = 65535$ なら組は 16 と 31 です。
