---
title: 素朴な畳み込み
documentation_of: ../../neo/base/core/convolve/naive.hpp
---

2 つの列の畳み込み $c_k = \sum_{i+j=k} a_i b_j$ を、素朴な $O(nm)$ で求めます。

```cpp
template <class T> std::vector<T> convolve_naive(const std::vector<T>& a, const std::vector<T>& b);
```

`T` は足し算と掛け算を持つ型で、`ZMod` (法は定数でも実行時の値でもかまいません) なら AVX2 の核で求めます。どちらかが空なら空を返します。FFT を使わないので法の形を問わず、短い側が数千までの大きさで使う想定です。多項式の族のほかのヘッダ (`linear_recurrence`、`poly_roots` など) も、同じ核を使います。

## 中身

`ZMod` は値を $M$ 未満の u32 に直してから掛けます。出力 32 個ずつの塊ごとに $a_i$ を 8 レーンに配り、$b$ の 32 個との積を u64 の 8 本のレジスタにためます。$b$ は 8 個ずつ読み、偶数番目と奇数番目を `_mm256_mul_epu32` で別のレジスタに足します。積は $M^2 < 2^{60}$ なので、8 回足すたびに $2^{32}$ の位を $2^{32} \bmod M$ 倍して下の位へ畳みます。畳んだ値は $2^{62}$ 未満なので、u64 から溢れません。$b$ の前後には 32 個の 0 を置き、塊の端で添字を調べません。短い側が 16 以下なら、`conv` と `conv_range` は出力を 1 つずつ u64 の和で求めるスカラーの道を通ります ($16 M^2 < 2^{64}$)。

`convolve_naive` の `ZMod` の道は、入力を 1 回ずつ $M$ 未満に直して作業の配列に置き、答えの列に直に書きます。答えの列のほかに写しの vector を作らないので、長さが小さく呼び出しの回数が多いときも、写しの手間が呼び出しごとにかかりません。短い側が 16 以下のときは、出力 32 個ずつの塊で $a_i$ を配って 32 個の u64 にためてから畳みます。1 つの出力の項は 16 個以下なので、足しても u64 から溢れません。塊ごとの和は互いに独立なので、コンパイラがこの道もベクトル化できます。

procon-judge の self-poly-convolution (長さ 1〜8192 の 17 ケース) で、Xeon 6973P-C の x64-gcc の algo 最大は、直す前の版が 67.5 ms、行ごとに u64 にためる素朴な参照実装 (gcc がベクトル化する) が 55.7 ms、`simd.hpp` が 39.1 ms でした (run 48891508131)。手元 (Apple M2 Max、`nice -n 19`、load average 7〜8) の全ケースの最大は、直す前の版が 83.8 ms、新しい版が 46.1 ms、参照実装が 49.7 ms、`simd.hpp` が 36.0 ms です。手元では、長さ 1〜16 のケースが 19〜45% 速く、片方だけ長い 1×65536 と 16×16384 が 5 割ほど速く、長さ 32 以上のケースは同じか、写しが減った分だけ少し速くなりました。

## 核として使う

`Naive` は、同じ核を [畳み込みの共通の口](./convolve.md) に渡すための構造体です。積の一部の範囲だけを求められます。

```cpp
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/naive.hpp"
std::vector<ZMod<998244353>> c= convolve<Naive>(a, b);                // convolve_naive(a, b) と同じ
std::vector<ZMod<998244353>> d= convolve_range<Naive>(a, b, lo, hi);  // lo 次から hi - 1 次
```

`ZMod` でない型は、足し算と掛け算を持ち、`K()` が 0 であれば、二重ループで求めます。`Naive` は既定の核にならないので、`<Naive>` を書いて選びます。
