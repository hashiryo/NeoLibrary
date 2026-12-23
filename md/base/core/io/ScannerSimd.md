---
title: 整数の列をまとめて読む入力 (ScannerSimd)
documentation_of: ../../neo/base/core/io/ScannerSimd.hpp
---

整数や `ZMod` が何十万個も並んだ入力を、[Scanner](./Scanner.md) より速く読む道具です。使い方と読む値は `Scanner` と同じで、AVX2 を使います。書くときは [PrinterSimd](./PrinterSimd.md) を使ってください。

```cpp
ScannerSimd in;
int n;
in >> n;
std::vector<int> a(n), b(n);
in >> a >> b;                        // まとめて読む
auto c = in.read_vec<long long>(n);  // まとめて読む
std::vector<ZMod<998244353>> f(n);
in >> f;                             // 整数でまとめて読んでから、剰余にする
std::vector<std::pair<int, int>> es(m);
in >> es;                            // 整数の列としてまとめて読んでから、組に分ける
for (auto& x : a) in >> x;           // 1 個ずつ読む (Scanner と同じ速さ)
```

## まとめて読む場面

要素が 32 bit か 64 bit の整数か、法を持つ整数の型 (`ZMod`、`RuntimeMod64`、`GF2p61m1`) の `std::vector` を、`in >> a` か `in.read_vec<T>(n)` で読むときです。`std::vector<std::vector<int>>` のような入れ子は、内側の 1 本ごとにまとめて読みます。`std::span` に読むときも同じです。

32 bit と 64 bit の整数だけの組の列も、まとめて読みます。`std::pair<int, int>`、`std::tuple<int, int, long long>`、`std::array<int, 3>` と、整数の座標を持つ `Point`、`Point3D`、`Segment` がこれに当たります。

ほかの型の `vector` (`std::string`、`__int128`、16 bit 以下の整数など) と、`in >> x` で 1 個ずつ読むときは、`Scanner` と同じ読み方です。

## 仕組み

届いた分の中で、次の順に読みます。

1. 64 文字ずつ、空白の位置を全部求める。
2. 隣り合う空白の位置の差から、各トークンの長さを求める。
3. トークンを 4 個か 8 個ずつ右詰めに並べ、同時に数に直す。

法を持つ整数の型は、整数で読んでから剰余にします。どの値も 0 以上で法より小さい間は、割り算をしません。

次の所は、`Scanner` の読み方で 1 個ずつ読みます。

- 数字、空白、先頭の `-` のほかの文字 (`+` や小数点など) がある所
- 24 文字 (法を持つ整数の型なら 18 文字) を超えるトークン (前に続く空白も数えます)
- 届いた分の終わりの近く

このような所が続くと、次にまとめて読もうとするまでの間隔を倍々に広げます。書式がずっと乱れた入力でも、かかる時間は `Scanner` とほとんど変わりません。

読み足しは `Scanner` に任せているので、まとめて読むために入力を余分に待つことはありません。対話の問題でも使えます。

## 速さ

手元 (M2、SIMDe) で 約 100 万個を読んだ時間です (2026-12-23)。

| 入力 | `Scanner` | `ScannerSimd` |
| --- | ---: | ---: |
| 10 億未満の `unsigned` | 13.8 ms | 5.3 ms |
| 1 から 50 万の `int` | 18.2 ms | 5.1 ms |
| 絶対値が 10 億以下の `int` (負を含む) | 13.3 ms | 7.3 ms |
| 10^18 未満の `long long` | 16.8 ms | 11.2 ms |
| `ZMod<998244353>` | 12.7 ms | 5.3 ms |
| 1 から 50 万の `int` の組 (50 万組) | 22.4 ms | 7.3 ms |

1 本が短い `vector` では差が小さくなります。`int` を 5 個ずつ読むと変わらず、20 個ずつで 1.8 倍、100 個ずつで 3 倍の速さでした。

## 使い分け

AVX2 の命令を使うので、判定サイトで有効になっていなければ `#pragma GCC target` で有効にしてください ([simd](../util/simd.md))。提出するコードの大きさは、`Scanner` より約 11.3 KB 増えます。整数が数万個までの入力なら、差は 1 ms に届かないので `Scanner` で足ります。
