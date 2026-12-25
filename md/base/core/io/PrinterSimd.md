---
title: 整数の列をまとめて書く出力 (PrinterSimd)
documentation_of: ../../neo/base/core/io/PrinterSimd.hpp
---

整数や `ZMod` が何十万個も並んだ出力を、[Printer](./Printer.md) より速く書く道具です。使い方と書く文字は `Printer` と同じで、AVX2 を使います。読むときは [ScannerSimd](./ScannerSimd.md) を使ってください。

```cpp
PrinterSimd out;
std::vector<int> a;
std::vector<ZMod<998244353>> f;
out.print(a);                      // 空白で区切って 1 行に書く (まとめて書く)
out << f << '\n';                  // 同じ (まとめて書く)
out.print_lines(a);                // 1 行に 1 つずつ書く (まとめて書く)
for (int x : a) out << x << '\n';  // 1 個ずつ書く (Printer と同じ速さ)
```

## まとめて書く場面

要素が 32 bit か 64 bit の整数か、法を持つ整数の型 (`ZMod`、`RuntimeMod64`、`GF2p61m1`) の並びを、`out << v`、`out.print(v)`、`out.print_lines(v)` で書くときです。並びは `data()` と `size()` を持つもので、`std::vector`、`std::array`、`std::span` などがあります。`std::vector<std::vector<int>>` を `out.print_lines(rows)` で書くと、内側の 1 本ごとにまとめて書きます。

ほかの型の並び (`std::string`、`__int128`、浮動小数点数など) と、`out << x` で 1 個ずつ書くときは、`Printer` と同じ書き方です。

問い合わせの答えのように 1 個ずつできる値も、`vector` に溜めてから `out.print_lines(ans)` で書くと、まとめて書けます。

## 仕組み

256 個ずつ、次の順に書きます。

1. 負の数があれば、絶対値と符号に分ける。
2. 256 個のまとまりの中の値がすべて 2^32 未満なら 8 個ずつ、そうでなければ 8 桁ずつに切って 2 個ずつ、同時に数字に直す。割り算は、掛け算とシフトに直して計算する。
3. 1 個ごとに同じ幅の欄に、0 で埋めた数字を並べる。
4. 先頭の 0 の数だけずらして、出力の領域に続けて写す。区切りの文字も、このとき一緒に写す。

桁の数で分岐しないので、桁の数がばらばらな列でも遅くなりません。

## 速さ

手元 (M2、SIMDe) で 100 万個を書いた時間です (2026-12-23)。`Printer` の列は `out << x << ' '` を繰り返した値です。

| 出力 | `Printer` | `PrinterSimd` |
| --- | ---: | ---: |
| 10 億未満の `unsigned` | 6.8 ms | 5.1 ms |
| 桁の数がばらばらな `unsigned` | 13.5 ms | 4.9 ms |
| 絶対値が 10 億以下の `int` (負を含む) | 11.7 ms | 5.6 ms |
| 10^18 未満の `long long` | 12.7 ms | 11.0 ms |
| 64 bit の全体に散らばる `unsigned long long` | 22.6 ms | 10.9 ms |
| `ZMod<998244353>` | 7.1 ms | 5.1 ms |

## 使い分け

AVX2 の命令を使うので、判定サイトで有効になっていなければ `#pragma GCC target` で有効にしてください ([simd](../util/simd.md))。提出するコードの大きさは、`Printer` より約 6.5 KB 増えます。整数が数万個までの出力なら、差は 1 ms に届かないので `Printer` で足ります。
