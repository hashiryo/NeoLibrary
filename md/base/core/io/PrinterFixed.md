---
title: 桁数が決まった整数を固定の幅で書く出力 (PrinterFixed)
documentation_of: ../../neo/base/core/io/PrinterFixed.hpp
---

桁数が決まっている整数を、桁数を決め打ちで書く [Printer](./Printer.md) です。`Printer` を継承しているので、`out << x` や `out.print(...)` もそのまま使えます。値の桁数は呼ぶ側が確かめます。

```cpp
class PrinterFixed : public Printer {
 public:
  template <int Digits> PrinterFixed& put_fixed(unsigned long long x, char sep = ' ');
  template <int Digits> PrinterFixed& put_consecutive(unsigned long long first, std::size_t count, char sep = ' ');
};
```

`put_fixed<Digits>(x, sep)` は、`Digits` 桁の整数 `x` を `Digits` 桁で書いて、`sep` を続けます。`x` が $10^{Digits - 1} \le x < 10^{Digits}$ を満たすことは呼ぶ側が確かめます。`Digits` は 1 から 20 です。

`put_consecutive<Digits>(first, count, sep)` は、`first` から `count` 個の連続した整数を、どれも `Digits` 桁として同じ幅で書きます。`Digits` が 4 から 7 で、先頭が 1000 の倍数のときは、1000 個のまとまりを表から写します。下 3 桁が 000 から 999 まで並ぶことと、先頭の `Digits - 3` 桁が 1000 個とも同じことを使います。

## 仕組み

`put_fixed` は、0 以上 10^4 未満の整数を 4 桁にした表 (`DIGITS4`) を引き、4 文字ずつ写して数字を作ります。桁の数を数えたり、値ごとに区切りを足したりしません。`Digits` が 9 のときは上の 1 桁と下 8 桁に、10 以上のときは上の `Digits - 8` 桁と下 8 桁に分けて書きます。

`put_consecutive` の 1000 個のまとまりは、下 3 桁だけを入れた表 (`SUFFIX_TILE`) と、先頭の桁と区切りを 8 文字の塊ごとに重ねる印を `OR` で重ねます。1000 個のまとまりを 8 文字ずつ写す形は、reinsirk さんの提出 421269 (sirkit-cpp-library、CC0-1.0) の出力のやり方をまねました。

## 使い方

桁数ごとに値の並ぶ出力で、[Printer](./Printer.md) や [PrinterSimd](./PrinterSimd.md) の `print` より速いです。procon-judge の `yosupo-enumerate-quotients` の提出 (`lib-neo-width.cpp`) では、値の帯を桁数ごとに分け、大きい値は `put_fixed`、連続する小さい値は `put_consecutive` で書いています。

```cpp
PrinterFixed out;
out << count << '\n';
for (unsigned long long x = 10000; x < 100000; ++x) out.put_fixed<5>(x, ' ');
out.put_consecutive<6>(100000, 900000, ' ');
out << '\n';
```
