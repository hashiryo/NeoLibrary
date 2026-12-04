---
title: 出力 (Printer)
documentation_of: ../../neo/base/core/io/Printer.hpp
---

文字列に溜めてから `fwrite` で流す、速い出力の道具です。

```cpp
Printer out;
out << n << ' ' << m << '\n';   // 文字列、char、整数、浮動小数点数などを書ける
out.print(a, b, c);             // a b c と空白で区切って、最後に改行する
out.flush();                    // 溜めた分を流して fflush する
```

`Printer` は破棄のときに `flush()` します。`main` から `return` する形なら、最後の `flush()` は要りません。

## 書ける型

- 整数は 64 bit までと `__int128` です。符号つきは `-` を付けます。
- `char` はその文字を、`const char*` と `std::string` と `std::string_view` は文字列を書きます。
- `bool` は `1` と `0` を書きます。
- 浮動小数点数は `float`、`double`、`long double` を書きます。
- 法を持つ整数の型は `val()` を書きます。`ZMod` がそのまま使えます。
- `void write(std::string&) const` を持つ型は `write` に書かせます。`BigInt`、`BinaryBigInt`、`Rational`、`DyadicRational` がこれに当たります。

```cpp
Printer out;
out << BigInt(123) << ' ' << ZMod<998244353>(1000000000) << '\n';  // 123 1755647
```

## 浮動小数点数の桁

浮動小数点数は、その型で読み直して同じ値に戻る最短の桁数の `%g` で書きます。`double` なら 17 桁まで、`float` なら 9 桁まで、`long double` なら 21 桁まで試し、読み直して同じ値になる最初の桁数を使います。

```cpp
out << 0.1;          // 0.1
out << 1.0 / 3.0;    // 0.3333333333333333
out << 1e15;         // 1e+15
out << 1.5;          // 1.5
```

大きい数と小さい数は指数の形になります。小数の桁数を決めて書く問題は、`printf` を使ってください。この形は 1 つの値について最大 17 回 `snprintf` と `strtod` を呼ぶので、浮動小数点数を大量に書くと遅くなります。

## 溜め方と流し方

書いた分は `std::string` に溜め、64 KiB を超えるたびに `fwrite` で流します。`flush()` は溜めた分を流したあと `fflush(stdout)` までします。

`exit()` で終えると `Printer` の破棄が走らず、溜めた分が残りません。`exit()` を呼ぶ前に `flush()` を呼んでください。

```cpp
Printer out;
out << ans << '\n';
out.flush();
exit(0);
```

`printf` や `std::cout` と混ぜると、順序が入れ替わります。`Printer` を使うときは、ほかの出力の道具を使わないでください。

## 計算量

整数 1 つの書きは、その桁数に比例します。浮動小数点数 1 つの書きは、上の桁数の決め方で最大 17 回の `snprintf` と `strtod` です。
