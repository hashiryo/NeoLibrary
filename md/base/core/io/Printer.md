---
title: 出力 (Printer)
documentation_of: ../../neo/base/core/io/Printer.hpp
---

64 KiB の領域に溜めてから `fwrite` で流す、速い出力の道具です。

```cpp
Printer out;
out << n << ' ' << m << '\n';   // 文字列、char、整数、浮動小数点数などを書ける
out.print(a, b, c);             // a b c と空白で区切って、最後に改行する
out.print(v);                   // vector は、要素を空白で区切って 1 行に書く
out.print_lines(v);             // 要素を 1 行に 1 つずつ書く
out.print_lines(es);            // 組の vector なら、1 行に 1 組ずつ、成分を空白で区切って書く
out.flush();                    // 溜めた分を流して fflush する
```

整数や `ZMod` が何十万個も並んだ出力では、使い方が同じで、並びをまとめて書く [PrinterSimd](./PrinterSimd.md) のほうが速いです。

`Printer` は破棄のときに `flush()` します。`main` から `return` する形なら、最後の `flush()` は要りません。

## 書ける型

- 整数は 64 bit までと `__int128` です。符号つきは `-` を付けます。
- `char` はその文字を、`const char*` と `std::string` と `std::string_view` は文字列を書きます。
- `bool` は `1` と `0` を書きます。
- 浮動小数点数は `float`、`double`、`long double` を書きます。
- `void write(std::string&) const` を持つ型は `write` に書かせます。`BigInt`、`BinaryBigInt`、`Rational`、`DyadicRational`、`GF2p64` がこれに当たります。
- `out` に `<<` で書く `template <class Out> void write(Out&) const` を持つ型は、`Printer` 自身を `Out` として渡します。幾何の `Point`、`Line`、`Segment`、`Circle` がこれに当たります。この形は `Out` に `<<` があるかを型の側で制約しているので、上の `write(std::string&)` とは取り違えません。
- 法を持つ整数の型 (`static mod()` と、整数を返す `val()` を持つ型) は、`val()` を整数として書きます。`write` を持っていても使いません (書く文字は同じです)。`ZMod`、`RuntimeMod64`、`GF2p61m1` がこれに当たります。
- `std::pair` と `std::tuple` は、成分を空白で区切って書きます。
- `data()` と `size()` を持つ並び (`std::vector`、`std::array`、`std::span` など) は、要素を空白で区切って書きます。最後の要素のあとには何も書きません。入れ子の `vector` を 1 行に 1 本ずつ書くときは、`out.print_lines(rows)` を使ってください。

```cpp
Printer out;
out << BigInt(123) << ' ' << ZMod<998244353>(1000000000) << '\n';  // 123 1755647
out << Point<double>{1.5, -2} << '\n';                             // 1.5 -2
```

## 浮動小数点数の桁

既定では、その型で読み直して同じ値に戻る最短の桁数の `%g` で書きます。`out.shortest()` でこの形に戻せます。

```cpp
out << 0.1;          // 0.1
out << 1.0 / 3.0;    // 0.3333333333333333
out << 1e15;         // 1e+15
out << 1.5;          // 1.5
```

小数の桁数を決めて書くときは `out.fixed(k)` を呼びます。以後の浮動小数点数を、小数 `k` 桁の固定の形で書きます (`k >= 0`)。丸めは `printf("%.*f")` と同じです。

```cpp
out.fixed(3) << 0.5 << ' ' << -0.0 << ' ' << 1e18 << '\n';  // 0.500 -0.000 1000000000000000000.000
out << 1.0 / 3.0 << '\n';                                   // 0.333
out.shortest() << 1.0 / 3.0 << '\n';                        // 0.3333333333333333
```

`fixed(k)` と `shortest()` はメンバです。`std::fixed` のような自由関数にすると `using namespace std` の提出と名前がぶつかるためです。`Printer` 1 つに対して 1 つの設定を持ち、`shortest()` が既定です。

`std::to_chars` が浮動小数点数を受ける処理系 (`__cpp_lib_to_chars >= 201611L`。libstdc++ にはあります) では、固定の形も最短の形も `std::to_chars` で書きます。受けない処理系では、固定の形を `snprintf("%.*f")` で、最短の形を今までの 1〜17 桁の `%g` の探索で書きます。`long double` は `std::to_chars` の対応が処理系によって違うので、どちらの形も `snprintf` の `%Lf` と `%Lg` で書きます。

## 溜め方と流し方

書いた分は 64 KiB の領域に溜め、いっぱいになるたびに `fwrite` で流します。32 KiB を超える文字列は、溜めた分を流してからそのまま `fwrite` します。`flush()` は溜めた分を流したあと `fflush(stdout)` までします。

64 bit までの整数は、桁の数を先に求め、領域に下の桁から 2 桁ずつ表を引いて書きます。`__int128` は 10^19 で割った商と余りに分け、下の 19 桁を 8 桁ずつ書き、商は同じ書き方を続けます。10^19 で割る所は、128 bit の割り算の呼び出し (`__udivti3`) を使わず、10^19 の逆数を掛けて商を求めます。`write(std::string&)` を持つ型は、別の文字列に書かせてから領域に写します。手元 (M2) では、整数 52 万個を空白で区切って書くのが 18 ms から 6.6 ms になりました (2026-12-23。前は `std::string` に溜め、整数を一度逆順に書いてから写していました)。

`exit()` で終えると `Printer` の破棄が走らず、溜めた分が残りません。`exit()` を呼ぶ前に `flush()` を呼んでください。

```cpp
Printer out;
out << ans << '\n';
out.flush();
exit(0);
```

`printf` や `std::cout` と混ぜると、順序が入れ替わります。`Printer` を使うときは、ほかの出力の道具を使わないでください。

## 計算量

整数 1 つの書きは、その桁数に比例します。浮動小数点数 1 つの書きは、固定の形なら `std::to_chars` か `snprintf` 1 回で、最短の形なら `std::to_chars` 1 回か、`snprintf` と `strtod` を最大 17 回です。
