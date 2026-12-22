---
title: 入力 (Scanner)
documentation_of: ../../neo/base/core/io/Scanner.hpp
---

`fd` から来ている分だけを `read(2)` で読み足す、速い入力の道具です。入力を最初に全部読む形ではないので、対話の問題でも、届いた分だけで読めます。

```cpp
Scanner in;               // 標準入力 (fd 0)
Scanner in(0, 1024);      // 最初の領域の大きさを 1024 byte にする (試すとき用。足りなければ倍々に広げる)
```

## 読み方

読み方は 3 つあります。どれも読む型は、整数、`char`、`std::string`、浮動小数点数、`static T read(std::string_view)` を持つ型、`in` から `>>` で読む `static T read(In&)` を持つ型、法を持つ整数の型です。型の側に `read` があればそれを先に使い、無いときだけ整数や法を持つ整数の決まりに落ちます。

```cpp
Scanner in;
int n, m;
in >> n >> m;                  // 左から順に読む
std::vector<int> a(n);
in >> a;                       // 大きさを決めた vector は、要素を a[0] から順に読む

int x = in.read();             // 型を省く形。int として読む
auto [u, v] = in.read<int, long long>();  // tuple を返し、u、v の順に読む
auto b = in.read_vec<long long>(n);       // n 個読んで vector で返す
```

`in.read()` は「読み込み待ちの値」を返し、`int x = in.read();` のように受けた型として読みます。変換は `&&` 付きの `operator T()` なので、`auto x = in.read();` と受けた `x` は lvalue になり、そのあと使おうとすると組めません。読む時点を書き手に見せるための決まりです。

`std::vector` を `>>` に渡すと、大きさを決めた分だけ要素を順に読みます。`std::vector<std::vector<int>>` のような入れ子は、内側の大きさを先に決めておく必要があります。

## 読む順が決まっていない場面

関数の引数に `read()` を 2 つ並べると、どちらを先に読むかは決まっていません。`f(in.read(), in.read());` は `u` と `v` が入れ替わりうるので、2 つ以上読むときは `>>` か `read<T1, T2>()` を使ってください。`>>` と `read<T1, T2>()` は左から順に読みます。

## read() が組めない場面

型を省く `read()` は、受け先の型が決まる場所でしか使えません。

- `auto x = in.read();` は組めますが、`x` をそのあと使うと組めません。
- 型を推論する関数は、`Reader` のまま推論します。`std::make_pair(in.read(), in.read())` は `std::pair<Reader, Reader>` になり、使うときに組めません。
- クラスの型の括弧と波括弧の初期化は、その型への変換が選ばれるとは限りません。`std::vector<int> v(in.read());` は大きさのコンストラクタと取り違え、`Scanner` が読めない型として組めません。`BigInt` など `read` を持つ型は `BigInt x(in.read());` でも組めますが、迷ったら `BigInt x = in.read();` と書いてください。

## 型ごとの読み方

- 符号つきと符号なしの整数は、64 bit までと `__int128` を読みます。符号 (`+` と `-`) を受け、最初の数字でない文字で止まります。桁が型の幅を超えた分は切り捨てます。符号なしの型に `-` を渡すと、2 の補数として読みます。
- `char` は、空白でない次の 1 文字です。トークンの残りは読みません。
- `bool` は整数として読み、0 以外を `true` にします。
- `std::string` はトークン全体です。
- 浮動小数点数は `float`、`double`、`long double` を読みます。
- `static T read(std::string_view)` を持つ型は、トークンをそのまま `T::read` に渡します。`BigInt`、`BinaryBigInt`、`Rational`、`DyadicRational`、`ZMod`、`GF2p64` がこれに当たります。トークンは領域を指す `std::string_view` なので写しません。`T::read` はトークンを保持しないでください。
- `in` から `>>` で読む `static T read(In&)` を持つ型は、`Scanner` 自身を `In` として渡します。幾何の `Point`、`Line`、`Segment`、`Circle` がこれに当たり、座標を 1 つずつ読みます。この形は `In` に `>>` があるかを型の側で制約しているので、上のトークン 1 つの `read(std::string_view)` とは取り違えません。
- 法を持つ整数の型は、符号と 10 進の桁を、桁ごとに法で畳みながら読みます。`static mod()` と `val()` を持ち、`read` を持たない型がこれに当たります。`ZMod` は `read` を持つようになったので、この決まりではなく `ZMod::read` で読みます (読む値は同じです)。この決まりは、ほかの型のために残しています。

```cpp
Scanner in;
ZMod<998244353> a = in.read();  // ZMod::read で読む
ZMod<0> b = in.read();          // 法は set_mod で先に決めておく
Point<long long> p = in.read(); // x y の順に読む
```

## 読み込みの仕組み

領域は最初 `buffer_size` (既定は 64 KiB) を取り、トークンが収まらなければ倍々に広げます。読み足しは `read(2)` で、来ている分だけを足します。端末やパイプで次のトークンがまだ届いていないときは、届くまで待ちます。バッファの大きさが埋まるまで待つ形ではないので、対話の問題で止まりません。

空白は空白、`\t`、`\n`、`\r` です。CRLF の入力もそのまま読めます。

入力の終わりを過ぎて読もうとしたときと、整数か浮動小数点数のトークンが読めないときは、`stderr` に 1 行出して `exit(1)` します。0 を返して読み進めると、入力の不備が答えの誤りになって見えなくなるためです。

`Scanner` は `fd` から直接読むので、`scanf` や `std::cin` と混ぜてはいけません。stdio のバッファと食い違います。同じ `fd` に 2 つ以上の `Scanner` を作ってもいけません。

`read(2)` の所だけ `#ifdef` で切り替えていて、Windows では `_read` を使います。Windows での動作は確かめていません。

## 対話の問題

対話の問題では、読む前に `Printer::flush()` を呼んでください。書いた分が相手に届かないと、相手は答えを返しません。`Printer` の破棄でも流れますが、読む前に流す必要があります。

```cpp
Scanner in;
Printer out;
int n = in.read();
out << n << '\n';
out.flush();       // 読む前に流す
int m = in.read();
```

## 計算量

1 つのトークンの読みは、その長さに比例します。領域の拡大は倍々なので、全体では読んだ文字数に比例します。トークンは写さないので、長い数でも写しの分はかかりません。
