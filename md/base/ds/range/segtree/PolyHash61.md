---
title: 多項式ハッシュ (monoid::PolyHash61)
documentation_of: ../../../neo/base/ds/range/segtree/PolyHash61.hpp
---

連結した列の多項式ハッシュのモノイド `monoid::PolyHash61` です。値は前向きのハッシュ $h$、後ろ向きのハッシュ $h_r$、基数の長さ乗 $p$ を持ちます。法は $2^{61} - 1$ で、基数は [RollingHash](../../string/RollingHash) と同じプロセスごとの乱択の値です。[SegmentTree](../SegmentTree) に載せると、1 文字を書き換えながら部分列のハッシュと回文を $O(\log n)$ で見られます。

```cpp
struct T { std::uint64_t h, hr, p; };  // 前向き、後ろ向き、基数の長さ乗 (== を持つ)
static constexpr std::uint64_t MOD;    // 2^61 - 1
static T ti();                         // {0, 0, 1}
static T op(T a, T b);                 // (h1 p2 + h2, hr2 p1 + hr1, p1 p2)
static T single(std::uint64_t v);      // 1 項 (v を 2^61 - 1 で割った余り)
static T from_char(char c);            // 1 項 (文字を unsigned char の値として)

SegmentTree<monoid::PolyHash61> seg(n, [&](int i) { return monoid::PolyHash61::from_char(s[i]); });
seg.set(i, monoid::PolyHash61::from_char('a'));
auto v = seg.prod(l, r);
v.h;   // s[l, r) の前向きのハッシュ
v.hr;  // s[l, r) を逆から読んだハッシュ
v.p;   // 基数の r - l 乗
```

`prod(l, r)` の `h` は、同じ列を `RollingHash` に渡した `get(l, r)` の値と一致します。`hr` は区間を逆順にした列のハッシュで、`RollingHash::hash` に逆順の列を渡した値と一致します。基数がすべてのインスタンスで同じなので、木の値と、別に作った `RollingHash` の値や `hash(t)` を比べられます。

- `op` は掛け算 3 回です。`h1 p2 + h2`、`hr2 p1 + hr1`、`p1 p2` を、法 $2^{61} - 1$ の掛け算と足し算で計算します。法の計算 (`MOD`、`mul`、`add`) はこのヘッダに持ち、基数だけ `RollingHash::base()` から借ります。
- 1 点の書き換えと `prod` は $O(\log n)$ です。値が 24 byte なので、SegmentTree は二分木の汎用の形で受けます。
- 部分列が等しいかは、同じ長さの区間の `h` と `p` を比べます。`p` が同じなら長さも同じです。
- 値の型 `T` は `==` を持つので、[PackedSequence](../../seq/PackedSequence.md) の `equal`、`compare` にそのまま載せられます。
- 区間 `s[l, r)` が回文かは、長さを $\ell = r - l$、$k = \lfloor \ell / 2 \rfloor$ として、`s[l, l + k)` の `h` と `s[r - k, r)` の `hr` を比べます。$O(\log n)$ です。

```cpp
// [l, r) が回文か (空と 1 文字はいつも真)
const int k = (r - l) / 2;
bool palindrome = seg.prod(l, l + k).h == seg.prod(r - k, r).hr;
```

`RollingHash` と同じく、値が 0 の項が先頭にあってもハッシュは変わりません。長さの違う列を比べるときは長さ (`p`) も比べてください。

## 葉に文字を詰める列の木に載せる (`PolyHash61Char`)

[PackedSequence](../../seq/PackedSequence.md) は、`M` が型 `E` を持つと葉に `E` を、節に `T` を置きます。値の型 `T` を要素の型にすると 1 文字 24 byte になりますが、`PolyHash61Char` を載せると葉は文字 (1 byte) で済みます。

```cpp
struct PolyHash61Char {
 using T = PolyHash61::T;  // 節と葉が持つ積
 using E = char;           // 葉の要素
 static constexpr T ti();
 static T op(T a, T b);
 static T from_char(char c);
 static T from_range(const char* p, int n);  // 葉の要素の並びから積を作る
 // 葉の表 (LEAF_K = 8 文字ごとのハッシュ)
 static constexpr int LEAF_K = 8;
 template <int CAP> struct LeafAux;
 template <int CAP> static T build_leaf(const char* p, int n, LeafAux<CAP>& aux);
 template <int CAP> static T leaf_prod(const char* p, const LeafAux<CAP>& aux, int n, int l, int r);
 template <int CAP> static T glue_leaf(const char* a, int na, const LeafAux<CAP>& aa, const char* b, int nb, const LeafAux<CAP>& ab, LeafAux<CAP>& out);
 template <int CAP> static std::pair<T, T> split_leaf(const char* p, int n, const LeafAux<CAP>& from, int k, LeafAux<CAP>& lo, LeafAux<CAP>& hi);
 template <int CAP> static T take_leaf(const char* p, int n, const LeafAux<CAP>& from, int k, LeafAux<CAP>& out);
};

using P = PackedSequence<monoid::PolyHash61Char, true, 32>;  // 葉に 32 文字まで
P s(str.begin(), str.end());
s.lcp(a, b, c, d);
```

`from_range` は要素の並び 1 つぶんの積を 1 回で作ります。`h` は前から、`hr` は後ろから (添字の小さい方ほど基数の大きい乗)、`p` は基数の長さ乗です。

`PolyHash61Char` は葉の表も持ちます。葉に 8 文字 (LEAF_K) ごとの、先頭からのハッシュ `hf` と、末尾から読んだハッシュ `hb` を置き、葉の `[l, r)` の積を

- `h(l, r) = hf(r) - hf(l) B^(r-l)`
- `hr(l, r) = hb(n-l) - hb(n-r) B^(r-l)`

で作ります。`hf` と `hb` は一番近い区切りから端数だけ畳めばよいので、葉の一部の積が O(8) で済みます。表を作るときは `hf` と `hb` の 2 本の列を 1 つのループで交互に伸ばし、2 つの葉をつなぐときは区切りごとに掛け算 1 回で作り直します。

葉を 2 つに割るとき (`split_leaf`) と、先頭の k 個だけを残すとき (`take_leaf`) は、親の表を写せる所は写します。左の葉の `hf` は親の `hf` がそのまま使え、右の葉の `hb` も親の `hb` がそのまま使えます。残りの `hb` (左) と `hf` (右) だけを畳むので、`build_leaf` を 2 回呼ぶときの掛け算が半分で済みます。

表があるぶん葉は大きくなり、1 文字あたりの置き場は D = 8 で 17 byte ほど、D = 32 で 8.75 byte ほどです (表が無ければ 11 byte と 4.25 byte)。それでも D = 32 なら、表の無い D = 8 より記憶が少なくなります。procon-judge の self/string/rope-compare (12 ケース、手元の Apple M2 Max、ケースごとに交互に 3 回ずつの最小、algo の合計と最大) では、D = 32 と表の提出 (lib-neo-char-table) が 2614 ms と 396 ms (最大 RSS 126 MB)、D = 8 の提出が 2535 ms と 367 ms (135 MB) です。速さは D = 8 がわずかに上で、記憶は D = 32 が少ないです。

## 前向きと後ろ向きを 1 つの型にした理由

回文の判定には前向きと後ろ向きの両方が要ります。1 つの型にまとめると、木が 1 本で済み、区間の値を 1 回の `prod` で取れます。2 つの型 (前向きだけのモノイドを 2 本の木に載せる) にすると、`op` は 1 本あたり掛け算 2 回になりますが、木が 2 本になり、書き換えも 2 回になります。ここでは 1 つの型にまとめました。前向きだけを使う問題でも `op` の掛け算が 3 回になる代わりに、木は 1 本で済みます。

## ABC331 F での測り

procon-judge の atcoder-abc331-f (Palindrome Query、$N \le 10^6$、$Q \le 10^5$) で、このモノイドを載せた SegmentTree の提出 (lib-neo.cpp) を測りました。手元 (Apple M2 Max、Apple clang) の 26 ケースはすべて AC で、最大 549 ms、記憶 53 MB でした。測ったのは、$N = 10^6$ の木の構築と、$10^5$ 個のクエリです。
