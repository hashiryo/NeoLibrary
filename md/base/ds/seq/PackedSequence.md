---
title: 葉に要素を詰めた列の木 (永続も選べる)
documentation_of: ../../../neo/base/ds/seq/PackedSequence.hpp
---

要素を葉にまとめて詰めた列の木です。切り貼り、区間の積、1 点の書き換え、先頭の切り捨てを扱い、永続にすると版の写しが $O(1)$ になります。構造体 `M` は [SegmentTree](SegmentTree.md) と同じ決まりで渡します。

- モノイド: `using T`、`static T ti()`、`static T op(T a, T b)`
- `M` が型 `E` を持つとき: 葉の要素の型が `E` になり、`static T from_range(const E*, int)` も要ります (下の「葉の要素の型と積の型を分ける」)。

`M` の代わりに `char` などの型を渡すと、値を並べるだけの列になります。`D` は葉の大きさの目安です。葉は `2D` 個まで入り、木が 2 つ以上の葉を持つとき、両端を除く葉は `D` 個以上を持ちます。`D` を 0 にすると、要素が 64 byte ほど詰まるように決めます (`char` なら 32)。

```cpp
template <class M, bool PERSIST = false, int D = 0> class PackedSequence;
PackedSequence();
explicit PackedSequence(int n, const E& v = E());
PackedSequence(const std::vector<E>& v);
template <class It> PackedSequence(It bg, It ed);
static void reserve(std::size_t nodes, std::size_t leaves);  // 節と葉の置き場を先に取る
int size() const;
bool empty() const;
void clear();
std::pair<PackedSequence, PackedSequence> split(int k) const;                         // 先頭の k 個と残り
std::tuple<PackedSequence, PackedSequence, PackedSequence> split3(int a, int b) const;  // [0, a)、[a, b)、[b, n)
void truncate(int k);  // 先頭の k 個だけ残す (k が大きさ以上なら何もしない)
PackedSequence operator+(const PackedSequence& rhs) const;
PackedSequence& operator+=(const PackedSequence& rhs);
void insert(int k, const E& v);
E erase(int k);
void push_back(const E& v);
void push_front(const E& v);
E pop_back();
E pop_front();
E get(int k) const;
E operator[](int k) const;
void set(int k, const E& v);
void mul(int k, const T& v);  // k 番目を op(今の値, v) にする (モノイドがあり、E と T が同じとき)
T prod(int l, int r) const;   // op(a[l], ..., a[r-1])。空なら ti() (モノイドがあるとき)
T all_prod() const;
std::vector<E> dump() const;
static bool pool_empty();  // 永続のとき、置き場を詰めるとよい頃なら真
static void gc(std::vector<PackedSequence>& vs);  // 渡した版から届く節と葉だけを残して置き場を詰める
static void gc(PackedSequence& v, ...);
```

どの操作も $O(\log n)$ です。`E` は葉の要素の型で、`M` が `E` を持たなければ `T` と同じになります。同じ型の木は節と葉の置き場を共有するので、別の木どうしで切り貼りできます。`split`、`merge`、`k` 番目、区間の積、挿入、削除、版の写しは [WeightBalancedTree](WeightBalancedTree.md) と同じ口と意味です。`truncate` は `split(k).first` と同じ結果で、切って捨てる側の木を組まないぶん速いです。

## 中身

値は葉にだけ持ち、内側の節は左右の子、部分木の要素数、高さ、両端の葉の長さ、モノイドの積を持ちます。葉と節を別の配列に置くので、葉は子の番号を持たず、節は要素の配列を持ちません。

- 均衡は AVL でとり、左右の部分木の高さの差を 1 以下に保ちます。回転以外で節を写さないので、永続で写す節が赤黒木より少なくなります。
- `split` は葉で割って、戻りに `join` で道を組み直します。
- `merge` は、境目の葉がどちらも `D` 個以上なら `join` でつなぎます。短いときは高い方の背を下りて境目の葉まで行き、2 つの葉を 1 つにまとめるか半分ずつに分け直します。まとめても `D` 個に届かないときは、両端の葉を外して隣の葉ともまとめ直します。境目の葉が `D` 個以上かは、節に覚えた両端の葉の長さで $O(1)$ に判ります。
- `truncate` は、位置 `k` まで木を下りて道を写し、切った側の `join` をしません。`split(k).first` が両側を組むのに比べて、半分ほどの手間で済みます。

葉を詰めると節の数が要素数の `D` 分の 1 ほどになり、永続で写す節と、置き場の大きさが減ります。そのかわり、`merge` は境目の葉を直すために木を下りるので、高さがそろった木どうしでも $O(\log n)$ かかります。`WeightBalancedTree` (1 葉 1 要素) の `merge` が高さの差だけで決まるのと比べると、切り貼りの多い問題では `WeightBalancedTree` の方が速いことがあります。

節に両端の葉の長さ (`L8` 2 つ) を持たせる分だけ節が大きくなりますが、`char` のときは 16 byte、値が 24 byte のハッシュのときは 40 byte で、持たせないときと同じ大きさです (詰め物の範囲)。手元の測定では、両端の葉の長さを節に持たせずに降りて求める形にすると、Copy & Paste の `merge` が 8% ほど遅くなりました。

JOI 春合宿 2012 の「コピー＆ペースト」(procon-judge の joisc-2012-sp-day4-2、26 ケース) の手元 (Apple M2 Max、nice -n 19、交互に 3 回ずつの最小) は、`D = 32` で `truncate(M)` を使うと 88.8 s、最大 RSS 157 MB でした。`split(M).first` で切り捨てると 91.1 s です。`WeightBalancedTree` (lib-neo.cpp) は 72.6 s、198 MB なので、1.22 倍の時間で記憶が 0.79 倍です。1e6 操作のケース (10-04) の内訳 (ms) は、`split(M).first` が split3 530、split 503、merge 1018、切り捨て 491、gc 194 で、`truncate(M)` が split3 525、split 500、merge 1020、切り捨て 345、gc 180 です。

## 永続にする

`PERSIST` を真にすると、どの操作も道の上の節と葉を写して新しい根を作るので、木の値を写せば版の写しになります ($O(1)$)。置き場が伸びたら、生きている版を渡して `gc` を呼びます。

```cpp
using P = PackedSequence<M, true, 32>;
vector<P> ver(q + 1);
ver[i] = ver[j];          // 版の写し
ver[i].insert(p, v);
if (P::pool_empty()) P::gc(ver);
```

`gc` は渡した版から届く節と葉に印を付けて置き場の前へ詰め、版の根を書き換えます。手間は生きている節と葉の数で済みます。渡さなかった木は使えなくなります。`pool_empty()` は、前の `gc` のあとに生きていた置き場の 2 倍 (少なくとも $2^{22}$ を 16 byte と数えた量) まで伸びたら真を返します。永続しないときは、split で外れた節と葉を使い回すので `gc` は要りません (`pool_empty()` は偽を返します)。

## ハッシュで比べる

ハッシュのモノイド (連結した列の多項式ハッシュ) を載せると、区間の積が部分列のハッシュになり、部分列の一致、lcp、辞書順の大小を比べられます。ハッシュの値が同じかは、`M::same(T, T)` があればそれを使い、無ければ `T` の `==` を使います。

```cpp
using P = PackedSequence<monoid::PolyHash61, true, 4>;  // PolyHash61::T は == を持つ
P a = /* 文字を PolyHash61::from_char で並べた列 */, b = ...;
int k = a.lcp(b);                          // 区間の積の二分探索 (O(log^2 n))
int k2 = a.lcp_descent(0, a.size(), 0, b.size());  // 区間を切り出して 2 本の木を同時に降りる
bool same = a.equal(0, 10, 0, 10);         // a[0, 10) と b[0, 10) が等しいか
auto lt = [](const monoid::PolyHash61::T& x, const monoid::PolyHash61::T& y) { return x.h < y.h; };
int cmp = a.compare(0, a.size(), 0, b.size(), lt);  // 辞書順
```

値の型が 24 byte なので、要素の型を値の型にすると 1 文字 24 byte になります。葉に文字を詰めたいときは、次の `PolyHash61Char` を載せます。

## 葉の要素の型と積の型を分ける

`M` が型 `E` を持つと、葉に入る要素の型は `E`、節と葉が持つ積の型は `T` になります。葉に文字 (1 byte)、節にハッシュ (24 byte) を置くと、要素の型がハッシュの値のときより置き場が小さくなります。このとき `M` には `static T from_range(const E*, int)` (葉の要素の並びから積を作る関数) が要ります。持たない `M` は今までどおり、要素の型は `T` です。

```cpp
// monoid::PolyHash61Char: 要素 char、積 PolyHash61::T、from_range つき
using P = PackedSequence<monoid::PolyHash61Char, true, 32>;  // 葉に 32 文字まで
P s(str.begin(), str.end());
s.get(k);                    // char
s.prod(l, r);                // PolyHash61::T
s.compare(a, b, c, d);       // char の大小で辞書順を比べる
```

```cpp
struct HashChar {
 using T = ...;   // 積の型
 using E = char;  // 葉の要素の型
 static T ti();
 static T op(T a, T b);
 static T from_range(const char* p, int n);  // 葉の要素の並びから積を作る
};
```

`E` と `T` が違うインスタンスでは、`mul` (1 点を `op` で書き換える口) は使えません。

置き場の大きさは、要素の型がハッシュの値 (24 byte) のとき 1 要素 33 byte ほど (葉 224 byte に 8 要素、節 40 byte に 8 要素)、葉に文字を詰めると 1 文字 11 byte ほど (D = 8) か 4.25 byte ほど (D = 32) です。procon-judge の self/string/rope-compare (12 ケース、手元、2 回ずつの最小、algo の合計と最大) では、`monoid::PolyHash61` を要素にした提出 (D = 4) が 2959 ms と 934 ms、`monoid::PolyHash61Char` を D = 8 で載せた提出が 2897 ms と 954 ms、D = 32 が 3533 ms と 1522 ms でした。区間の積が葉に当たるときに要素を D 個畳むので、文字を詰めるときは D を小さくする方が lcp が速いです。最大 RSS は 173 MB と 145 MB (D = 8) で、置き場の伸びの上限で `gc` するので差は小さく出ます。

```cpp
bool equal(int a, int b, int len) const;              // s[a, a+len) と s[b, b+len)
bool equal(int l1, int r1, int l2, int r2) const;
bool equal(const PackedSequence& o) const;            // 版どうし (根の積を比べるので O(1))
int lcp(int a, int b) const;                          // 接尾辞どうし (区間の積の二分探索、O(log^2 n))
int lcp(int l1, int r1, int l2, int r2) const;
int lcp(const PackedSequence& o) const;
int lcp_descent(int l1, int r1, int l2, int r2) const;  // 区間を切り出して 2 本の木を同時に降りる (永続のときだけ)
template <class Lt = std::less<E>> int compare(int l1, int r1, int l2, int r2, Lt lt = {}) const;
template <class Lt = std::less<E>> int compare(const PackedSequence& o, Lt lt = {}) const;
```

`compare` の `lt` は 1 要素の値の大小です。`std::less<E>` が使えないハッシュのモノイドでは、ハッシュの大小を返す関数を渡します。
