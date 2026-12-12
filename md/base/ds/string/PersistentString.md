---
title: 永続文字列 (PersistentString)
documentation_of: ../../../neo/base/ds/string/PersistentString.hpp
---

`PersistentString` は、版を残しながら切り貼りできる文字列です。連結、部分文字列、挿入、削除、両端への追加と削除、先頭の切り捨てが $O(\log n)$ で、コピーと代入は版を共有するので $O(1)$ です。一致と大小は法 $2^{61} - 1$ の多項式ハッシュで決めるので、ごく低い確率で違う文字列を同じと答えます。中の木とハッシュは `persistent_string_internal` に隠し、使う側には `std::string` に似た口だけを見せます。

```cpp
PersistentString();
explicit PersistentString(std::string_view s);
PersistentString(int n, char c);  // c を n 個並べた文字列
int size() const;
bool empty() const;
char operator[](int k) const;
std::string to_string() const;
PersistentString substr(int pos, int len = -1) const;  // len を省くと末尾まで
PersistentString& operator+=(const PersistentString& rhs);
PersistentString& operator+=(std::string_view rhs);
PersistentString operator+(const PersistentString& a, const PersistentString& b);
PersistentString operator+(const PersistentString& a, std::string_view b);
PersistentString operator+(std::string_view a, const PersistentString& b);
PersistentString& insert(int pos, const PersistentString& x);
PersistentString& insert(int pos, std::string_view x);
PersistentString& erase(int pos, int len);
void push_back(char c);
void push_front(char c);
char pop_back();   // size() >= 1 のときだけ使う
char pop_front();  // size() >= 1 のときだけ使う
void truncate(int k);  // 先頭の k 文字だけ残す
bool operator==(const PersistentString& a, const PersistentString& b);
bool operator!=(const PersistentString& a, const PersistentString& b);
bool operator<(const PersistentString& a, const PersistentString& b);
bool operator<=(const PersistentString& a, const PersistentString& b);
bool operator>(const PersistentString& a, const PersistentString& b);
bool operator>=(const PersistentString& a, const PersistentString& b);
int compare(const PersistentString& o) const;  // 前が小さければ -1、等しければ 0、大きければ 1
int lcp(const PersistentString& o) const;      // 最長共通接頭辞の長さ
int compare(int pos1, int len1, const PersistentString& o, int pos2, int len2) const;  // 範囲どうしを比べる
int compare(int pos1, int len1, const PersistentString& o) const;  // o の全体と比べる
int lcp(int i, const PersistentString& o, int j) const;  // 自分の [i, size()) と o の [j, o.size()) の最長共通接頭辞
std::uint64_t hash() const;  // 全体のハッシュ
std::uint64_t hash(int pos, int len) const;  // [pos, pos + len) のハッシュ (len の丸めは substr と同じ)
bool starts_with(const PersistentString& o) const;
bool starts_with(std::string_view v) const;
bool ends_with(const PersistentString& o) const;
bool ends_with(std::string_view v) const;
bool is_palindrome(int l, int r) const;  // [l, r) が回文か
static bool pool_empty();  // gc を呼ぶとよい頃なら真
static void gc(std::vector<PersistentString>& live);  // 渡した版から届く節と葉だけを残して置き場を詰める
template <class... Rest> static void gc(PersistentString& v, Rest&... rest);
```

位置と長さは `int` で、`0 <= 位置 <= size()` を前提にします。`std::string` と同じく範囲は確かめません。`substr` の `len` が末尾を超えるときと、`erase` の `len` が末尾を超えるときは、末尾までとして扱います。

## 計算量

| 口 | 計算量 |
| --- | --- |
| `PersistentString(std::string_view)`、`PersistentString(n, c)` | $O(n)$ |
| `size`、`empty`、`==`、`!=` | $O(1)$ |
| コピーと代入 | $O(1)$ (版を共有する) |
| `operator[]`、`push_back`、`push_front`、`pop_back`、`pop_front`、`truncate` | $O(\log n)$ |
| `substr`、`insert`、`erase`、`operator+`、`operator+=` | $O(\log n)$ |
| `compare`、`lcp` | 全体のハッシュが一致すれば $O(1)$、食い違えば $O(\log n)$ (形がそろわない長い一致では $O(\log^2 n)$) |
| 範囲を受ける `compare`、`lcp` | 先頭の葉が一致しなければ $O(\log n)$。全体のハッシュが一致すれば $O(\log n)$、食い違えば $O(\log^2 n)$ |
| `hash` | $O(1)$ |
| `hash(pos, len)` | $O(\log n)$ |
| `starts_with(PersistentString)`、`ends_with(PersistentString)`、`is_palindrome` | $O(\log n)$ |
| `starts_with(std::string_view)`、`ends_with(std::string_view)` | $O(\lvert v\rvert + \log n)$ |
| `to_string` | $O(n)$ |
| `gc` | 生きている節と葉の数 |

## 一致と大小

`==` は長さと全体のハッシュで比べるので $O(1)$ です。`compare` はまず短い方の長さ全体のハッシュを比べ、一致すればそこまで等しいと決めます。食い違うときは 2 本の木を同時に降りて、最初に食い違う文字を探します。`lcp` も同じく、一致する所は節ごとに飛ばします。2 本の木の形がそろっている所は、左右の部分木の大きさが同じなので、左のハッシュを比べて一致すれば左を丸ごと飛ばせます。形がそろわない所は、片方の区間を節と葉の切れ端に分け、もう片方の同じ長さの区間のハッシュを、木の根から葉までの道を覚えて前の位置から動かして比べます。位置がずれて節の切れ目が合わなくても、比べる回数は節の数と高さで抑えられます。長い一致で形がそろわないときは、区間の数も 1 回の移動の費用も $O(\log n)$ なので、$O(\log^2 n)$ のままです。根から毎回降り直す回数が減った分だけ、定数が小さくなります。

範囲を受ける `compare(pos1, len1, o, pos2, len2)` と `lcp(i, o, j)` は、木を切り出さずに 2 本の木 (同じ木の 2 つの区間でもよい) を同時に比べます。まず先頭の葉を直接比べ、残りの全体のハッシュが一致すればそこで終わります。食い違うときは、片方の木の区間を節と葉の切れ端に左から分け、節はそのハッシュをそのまま使って、もう片方の木の同じ長さの区間のハッシュを比べます。このハッシュは、前の区間の位置で覚えた道を次の位置へ動かして出します (根から降り直しません)。食い違う節は子に降りて最初の食い違いまで下ります。位置がずれて節の切れ目が合わなくても、比べる回数は節の数と高さで抑えられます。長い一致では、区間の数も 1 回の移動の費用も $O(\log n)$ なので、$O(\log^2 n)$ のままです。`substr` で 2 本を切り出してから比べると、問いごとに道の節を写して置き場が伸びますが、この形は節も葉も作りません。`len` が末尾を超えるときと `len` に負の値を渡したときは、末尾までとして扱います。

ハッシュの衝突を除けば、答えは `std::string` の比べと同じです。法が $2^{61} - 1$ で基数をプロセスごとに乱択するので、長さ $L$ の 2 つの文字列を比べたときに誤る確率は $L / 2^{61}$ ほどです。$L = 10^6$ でも $10^{-12}$ 未満です。同じハッシュでも長さが違えば別の文字列として扱います。

`is_palindrome(l, r)` は、前半の前向きのハッシュと、後半を逆から読んだハッシュを比べます。長さが奇数のときの真ん中の文字は、どちらの半分にも入れないので結果に影響しません。

## ハッシュの値

`hash()` と `hash(pos, len)` は、木が持っている法 $2^{61} - 1$ の多項式ハッシュのうち、前向きの値をそのまま返します。基数は [RollingHash](RollingHash.md) の `base()` と同じで、文字は `unsigned char` の値として入れます。同じ中身なら、`RollingHash` の `get(l, r)` と、[PolyHash61](PolyHash61.md) を区間に畳んだ値に一致します。

- 基数はプロセスごとに乱択するので、値は実行をまたいで比べられません。保存したり、別の実行の値と比べたりはできません。
- 2 つの違う文字列の値が一致する確率は、長さを $L$ として $L / 2^{61}$ ほどです。
- 先頭に `'\0'` が並ぶと、長さの違う文字列が同じ値になります (`"\0"` と `""` はどちらも 0 です)。値だけで文字列を見分けるときは、長さと組にしてください。
- `hash(pos, len)` は節も葉も作りません。`len` が負のときと末尾を超えるときは `substr` と同じく末尾までにします。

`std::hash<PersistentString>` も `hash()` を返すようにしてあるので、`std::unordered_set` と `std::unordered_map` の鍵に使えます。`==` は長さも見るので、同じ文字列の値は必ず一致します。長さが違えば `==` は偽なので、値が同じでも別の鍵になります。

```cpp
// 長さ L の部分文字列のハッシュを集合に入れる。長さが同じなので、値だけで見分けられる
std::unordered_set<std::uint64_t> seen;
for (int i = 0; i + L <= n; ++i) seen.insert(s.hash(i, L));
```

## 永続と gc

どの操作も、根から触った所までの節と葉を写して新しい根を作ります。したがって、版の写しは根の番号を写すだけで $O(1)$ です。古い版をそのまま残して新しい版をいくつも作れます。新しい版を変えても、古い版の中身は変わりません。

写した節と葉は、使う側が `gc` を呼ぶまで置き場に残ります。版を残したまま操作を続けると置き場が伸びるので、`pool_empty()` が真を返したら、生かしておく版を渡して `gc` を呼びます。

```cpp
PersistentString s(str);
for (int i = 0; i < q; ++i) {
  s.insert(p[i], PersistentString(v[i]));
  if (PersistentString::pool_empty()) PersistentString::gc(s);
}
// 版を残すときは、生かす版を全部渡す
std::vector<PersistentString> live = {s};
PersistentString::gc(live);
```

`gc` は渡した版から届く節と葉に印を付けて置き場の前へ詰め、版の根を書き換えます。手間は生きている節と葉の数で済みます。渡さなかった版は使えなくなります。`pool_empty()` は、前の `gc` のあとに生きていた置き場の 2 倍 (半分より多くが生き残ったときは 4 倍、少なくとも $2^{22}$ を 16 byte と数えた量) まで伸びたら真を返します。

## 中身

文字を葉に詰めた重み平衡の木です。葉は 64 文字 (目安 32 文字の 2 倍) まで入り、隣り合う 2 枚の葉の長さの和は 64 以上になるように保ちます。内側の節は左右の子、部分木の要素数と葉の数、両端の葉の長さ、部分木のハッシュを持ちます。釣り合いは左右の葉の数の比を 4 以下に保ちます。永続では写す節の数が木の高さに比例するので、高さを葉の数で抑えるほうが、葉に詰めた文字数のばらつきに左右されません。回転したあとに両側が釣り合うかを確かめ、釣り合わなければ 2 回転にして、比が崩れないようにします (Blelloch らの重み平衡の join と同じ 3 通り)。

葉には 8 文字ごとのハッシュの表を持ち、葉の一部の区間のハッシュを、要素を畳まずに引き算で作ります。節には前向きのハッシュ、後ろ向きのハッシュ、基数の長さ乗 (24 byte) を持ちます。基数は [PolyHash61](PolyHash61.md) と同じで、[RollingHash](RollingHash.md) の `base()` を共有します。1 文字あたりの置き場は 9 byte ほどです。

比べるときは、もう片方の木の根から葉までの道 (節の番号、その節が始まる位置、その前までのハッシュ) を明示に覚えます。位置を前後へ動かすと、登って降りた段の数だけでその位置までのハッシュが出ます。区間のハッシュは、両端までのハッシュから $h(r) - h(l) B^{r-l}$ で作ります。

## 例

文字列のアルゴリズムを、専用の前処理を書かずに素直に書けます。速さは特化したアルゴリズムに負けます。

```cpp
// Z 配列: z[i] = lcp(s, s[i..))。区間を受ける lcp は木を切り出さない。
PersistentString s(str);
std::vector<int> z(n);
for (int i = 1; i < n; ++i) z[i] = s.lcp(0, s, i);
```

```cpp
// 接尾辞配列: 接尾辞どうしを範囲の compare で並べ替える
std::vector<int> sa(n);
std::iota(sa.begin(), sa.end(), 0);
std::sort(sa.begin(), sa.end(), [&](int i, int j) { return s.compare(i, n - i, s, j, n - j) < 0; });
```

`substr` で接尾辞を切り出してから比べると、問いごとに道の節を写して置き場が伸びます。範囲を受ける `compare` と `lcp` なら、木を切り出さずに同じ木の 2 つの区間を降りるので、速く、置き場も伸びません。

回文の判定と両端への追加と削除を使うと、両端から文字を出し入れしながら回文を問う問題も、そのまま書けます。

```cpp
PersistentString s;
s.push_back('a');
bool p = s.is_palindrome(0, s.size());
```
