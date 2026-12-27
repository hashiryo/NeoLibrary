---
title: ローリングハッシュ
documentation_of: ../../neo/base/ds/string/RollingHash.hpp
---

列の部分列のハッシュを、法 $2^{61} - 1$ の多項式で求めます。

```cpp
explicit RollingHash(const std::string& s);
template <class T> explicit RollingHash(const std::vector<T>& s);
int size() const;
std::uint64_t get(int l, int r) const;    // s[l, r) のハッシュ
bool equal(int a, int b, int len) const;  // s[a, a + len) と s[b, b + len) が等しいか
bool equal(int l1, int r1, int l2, int r2) const;  // s[l1, r1) と s[l2, r2) が等しいか
int lcp(int a, int b) const;              // s[a, n) と s[b, n) の最長共通接頭辞の長さ
int lcp(int l1, int r1, int l2, int r2) const;     // s[l1, r1) と s[l2, r2) の最長共通接頭辞の長さ
int compare(int l1, int r1, int l2, int r2) const; // s[l1, r1) と s[l2, r2) の辞書順 (負、0、正)
static std::uint64_t hash(const std::string& t);
template <class T> static std::uint64_t hash(const std::vector<T>& t);
static std::uint64_t base();  // 基数 B (プロセスごとの乱択の値)
static std::uint64_t concat(const Sub& a, const Sub&... b);  // 参照を前から順につないだ列のハッシュ
static std::uint64_t concat(std::uint64_t x, std::uint64_t y, std::size_t len_y);

// 部分列の参照 (RollingHash の中の型)
struct Sub { const RollingHash* p; int b, n; };
Sub sub(int l, int r) const;  // s[l, r) の参照
Sub sub(int l) const;         // s[l, n) の参照
int Sub::size() const;
std::uint64_t Sub::hash() const;
Sub Sub::sub(int l, int r) const;
Sub Sub::sub(int l) const;
bool operator==(const Sub& a, const Sub& b);
bool operator<(const Sub& a, const Sub& b);
int lcp(const Sub& a, const Sub& b);       // 最長共通接頭辞の長さ
```

基数はプロセスごとに乱択し、すべてのインスタンスで同じものを使います。そのため、別の列の部分列のハッシュや、`hash(t)` で求めた列のハッシュと比べられます。文字列の版は文字を unsigned char の値として、`std::vector<T>` の版は値を $2^{61} - 1$ で割った余りとして扱います (負の値も数学の余りにするので、-1 は $2^{61} - 2$ です)。値が 0 の項が先頭にあっても列のハッシュは変わらないので、長さの違う列を比べるときは長さも比べてください。長さの同じ異なる 2 つの列のハッシュが一致する確率は、長さを $\ell$ として、基数の選び方について $\ell / (2^{61} - 1)$ 以下です。

- 構築は $O(n)$ です。
- `get` と `equal` は $O(1)$ で、`equal` の掛け算は 1 回です。
- `lcp` は、長さを 1、2、4、... と倍にして範囲を絞ってから二分探索します。LCP が $L$ なら $O(\log L)$ です。
- `equal(l1, r1, l2, r2)` は長さが違えば偽、同じならハッシュを 1 回比べます。$O(1)$ です。`equal(a, b, len)` は始まりと長さを受ける形で、こちらは今の提出との互換のために残してあります。
- `lcp(l1, r1, l2, r2)` は `lcp(a, b)` と同じ倍と二分探索を、`r1` と `r2` で打ち切って行います。$O(\log L)$ です。
- `compare(l1, r1, l2, r2)` は `lcp` の次の 1 文字を比べます。$O(\log L)$ です。値は $2^{61} - 1$ で割った余りで比べるので、char と unsigned char の列では元の値の順と同じです。
- `concat(a, b, c, ...)` は、参照 (`sub` の戻り値) を前から順につないだ列のハッシュを返します。別のインスタンスの参照を混ぜてもかまいません。冪の表を引くので、参照 1 つにつき $O(1)$ です。
- `concat(x, y, len_y)` は、ハッシュ `x` の列の後ろに、ハッシュ `y` で長さ `len_y` の列をつないだもののハッシュを返します。$O(\log \mathit{len}_y)$ です。
- `base()` は基数 B を返します。モノイドの [monoid::PolyHash61](PolyHash61.md) が、`get` と同じ基数を使うために呼びます。

$h_i$ を `s[0, i)` のハッシュ、$p_i$ を基数の $i$ 乗として持ちます。`s[l, r)` のハッシュは $h_r - h_l p_{r - l}$ です。2 つの部分列が等しいかは、$h_{a + \mathit{len}} - h_{b + \mathit{len}} = (h_a - h_b) p_{\mathit{len}}$ で見ます。表は 2 MB 以上なら、Linux では 2 MB 境界の mmap に置いて huge page を頼みます。$h$ は 512 個ごとに 1 つずらして置きます。2 MB 境界から置いた $h$ と $p$ の同じ添字の項や、2 の冪おきの項が、キャッシュの同じ組へ集まるのを防ぐためです。

## 部分列の参照 `Sub`

`sub(l, r)` と `sub(l)` は、元のインスタンスと範囲を持つ軽い参照を返します。参照は元のインスタンスより長く生きられません。基数がすべてのインスタンスで同じなので、別のインスタンスの部分列どうしも比べられます。接尾辞どうしの比較や、2 本の文字列の同じ長さの部分列の比較に使います。

- `==` はハッシュと長さを比べます。長さの違う列は等しくありません。
- `<` は、2 つの参照の最長共通接頭辞を $k$ として、$k$ が短い方の長さに等しければ短い方が小さく、そうでなければ最初に違う項 `get(k, k + 1)` の大小で決めます。$O(\log L)$ です。値は $2^{61} - 1$ で割った余りで比べるので、char と unsigned char の列では元の値の順と同じです。
- `lcp(a, b)` は 2 つの参照の最長共通接頭辞の長さです。同じインスタンスの部分列どうしでも、別のインスタンスでも使えます。$O(\log L)$ です。
- `Sub::sub(l, r)` は参照の内側の参照を返します。

## SuffixLCP とそろえた口

`size()`、`lcp(i, j)`、`equal(l1, r1, l2, r2)`、`compare(l1, r1, l2, r2)` は、[SuffixLCP](SuffixLCP.md) と同じ名前と同じ意味です。部分列を比べるコードを型についてテンプレートにしておけば、`RollingHash` と `SuffixLCP` を型を替えるだけで切り替えられます。`lcp(i, j)` はどちらも接尾辞 `s[i, n)` と `s[j, n)` の最長共通接頭辞、4 引数の `lcp` は `r1` と `r2` で打ち切った部分列どうしの最長共通接頭辞です。

どちらの型も、作ったあとに文字列を変えることはできません。1 文字を書き換えながら部分列を比べるときは、[monoid::PolyHash61](PolyHash61.md) を [SegmentTree](../range/SegmentTree.md) に載せます。

## 2 つの型の選び方

| 見たいこと | RollingHash | SuffixLCP |
| --- | --- | --- |
| 等しいか | $O(1)$、確率的 | $O(1)$、決定的 |
| 最長共通接頭辞と大小 | $O(\log L)$ | $O(1)$ |
| 構築 | $O(n)$ | $O(n)$ (接尾辞配列と区間最小で重め) |
| あとから来る文字列との比較 | できる (基数がすべてのインスタンスで同じ) | できない (最初の文字列の中だけ) |
| 1 文字の書き換え | できない (作り直す) | できない |
| 向く場面 | 何とでも比べる汎用の形、比較が少ない | 文字列が最初にそろっていて、比較が多い |

## 今の Library の RollingHash との対応

| 今の Library | この型 |
| --- | --- |
| `sub(b, m)`、`sub(b)` | `sub(l, r)`、`sub(l)` (`Sub` を返す) |
| `lcp(l, r)` | `lcp(a, b)` (`Sub` を取る) |
| `operator<` | `operator<` (`Sub` を取る) |
| `operator==` | `operator==` (`Sub` を取る。長さも比べる) |
| `lcs(l, r)` | 無し (必要になったときに足す) |
| `concat_cmp(l, r)` | 無し (必要になったときに足す) |

今の Library の `sub` は 2 つ目の引数が長さで、この型は終わりの位置 (半開区間 `[l, r)`) です。書き直すときは `sub(b, m)` を `sub(b, b + m)` にします。2 引数の `sub` の呼びはすべて直してください。始まりが 0 でない呼び (`rh.sub(t, n - t)` を `rh.sub(t, n)` にする) を 1 つでも抜かすと、assert で落ちます (aoj/2711)。

`RollingHash::hash()` (全体のハッシュ) は `rh.sub(0).hash()` か `rh.get(0, rh.size())` です。`concat_hash(a, b, c)` は `RollingHash::concat(a, b, c)` です。

今の Library の `lcs` と `concat_cmp` は、この回に書き直した問題 (atcoder/abc272-f、hackerrank の 2 問、yuki/2454、yuki/765) が使わないので足していません。

procon-judge の self-string-substring-equal (長さ $10^6$ の文字列に $10^6$ 個の一致判定) で書き比べました。EPYC 7763 の x64-gcc では、構築とクエリを合わせた時間がケースごとの最大で 16.1 ms でした。同じ回に、今の Library の RollingHash (法 998244353 の 2 つの組) は 53.8 ms、表を 4 KB のページに置いた形は 28.5 ms でした。接尾辞配列と区間最小で LCP を引く形は 69.2 ms です。法を $2^{64}$ にした多項式のハッシュは、Thue–Morse 列の長さ $2^{12}$ の塊とその a と b を入れ替えた塊を、どの基数でも区別できません。記録は algo-notes の notes/string-basics.md にあります。
