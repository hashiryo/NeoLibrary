---
title: 接尾辞の LCP と部分文字列の比べ
documentation_of: ../../neo/base/ds/string/SuffixLCP.hpp
---

文字列の 2 つの接尾辞の最長共通接頭辞 (LCP) の長さと、2 つの部分文字列の等しさ、辞書順の大小を答えます。

```cpp
explicit SuffixLCP(const std::string& s);
int size() const;
std::vector<int> suffix_array() const;              // 接尾辞配列。順位の表から O(n) で作る
const std::vector<int>& rank() const;                // 順位の表。rank()[i] は接尾辞 s[i, n) の順位 (0 <= i < n)
int lcp(int i, int j) const;                         // s[i, n) と s[j, n) の LCP の長さ
int lcp(int l1, int r1, int l2, int r2) const;       // s[l1, r1) と s[l2, r2) の LCP の長さ
bool equal(int l1, int r1, int l2, int r2) const;    // s[l1, r1) と s[l2, r2) が等しいか
int compare(int l1, int r1, int l2, int r2) const;   // s[l1, r1) と s[l2, r2) の大小
```

`lcp(i, j)` は $0 \le i, j \le n$ で使い、$i = n$ か $j = n$ なら 0 を返します。`compare` は、前の部分文字列が小さければ負、等しければ 0、大きければ正を返します。構築は $O(n)$、どちらのクエリも $O(1)$ です。文字は unsigned char として比べます。

部分列どうしの `lcp(l1, r1, l2, r2)` は、接尾辞の LCP を `r1 - l1` と `r2 - l2` で打ち切った値です。`equal(l1, r1, l2, r2)` は、長さが等しく LCP がその長さ以上かで見ます。どちらも $O(1)$ です。`size()`、`lcp(i, j)`、`equal`、`compare` は [RollingHash](RollingHash.md) と同じ名前と同じ意味なので、部分列を比べるコードは型を替えるだけで切り替えられます。どちらの型も、作ったあとに文字列を変えることはできません。書き換えながら比べるときは、[monoid::PolyHash61](PolyHash61.md) を [SegmentTree](../range/SegmentTree.md) に載せます。選び方は [RollingHash](RollingHash.md) の「2 つの型の選び方」にあります。

[接尾辞配列](suffix_array.md)と LCP 配列を作り、LCP 配列に区間最小 (RangeMin) を載せます。`lcp(i, j)` は、2 つの接尾辞の接尾辞配列での順位の間の、LCP 配列の最小です。ただし、長さが $2^{15}$ を超えて表がキャッシュに載らないときは、先に 2 つの接尾辞の頭の 32 文字を AVX2 でまとめて比べ、違う文字があればそこまでの長さを返します。32 文字とも同じときだけ、順位の表を 2 回と区間最小の表を引きます。一様な文字列のクエリはこの比較だけで決まるので速く、同じ文字が長く続く文字列では、比較の分だけ少し遅くなります。長さが $2^{15}$ 以下なら、はじめから表を引きます。この道は命令が少なく、部分文字列の並べ替えの比較関数で使っても、並べ替えの中に展開されます。

接尾辞配列を順に走査しながら LCP も引く使い方のために、接尾辞配列と順位の表を `suffix_array()` と `rank()` で外に出します。`suffix_array()` は接尾辞配列を持っていないので、順位の表から $O(n)$ で作って返します。走査のたびに呼ばず、1 回呼んで受け取ってください。`rank()[i]` は接尾辞 `s[i, n)` の辞書順の順位です。`rank()` の長さは $n + 1$ で、最後の `rank()[n]` は番兵の $n$ です。aoj/3112 の提出は、`suffix_array()` で得た接尾辞配列を順に走査し、S の各位置から T の接尾辞との LCP を `lcp(i, j)` で引いています。

procon-judge の self-string-suffix-lcp (長さ $10^6$ の文字列に $10^6$ 個のクエリ) で書き比べました。EPYC 9V45 の x64-gcc では、構築とクエリを合わせた時間がケースごとの最大で 58.7 ms でした (abacabad... の形の列)。同じ回に、今の Library の SuffixArray と LCPArray は 95.5 ms、ローリングハッシュで長さを二分探索する形は 492.5 ms でした。先頭の 32 文字を直接比べ、それで決まらないクエリが初めて来たときに構造を作る形は、一様な文字列では構造を作らずに済んで 3 ms ほどになります。ただし LCP の長いクエリばかりの列では、直接比べた分が上乗せになって 73.4 ms かかりました。記録は algo-notes の notes/string-basics.md にあります。
