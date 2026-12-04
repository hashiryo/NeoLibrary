---
title: 接尾辞配列
documentation_of: ../../neo/base/ds/string/suffix_array.hpp
---

列の接尾辞配列を SA-IS で求めます。

```cpp
std::vector<int> suffix_array(const std::string& s);
std::vector<int> suffix_array(const std::vector<int>& s, int K);
template <class T> std::vector<int> suffix_array(const std::vector<T>& s);
std::vector<int> lcp_array(const std::string& s, const std::vector<int>& sa);
template <class T> std::vector<int> lcp_array(const std::vector<T>& s, const std::vector<int>& sa);
```

返す配列の $i$ 番目は、辞書順で $i$ 番目の接尾辞の開始位置です。長さを $n$ とします。

- `suffix_array(s)` は文字列を受け、文字を unsigned char として比べます。$O(n)$ です。
- `suffix_array(s, K)` は、値がどれも $0$ 以上 $K$ 未満の列を受けます。$O(n + K)$ です。
- `suffix_array(s)` に `std::vector<T>` を渡すと、値を座標圧縮してから解きます。`T` は `<` で比べられれば何でもよく、$O(n \log n)$ です。
- `lcp_array(s, sa)` は、`s` とその接尾辞配列 `sa` から LCP 配列を返します。$i$ 番目は `sa[i]` と `sa[i + 1]` の接尾辞の最長共通接頭辞の長さで、長さは $n - 1$ です。`std::vector<T>` の版は値を `==` で比べます。$O(n)$ です。

## 接尾辞配列の上でパターンを探す

接尾辞配列は接尾辞を辞書順に並べたものなので、`std::string::compare` を検査にした `std::partition_point` を 2 回で、パターン `p` を接頭辞に持つ接尾辞の範囲が引けます。今の Library の `SuffixArray::pattern_matching` に当たります。

```cpp
std::string s, p;
std::vector<int> sa = suffix_array(s);
auto lo = std::partition_point(sa.begin(), sa.end(),
                               [&](int i) { return s.compare(i, p.size(), p) < 0; });
auto hi = std::partition_point(lo, sa.end(),
                               [&](int i) { return s.compare(i, p.size(), p) <= 0; });
// [lo, hi) の接尾辞が p で始まる。p が無ければ lo == hi
```

`compare(i, m, p)` は接尾辞が `p` より短ければ負を返すので、`p` を接頭辞に持つ接尾辞だけが `lo` と `hi` の間に入ります。時間は $O(|p| \log n)$ です。

1 回目の induced sorting は、libsais (Ilya Grebnov) の組み立て方で回します。位置を「自分が L 型か」と「1 つ前が L 型か」の 4 種類に分けて文字ごとに数え、次の走査で読む位置だけを区画に詰めて置くので、走査の中に分岐がありません。同じ走査の中で、LMS 部分文字列の順位も付けます。文字の種類が長さに比べて多い段では、この表が大きくなりすぎるので、表を 1 本だけ持つ素直な induced sorting で並べます。最後の induced sorting では、置く値の符号に「1 つ前を今の走査で induce するか」を持たせる sais-lite (Yuta Mori) の手を使います。L 型と S 型の種類を配列に持たず、LMS の位置は 1 bit の印で持ちます。

induced sorting の走査では、置き先のバケットが続けて同じになりやすい入力ならその位置をレジスタに置き、毎回替わる入力なら表で読み書きします。どちらにするかは、初めの 4096 個ほどで見積もって決めます。最後の induced sorting の前に LMS をバケットの末尾へ移すときは、libsais と同じく文字ごとの塊で写します。1 個ずつ表の位置を減らしながら移すと、同じ文字の LMS が続く入力で、表への書き込みを次の読み込みが待つためです。

LCP 配列は、Φ 配列を経由する方法 (Kärkkäinen、Manzini、Puglisi 2009) で求めます。接尾辞配列で 1 つ前の接尾辞を位置ごとに置いてから、文字列の順に LCP を伸ばし、最後に接尾辞配列の順に並べ替えます。Kasai の方法より、飛び飛びに読み書きする回数が 1 つ少なくなります。

procon-judge の yosupo-suffixarray ($n \le 5 \times 10^5$) で書き比べました。EPYC 7763 の x64-gcc では、ケースの組ごとの中央値で最も遅い組が 12.34 ms でした。同じ回に、Library の SuffixArray は 26.02 ms、ACL は 40.74 ms、libsais 2.10.4 は 15.30 ms、libsais から先読みを抜いたものは 13.21 ms でした。Xeon 6973P-C でも 9.41 ms で、先読みを抜いた libsais の 9.86 ms より速く出ています。接尾辞配列と LCP 配列を合わせて求める yosupo-number-of-substrings では、EPYC 9V45 の x64-gcc で 11.99 ms でした。Library の SuffixArray と LCPArray は 36.98 ms、ACL は 30.07 ms です。
