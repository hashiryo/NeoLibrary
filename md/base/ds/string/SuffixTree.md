---
title: 接尾辞木
documentation_of: ../../neo/base/ds/string/SuffixTree.hpp
---

文字列の接尾辞木を、[接尾辞配列](suffix_array.md)と LCP 配列から作ります。同じ接尾辞の集合を持つ部分文字列を 1 つの節にまとめた形 (縮めた木) で、節は接尾辞配列の区間と深さの範囲を持ちます。

```cpp
struct SuffixTree {
  std::vector<std::array<int, 2>> edges;  // 木の辺 (親, 子)。根は 0
  HeavyLightDecomposition tree;           // 辺から作った HL 分解
  std::vector<std::array<int, 4>> node;   // 節 i: (接尾辞配列の区間 l, r, 深さの範囲 h, hh)
  std::vector<int> suf;                   // 接尾辞 s[l, n) の葉の節
  explicit SuffixTree(const std::string& s);                        // 文字列から
  SuffixTree(const std::vector<int>& sa, const std::vector<int>& lcp);  // 接尾辞配列と LCP 配列から
  int size() const;                                    // 節の数
  const std::array<int, 4>& operator[](int i) const;   // 節 i の (l, r, h, hh)
  int substr(int l) const;                             // 接尾辞 s[l, n) の葉の節
  int substr(int l, int n) const;                      // 部分文字列 s[l, l + n) の節
};
```

節 $i$ の `(l, r, h, hh)` は、長さが $h$ より長く $hh$ 以下で、区間 `[l, r)` の接尾辞に共通して現れる部分文字列を表します。節の部分木の葉が区間 `[l, r)` の接尾辞で、$r - l$ がその部分文字列の出現回数です。$h$ は親の節の $hh$ です。節 0 は根で、区間は `[0, n)`、深さは $(0, 0)$ です。

`lcp` は `lcp_array` の返す列 (長さ $n - 1$、`lcp[i]` は `sa[i]` と `sa[i + 1]` の接尾辞の LCP) です。`sa` と `lcp` を渡す形は、すでに接尾辞配列を持っているとき用です。木の辺は [EdgeRange](../graph/EdgeRange.md) の並びで持つので、そのまま [隣接](../graph/adjacency.md) などに渡せます。`tree` は辺から作った [HL 分解](../tree/HeavyLightDecomposition.md) で、節の番号がそのまま頂点の番号です。道の和や、節から根までの問い合わせに使えます。

`substr(l)` は接尾辞 `s[l, n)` の葉の節です。`substr(l, n)` は部分文字列 `s[l, l + n)` に当たる節で、$h < n \le hh$ を満たす節のうち、いちばん深いものです。$n$ は接尾辞の長さ以下で使います (部分文字列がその位置に収まること)。作るのは $O(n)$ で、`substr(l)` は $O(1)$、`substr(l, n)` は $O(\log n)$ です。

```cpp
const std::string s= "abacabadabacaba";
const SuffixTree st(s);
const auto [l, r, h, hh]= st[st.substr(4, 3)];  // s[4, 7) = "aba" の節。h = 1、hh = 3
const int occurrences= r - l;                    // 出現回数 (重なりを含む)。4
```

文字列の各接尾辞について、ほかのすべての接尾辞との LCP の和を求める例です。節の部分木に入る接尾辞の数 `r - l` と、節の深さの幅 `hh - h` を、根から葉までの道に沿って足します。

```cpp
std::vector<long long> sum(st.size() + 1);
for (int p= 0; p < st.size(); ++p) {  // HL 分解の位置 p
  const int v= st.tree.to_vertex(p);
  const auto [l, r, h, hh]= st[v];
  sum[p + 1]= sum[p] + (long long)(hh - h) * (r - l);
}
long long ans= 0;
st.tree.path(0, st.substr(i), [&](int a, int b) { ans+= sum[std::max(a, b) + 1] - sum[std::min(a, b)]; });
```

## 中身

LCP 配列の最小の [Cartesian 木](../tree/CartesianTree.md)を作り、深さ優先でたどります。Cartesian 木の節 `idx` の区間は、`idx` の値が最小になる LCP 配列の区間 `[l, r0)` で、接尾辞配列の区間としては `[l, r0 + 1)` に当たります (`r0` の位置の LCP までが、その節の接尾辞の組に共通だからです)。`idx` の値 `lcp[idx]` が節の深さ `hh` です。深さが親と同じ `idx` では節を作らず、`h < hh` のときだけ節を作ります。子がいない側には、その位置の接尾辞の葉を作ります。接尾辞がその深さで終わるとき (`hh` が接尾辞の長さに等しいとき) は、葉は親の節そのものです。

節を作る順は、今の Library の `string/SuffixTree.hpp` と同じです (左の子の側から深さ優先)。今の Library は節を作るたびに再帰でたどりますが、こちらは作業の並びに積んで回すので、深い木でも呼び出しの段が増えません。`SuffixTree` を組み立てたあとに、辺から [HL 分解](../tree/HeavyLightDecomposition.md)を作ります。

突き合わせは、今の Library の `string/SuffixTree.hpp` と 313 ケース (文字の種類が 1、2、26 の乱択、長さ 1、同じ文字の並び、1 か所だけ違う文字、短い周期、フィボナッチ列、Thue-Morse 列、長さ 5,000 まで) で行いました。節の数、節ごとの区間と深さ、木の辺 (並びも向きも)、`substr(l)` がすべて一致し、節の番号も同じです。`substr(l, n)` は、短い列ではすべての (l, n)、長い列では l ごとに数点を選んで比べ、すべて一致しました。別に小さい乱択 40 列で、`substr(l, n)` の返す節が、素朴に数えた出現数と長さの範囲に合うことを 11,597 問確かめました。空の文字列は根だけの木になります (今の Library は空の文字列を渡すと壊れます)。長さ $5 \times 10^5$ の同じ文字の並びと、その後ろを 1 文字変えた列でも落ちません。

procon-judge の atcoder-abc141-e (Who Says a Pun?) と atcoder-abc213-f (Common Prefixes) に、この木を使う提出 `lib-neo-suffixtree.cpp` を置きました。手元 (Apple clang) で abc141-e の全 26 ケースと abc213-f の全 21 ケースが AC です。
