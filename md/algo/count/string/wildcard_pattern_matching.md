---
title: ワイルドカード一致
documentation_of: ../../neo/algo/count/string/wildcard_pattern_matching.hpp
---

`*` を任意の 1 文字として、文字列 `t` を文字列 `s` の各位置にずらしたときに一致するかを求めます。

```cpp
std::vector<char> wildcard_pattern_matching(const std::string& s, const std::string& t);
```

返す配列は長さ $|s| - |t| + 1$ で、`s[i, i + |t|)` が `t` と一致する位置 $i$ が 1、一致しない位置が 0 です。`*` は `s` と `t` のどちらにあっても任意の 1 文字に一致します。`t` が空なら $|s| + 1$ 個の 1 を返し、$|t| > |s|$ なら空を返します。計算量は $O(|s| \log |s|)$ です。

文字は `a` から `z` と `*` だけを想定します。それ以外の文字を入れると、文字の値が変わるので正しく動きません。$|t| < 1.5 \times 10^6$ なら、後で出てくる 25 の 2 乗かける $|t|$ が法 998244353 より小さく、mod で 0 かを見るだけで判定できます。

```cpp
const std::string s = "abc*b*a***a";
const std::string t = "*b*a";
const std::vector<char> match = wildcard_pattern_matching(s, t);
// match[0] = 1  (abc*b*a***a の先頭 4 文字 "abc*" が "*b*a" に一致する)
// match[1] = 0
```

## 中身

法 998244353 で

$$F(i) = \sum_j p_j q_{i+j} (s_{i+j} - t_j)^2$$

を 3 本の相関で求め、$F(i) = 0$ かで一致を判定します。$p_j$ は `t[j]` が `*` でない印、$q_k$ は `s[k]` が `*` でない印で、文字は 1 から 26 の値です。展開すると $F(i) = \sum q s^2 p - 2 \sum q s p t + \sum q p t^2$ になるので、S 側の 3 列 (q s^2、q s、q) と T 側の 3 列 (p、2 p t、p t^2) の相関を取って足し引きします。印が 0 の項は 0 になるので、`*` の位置の差は $F$ に寄与しません。

3 本の相関の和が $F$ なので、6 本の列を [NTT](../../../base/core/convolve/ntt.md) (法 998244353) で変換し、積の和を取ってから 1 回だけ逆変換します (相関を 1 本ずつ取ると変換が 9 回、まとめると 7 回)。`t` が 60 文字より短いときは、[middle_product](../../../base/core/convolve/convolve.md) で 1 本ずつ素朴に掛けます。

## 核の選び方

関数の本体は [wildcard_pattern_matching_impl.hpp](wildcard_pattern_matching_impl.md) にあり、このヘッダは既定の核 (AVX2 の [ntt.hpp](../../../base/core/convolve/ntt.md)) を読んでから本体を読みます。スカラーの核で回すときは、このヘッダの代わりに [wildcard_pattern_matching_scalar.hpp](wildcard_pattern_matching_scalar.md) を読みます。

このヘッダは、wildcard_pattern_matching.hpp より先に [ntt_scalar.hpp](../../../base/core/convolve/ntt_scalar.md) を読んでいると ntt.hpp を読まず、関数はスカラーの核で回ります。どちらの核も読んでいないときは、ntt.hpp を読んで AVX2 の核で回ります。

Codeforces に貼るソースは wildcard_pattern_matching_scalar.hpp で作ります。1 ファイルに展開した大きさは [ntt.md](../../../base/core/convolve/ntt.md) の「Codeforces の 64 KiB に収める」の表にあります。

式は procon-judge の yosupo-wildcard-pattern-matching ($|s| \le 2^{19}$) の提出から移しました。
