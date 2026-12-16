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

3 本の相関は [middle_product](../../../base/core/convolve/convolve.md) で取り、畳み込みは [NTT](../../../base/core/convolve/ntt.md) (法 998244353) が行います。

## 核の選び方と大きさ

関数の本体は [wildcard_pattern_matching_impl.hpp](wildcard_pattern_matching_impl.md) にあり、このヘッダは既定の核 (AVX2 の [ntt.hpp](../../../base/core/convolve/ntt.md)) を読んでから本体を読みます。スカラーの核で回すときは、このヘッダの代わりに [wildcard_pattern_matching_scalar.hpp](wildcard_pattern_matching_scalar.md) を読みます。

このヘッダは、wildcard_pattern_matching.hpp より先に [ntt_scalar.hpp](../../../base/core/convolve/ntt_scalar.md) を読んでいると ntt.hpp を読まず、関数はスカラーの核で回ります。どちらの核も読んでいないときは、今までどおり ntt.hpp を読んで AVX2 の核で回ります。

提出用の展開 ([ntt.md](../../../base/core/convolve/ntt.md) の「Codeforces の 64 KiB に収める」の節) は `#include` をプリプロセスの条件に関係なく展開するので、ntt_scalar.hpp を先に読む形では使っていない枝の ntt.hpp も 1 ファイルに入ります。Codeforces に貼るソースは wildcard_pattern_matching_scalar.hpp で作ります。読むヘッダを全部展開し、展開したヘッダのコメントを落として連続する空行を詰めた 1 ファイルのバイト数です。

| 形 | 直す前 | 直した後 | 64 KiB |
| --- | ---: | ---: | --- |
| wildcard_pattern_matching.hpp (既定の核) | 78,902 | 79,004 | 超える |
| ntt_scalar.hpp を先に読む形 | 87,256 (組めない) | 87,358 | 超える |
| wildcard_pattern_matching_scalar.hpp | - | 41,781 | 入る |

procon-judge の yosupo-wildcard-pattern-matching ($|s| \le 2^{19}$) の提出の式を、そのまま関数に移したものです。
