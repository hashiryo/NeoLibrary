---
title: 最長の共通部分文字列
documentation_of: ../../neo/algo/count/string/longest_common_substring.hpp
---

2 つの文字列の最長の共通部分文字列 (どちらにも連続して現れる文字列) を求めます。

```cpp
struct LongestCommonSubstring {
  int s_begin;  // s の開始位置
  int t_begin;  // t の開始位置
  int length;   // 共通部分の長さ
};
LongestCommonSubstring longest_common_substring_positions(const std::string& s, const std::string& t);
std::string longest_common_substring(const std::string& s, const std::string& t);
```

`longest_common_substring_positions(s, t)` は、`s[s_begin, s_begin + length)` と `t[t_begin, t_begin + length)` が等しくなる最長の組の開始位置と長さを返します。共通部分が無ければ、`s_begin` と `t_begin` は 0、`length` は 0 です。`longest_common_substring(s, t)` は、その共通部分の文字列そのものを返し、共通部分が無ければ空の文字列を返します。どちらも $O(|s| + |t|)$ です。文字は byte として比べます。

```cpp
const LongestCommonSubstring r = longest_common_substring_positions("ababc", "xxabaxx");
// r.s_begin = 0, r.t_begin = 2, r.length = 3
const std::string common = longest_common_substring("ababc", "xxabaxx");  // "aba"
```

## 中身

`s` と `t` を区切り文字でつないだ文字列の接尾辞配列と LCP 配列を作り、隣り合う接尾辞が別の文字列から始まる所の LCP の最大を取ります。区切り文字は、`s` と `t` に現れない byte を選びます。`s` と `t` にすべての byte が現れるときだけ、文字を値にした列にして 256 を区切り文字にします。

接尾辞配列と LCP 配列は [suffix_array](../../../base/ds/string/suffix_array.md) が作ります。
