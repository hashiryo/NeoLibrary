---
title: ワイルドカード一致 (速い版)
documentation_of: ../../neo/algo/count/string/wildcard_pattern_matching_fast.hpp
---

文字列 `text` の各開始位置で、長さ $|\mathit{pattern}|$ の部分文字列が `pattern` と一致するかを求めます。`text` と `pattern` の `*` は、どちらも任意の 1 文字に一致します。[wildcard_pattern_matching](wildcard_pattern_matching.md) と同じ問題を解きます。

```cpp
std::vector<bool> wildcard_pattern_matching_fast(std::string_view text, std::string_view pattern);  // 長さ |text| - |pattern| + 1
```

入力は英小文字と `*` だけで、長さはどちらも $2^{19}$ 以下です。`pattern` が `text` より長ければ空を返します。`pattern` が 32 文字以下なら $O(N + M)$ です。一般には、不一致の列挙や比較で決まる位置を線形時間で除き、残りを巡回畳み込みで確かめます ($O((N + M) \log (N + M))$)。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `String/Wildcard_Pattern_Matching.cpp` (CC0-1.0) の写しです。畳み込みには、元のファイルに同梱の NTT (Montgomery 演算、x86 の gcc と clang では AVX2) をそのまま使います。写すときに、名前空間 `sirkit` を `wildcard_fast_internal` に改名して外には包む関数だけを出し、二重読み込みの防ぎのマクロに `NEO_WILDCARD_FAST_` を付け直しました。入力の検査は `NDEBUG` のときに省きます。中のコメントと書式は元のままです。

procon-judge の CI (run 51742078958) で、同じ中身の写し (Library Checker の wildcard_pattern_matching の 422854) は、x64 (Xeon Platinum 8370C) の gcc でケースの最大 3.8 ms、[wildcard_pattern_matching](wildcard_pattern_matching.md) を使う提出は 15.2 ms でした。手元の M2 では、同梱の NTT が AVX2 を使えないので、逆に wildcard_pattern_matching のほうが 4 倍ほど速くなります (19 ms と 80 ms)。

この型を使う NeoLibrary の提出 (lib-neo-fast) は、次の回 (run 51747124932、EPYC 9V45) の gcc で 3.02 ms でした。同じ回の wildcard_pattern_matching を使う提出は 7.92 ms で、2.6 倍速くなっています。
