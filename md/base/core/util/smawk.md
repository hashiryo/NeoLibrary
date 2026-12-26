---
title: 単調な行最小 (SMAWK)
documentation_of: ../../neo/base/core/util/smawk.hpp
---

行の最小の列が行について単調な行列の、各行の最小の列を SMAWK で求めます。`value` の評価は O(h + w) 回です。

```cpp
template <class T, class F> std::vector<int> smawk(int h, int w, const F& value);
```

`value(r, c)` は行 r 列 c の値を `T` で返します。行列は totally monotone (Monge や逆 Monge を含む) で、すべてのセルが有効であることが前提です。

有効でないセルを `T` の最大値で表せるのは、無効なセルが各行の左側だけで、どの行にも有効なセルがあるときです。右側に無効なセルがあると、最大値どうしを比べて、あとの行で要る列を落とすことがあります。そのときは [monotone_minima](monotone_minima.md) を使います。

## 使い分け

- 普段は [monotone_minima](monotone_minima.md) を使います。無効なセルのある行列も受けられ、`value` が軽ければこちらより速いです (yosupo の min_plus_convolution_convex_arbitrary で 1.9 倍)。
- こちらが速いのは、`value` の計算が重いときです。手元 (M2) で 200,000 × 200,000 の行列を解くと、`value` の中に掛け算が 5 回続くと 1.5 倍、20 回続くと 1.7 倍速くなりました。

## 中身

列を減らしながら奇数番目の行で再帰し、偶数番目の行は両隣の答えの列の間だけを見ます。列を減らす段では、同じ (行, 山の頂点) の値を覚えて 2 回目の評価を省きます。偶数番目の行の走査では、最良の値を覚えて 1 候補 1 評価にします。

評価回数は分割統治より少ないです (評価 6.25M 回 対 11.53M 回) が、1 回あたりの代金が 3〜4 倍かかります。計測では、1 候補 1 評価にした分割統治のほうが x64 の gcc と clang の両方で 1.6 倍速かったです (比較の分岐が予測しにくいためと見ています)。記録は algo-notes の notes/dp-optimization.md にあります。
