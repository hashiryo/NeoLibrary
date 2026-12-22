---
title: 列に添字を掛ける、添字で割る
documentation_of: ../../neo/base/core/poly/index_scale.hpp
---

列の $i$ 番目に、添字 $first + i$ を掛けるか、添字で割ります。冪級数の微分 ($x f'$) と積分に使います。

```cpp
template <bool SIMD= false, class K> void mul_index(K* out, const K* a, int n, int first, K c= K(1));
template <bool SIMD= false, class K> void div_index(K* a, int n, int first);
```

- `mul_index(out, a, n, first, c)`: `out[i]` $= a_i \cdot (first + i) \cdot c$ ($0 \le i < n$) です。`out` は `a` と同じでもかまいません。
- `div_index(a, n, first)`: `a[i]` を $first + i$ で割ります。どの添字も逆元を持つことが要ります (`first` は 1 以上で、`ZMod` なら法は素数で $first + n$ 以上)。

`SIMD` を `true` にすると、30 bit 以下の奇数を法とする `ZMod` を 8 レーンで回します。`ZMod` の掛け算は 1 要素ずつ回るので、x64 では、これだけで [exp と log](fps.md) の時間が 1 割ほど縮みました (procon-judge の yosupo の 2 問、2026-12-23)。

逆元は 1 つずつ求めません。前からの積を作り、全体の積の逆元 1 つから後ろ向きに戻します。1 要素あたりの掛け算は 4 回です。`SIMD` のときは 2,048 個ずつ、32 本の列に分けて回します。逆元の表を作らないので、余分な領域は要りません。

計算量は $O(n)$ と、逆元を求める $O(\log P)$ (`SIMD` なら 2,048 個ごと) です。
