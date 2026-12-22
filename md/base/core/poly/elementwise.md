---
title: 列の要素ごとの計算
documentation_of: ../../neo/base/core/poly/elementwise.hpp
---

列の要素ごとの計算です。[形式的冪級数](fps.md)、[多項式の割り算](poly_divmod_fast.md)、[多点評価と補間](multipoint.md)が、変換の前後で使います。

```cpp
template <bool SIMD= false, class K> void mul_index(K* out, const K* a, int n, int first, K c= K(1));
template <bool SIMD= false, class K> void div_index(K* a, int n, int first);
template <bool SIMD= false, class K> void div_each(K* a, const K* b, int n);
template <bool SIMD= false, class K> void add_sub(K* out, int n, const K* a, const K* b, const K* c);
```

- `mul_index(out, a, n, first, c)`: `out[i]` $= a_i \cdot (first + i) \cdot c$ ($0 \le i < n$) です。`out` は `a` と同じでもかまいません。
- `div_index(a, n, first)`: `a[i]` を $first + i$ で割ります。どの添字も逆元を持つことが要ります (`first` は 1 以上で、`ZMod` なら法は素数で $first + n$ 以上)。
- `div_each(a, b, n)`: `a[i]` を `b[i]` で割ります。`b` の値はどれも逆元を持つことが要ります。
- `add_sub(out, n, a, b, c)`: `out[i]` $= a_i + b_i - c_i$ です。`nullptr` を渡した列は 0 とみなします。`out` は、どれかと同じでもかまいません。

`mul_index` と `div_index` は、冪級数の微分 ($x f'$) と積分に当たります。

`SIMD` を `true` にすると、30 bit 以下の奇数を法とする `ZMod` を 8 レーンで回します。GCC の `-O2` は、`ZMod` の掛け算も、別の列と重なるかもしれない足し算と引き算も、1 要素ずつ回します。x64 では、添字の掛け算と割り算を 8 レーンにするだけで、[exp と log](fps.md) の時間が 1 割ほど縮みました (procon-judge の yosupo の 2 問、2026-12-23)。

`div_index` と `div_each` は、逆元を 1 つずつ求めません。前からの積を作り、全体の積の逆元 1 つから後ろ向きに戻します。1 要素あたりの掛け算は 4 回です。`SIMD` のときは 2,048 個ずつ、32 本の列に分けて回します。逆元の表を作らないので、余分な領域は要りません。

計算量はどれも $O(n)$ です。`div_index` と `div_each` には、逆元を求める $O(\log P)$ が加わります (`SIMD` なら 2,048 個ごと)。
