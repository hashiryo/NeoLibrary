---
title: ZMod の値の列の内積
documentation_of: ../../neo/base/core/algebra/dot.hpp
---

`ZMod<M>` ($1 \le M < 2^{30}$) の値の列 2 本の内積を、還元を 16 個ずつに遅らせて求めます。行列の積の各行と列の内積のように、同じ長さの列の内積を何度も取るときに使います。

```cpp
template <class Z> requires is_zmod_v<Z> Z dot(const Z* a, const Z* b, std::size_t n);
template <class Z> requires is_zmod_v<Z> Z dot(const std::vector<Z>& a, const std::vector<Z>& b);
```

`dot(a, b, n)` は $\sum_{k=0}^{n-1} a_k b_k$ を返します。`Z` は法が定数の `ZMod<M>` でも、実行時に法を決める `ZMod<0>` でも使えます。計算量は $O(n)$ です。`dot(vector, vector)` は、2 本の長さが違うと assert で止まります。

幾何の `dot(Point, Point)` (`neo/base/core/geo/Point.hpp`) とは別の多重定義です。引数の型が違うので、どちらも読み込んで両方を呼べます。

## 中身

入口でどちらの値も `val()` で $M$ 未満に直してから、積を 16 個ずつ `unsigned long long` にため、最後に `ZMod` の整数からの変換で 1 回だけ還元します。

`ZMod` は値を $2M$ 未満で持つ (Barrett の冗長な表現) ので、そのままでは 16 個ためられません ($4M^2 \times 16$ があふれます)。$M < 2^{30}$ なら $M$ 未満の値の積 16 個は `unsigned long long` に収まるので ($(M-1)^2 \times 16 < 2^{64}$)、呼ぶ側に値の約束は課さず、関数の中で $M$ 未満に直します。最後の還元は `ZMod` の整数からの変換に任せます。法が実行時なら Barrett の還元で、法が定数ならコンパイラが割り算を掛け算とシフトに直した `%` です。

16 個の積和は、x86_64 の clang が AVX2 の `vpmuludq` と `vpaddq` にベクトル化します (`-arch x86_64 -march=x86-64-v3` の `-S` で確認)。`val()` の $M$ 未満に直す所も、`vpmaxud`、`vpcmpeqd`、`vpand`、`vpsubd` の 4 命令ずつに展開されます。

## 速さ

procon-judge の self/modulo-dot の 4 環境で測りました (2026-12-16 の run 49776040247、x64 は Xeon Platinum 8370C、arm は Neoverse-N2)。1 積ずつ演算子で還元する書き方 (`ZMod` の `operator*` と `+=`) に比べて、runtime-30 と static-998244353 で、x64-gcc が 3.8 倍と 3.9 倍、x64-clang が 6.6 倍と 3.3 倍、arm-gcc が 2.8 倍と 2.7 倍、arm-clang が 3.2 倍と 2.6 倍です。

同じ 16 個ずつの遅延の還元を書いた barrett_lazy16 に比べると、x64 で 1.5〜1.6 倍、arm で 2.0〜2.4 倍の時間がかかります。barrett_lazy16 は使う側が $M$ 未満の値を渡すことを約束する提出で、この関数は入口で `val()` を通す分だけ余計に掛かるためです。値を $2M$ 未満のままためると 4 個しか入らないので (同じ問題の barrett_lazy4 は x64-gcc で 80.3 ms と 88.0 ms)、入口で直して 16 個ためる方が速くなります。
