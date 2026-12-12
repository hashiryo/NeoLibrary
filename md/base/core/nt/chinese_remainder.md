---
title: 連立合同式 (法が互いに素でない CRT)
documentation_of: ../../neo/base/core/nt/chinese_remainder.hpp
---

法が互いに素でない連立合同式 $x \equiv r_i \pmod{m_i}$ を解きます。解が無いときは `std::nullopt` を返します。

```cpp
template <class T> constexpr std::optional<std::pair<unsigned long long, unsigned long long>>
chinese_remainder(const T* r, const T* m, int n);

template <class T> std::optional<std::pair<unsigned long long, unsigned long long>>
chinese_remainder_mod(const T* r, const T* m, int n, unsigned long long out);
```

`chinese_remainder` は、解 $x$ ($0 \le x < \mathrm{lcm}$) と $\mathrm{lcm}$ の組を返します。解が無いときと、$\mathrm{lcm}$ が $2^{64}$ 以上になるときは `std::nullopt` です ($\mathrm{lcm}$ が $2^{64}$ 以上になるのは前提違反で、assert でも止まります)。`r[i]` は負でもかまいません。`m[i] >= 1` が前提です。

`chinese_remainder_mod` は、解 $x$ と $\mathrm{lcm}$ を法 `out` で返します (Garner の形)。$\mathrm{lcm}$ がいくら大きくてもかまいません。`out >= 1` が前提です。最小の正整数解は、すべての `r[i]` が 0 のとき $\mathrm{lcm}$、それ以外は $x$ なので、呼ぶ側で組から作れます。

`T` は 64 bit 以下の整数型です。法がすべて $2^{32}$ 未満で `out` も $2^{32}$ 未満のときは、積が 64 bit に収まる道を通します。このヘッダは `using namespace std` を先に書いた翻訳単位からも読めます (内部の補助関数 `modulus` の呼び出しを修飾してあるので、`std::modulus` と名前がぶつかりません)。

`chinese_remainder` は、合同式を 1 本ずつ足します。$x \equiv x_0 \pmod L$ の解に $x \equiv r \pmod m$ を足すとき、$g = \gcd(L, m)$ で両辺を割り、$t \equiv (r - x_0)/g \cdot (L/g)^{-1} \pmod{m/g}$ として $x = x_0 + L t$ とします。$r - x_0$ が $g$ で割り切れなければ解はありません。逆元は `inv_gcd` を使います。時間は $O(n \log m)$ です。

`chinese_remainder_mod` は、$x$ を法 `out` で持つだけでは、次に足す法 $m_i$ での $r_i - x$ が作れません。そこで $x$ と $\mathrm{lcm}$ を「まだ使っていない法」それぞれで割った余りを持ち、1 本足すたびにその全部を更新します。時間は $O(n^2)$、記憶は $O(n)$ です。法の積が $2^{64}$ を超えても、多倍長整数や素因数分解を使わずに答えが法 `out` で出ます。

- 法 1 の合同式はそのまま無視できます ($r$ は 0 に直ります)。
- $n = 0$ のときは $x = 0$、$\mathrm{lcm} = 1$ です。
- 法が互いに素でない例: $x \equiv 1 \pmod 2$、$x \equiv 3 \pmod 4$ は $x \equiv 3 \pmod 4$。$x \equiv 1 \pmod 2$、$x \equiv 0 \pmod 4$ は解なし。
- 最小の正整数解: すべての $r_i$ が 0 なら $\mathrm{lcm}$、そうでなければ $x$ です。

procon-judge の yuki-187 (中華風 (Hard)、$N \le 1000$、$Y_i \le 10^9$、答えを $10^9 + 7$ で割った余り) に lib-neo.cpp が公式の 25 ケースとも通りました。同じ問題に、手書きの $10^9$ 進の多倍長で $x$ と $\mathrm{lcm}$ を厳密に持つ naive-bigint.cpp を置いてあり、2 本の答えが一致します。ほかに、法を小さくした乱択 (法 30 以下、$\mathrm{lcm} \le 2 \cdot 10^6$ の全探索と 20 万問)、$n \le 1000$ で $\mathrm{lcm}$ が $2^{64}$ を超える 3000 問 (Python の多倍長で作った期待値) で `chinese_remainder` と `chinese_remainder_mod` が一致することを確かめました (ASan と UBSan の回を含む)。
