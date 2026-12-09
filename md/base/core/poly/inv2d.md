---
title: 2 変数の形式的冪級数の逆元
documentation_of: ../../neo/base/core/poly/inv2d.hpp
---

$f(x, y)$ の $1/f$ を $\bmod (x^n, y^m)$ で求めます ($f(0, 0) \ne 0$)。

```cpp
template <class Ntt, class K>
std::vector<K> inv_2d(const std::vector<K>& f, int n, int m);
```

- $f$ と答えは行優先 ($i \cdot m + j$ が $x^i y^j$ の係数) の $n m$ 個です。手間は $O(M(nm) \log(nm))$。
- 核は `dft` / `idft` を持つ単独の NTT (`ntt.hpp` の `Ntt` など) をテンプレート引数で受けます。このヘッダは核を読まないので、核は使う側が include します。$K$ は法がコンパイル時に決まった `ZMod` です。
- $n = 1$ と $m = 1$ は 1 変数の `fps::inv` に落とします。

## 中身

行優先の平らな添字 $i = j + i \cdot m$ ($y$ が速い) は積で足し算になるので、1 変数の `fps::inv` と同じ Newton がそのまま回ります。$\mathrm{len}$ を倍にしながら、$g \leftarrow g - g(fg - 1)$ の高い側だけを足します。

積は巡回畳み込みで、クラス $\chi[i] = (i / m) \bmod 2$ の 2 本に分けて取ります (多変数の畳み込みの rank の変数の 2 次元版)。$y$ の次数が $m$ を超えた項は別のクラスに落ちるので、真の係数だけを読めば $\bmod y^m$ の切り詰めになります。

変換の長さは $\mathrm{pow2}(\mathrm{nlen})$ で済みます。折り返した項は平らな添字 $\mathrm{len}$ 未満にしか来ないので、2 回目の積の前に $[0, \mathrm{len})$ を 0 に戻せば、読む $[\mathrm{len}, \mathrm{nlen})$ は汚れません。2 回目の積の前には、真の係数 (クラス $\chi[i]$) だけを残してほかのクラスを捨てます。これを忘れると、行の先の係数が合いません。

出典: Library Checker の inv_of_formal_power_series_2d の sansen の提出 (349087) の形 (2026-11-29 に参照)。

procon-judge の yosupo-inv-of-formal-power-series-2d ($NM \le 500000$) で測りました。手元の M2 (SIMDe) で $707 \times 707$ が 86.2 ms、$53336 \times 9$ が 84.8 ms です (全次数の Newton の版は 309.7 ms と 341.7 ms)。
