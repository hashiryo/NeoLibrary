---
title: 多項式の拡張 gcd と逆元 (half-gcd)
documentation_of: ../../neo/base/core/poly/poly_extgcd.hpp
---

多項式の拡張 gcd と、多項式を法とする逆元を $O(M(n) \log n)$ で求めます。

```cpp
template <class Conv, class K> std::vector<K> poly_extgcd(const std::vector<K>& f, const std::vector<K>& g, std::vector<K>& x, std::vector<K>& y);
template <class Conv, class K> std::optional<std::vector<K>> poly_inv_mod(const std::vector<K>& f, std::vector<K> g);
```

- `poly_extgcd(f, g, x, y)`: $f x + g y = \gcd(f, g)$ を満たす $(d, x, y)$ を求めます。`x` と `y` に係数が入り、戻り値は $d = \gcd(f, g)$ です。$d$ は monic にしません ($f$ と $g$ の線形結合のまま)。`f` と `g` は 0 でないことが要ります。
- `poly_inv_mod(f, g)`: $f h \equiv 1 \pmod g$ と $\deg h < \deg g$ を満たす $h$ を返します。$f$ と $g$ が互いに素でなければ `std::nullopt` です。$g$ は 0 でないことが要ります。$g$ が定数のときは、どの多項式も 0 と合同なので $h = 0$ (空) を返します。

多項式は係数の vector で、0 は空です。`K` は体で、`Conv` は畳み込みの核です (省くと `K` の既定の核)。逆元だけが要るときは `poly_inv_mod` のほうが速くなります (行列の要素を 1 つしか求めないため)。

## 中身

half-gcd の jump で、$f$ と $g$ の余りの列をまとめて進めます。

$\deg a > \deg b$ の組 $(a, b)$ に対する次数 $k$ の jump は、余りの列を $k$ 次ぶん進める行列 $R$ を返します。$R (a, b) = (c, d)$ は余りの列の続いた 2 項で、$\deg c \ge \deg a - k > \deg d$ を満たします。最初の 1 回は $k = \deg b$ で、余りの列の最後まで進めます。

1. $(a, b)$ の上の方の係数だけを見て、次数 $k_1$ の jump で $R_1$ を作ります。
2. $R_1$ を $(a, b)$ に掛けて、進んだ先の $(c, d)$ の、残りの商に効く係数だけを求めます。
3. $(c, d)$ から残りの次数の jump で $R_2$ を作り、$R = R_2 R_1$ を返します。

$k \le 64$ の jump は、互除法をそのまま回します。余りと行列の行を定数倍したまま進めるので、途中で逆元を取りません。商の次数が 1 のときは、上の 2 つの係数を 1 回の計算で消します。残りの商に効くのは上の方の係数だけなので、進むたびに計算する範囲を狭めます。

核が変換の口を持つとき ([ntt.md](../convolve/ntt.md) の「変換の使い回し」) は、次の 3 つで変換を減らします。

- **2 冪に合わせた分け方：** $k$ が 2 冪なら $k_1 = k/2$、そうでなければ $k$ より小さい最大の 2 冪にします。どの積も長さ $k$ (を 2 冪に切り上げた長さ) の巡回の積に収まります。
- **折り返しの分離：** 2 の積は長さ $k$ より少し長いので、端が折り返して重なります。重なった分は、$(a, b)$ の下の方だけを使った積から求めて引きます。3 の積は次数が $k$ 以下で、$x^k$ の係数だけが定数項に折り返します。定数項は別に求めてあるので、引いて戻せます。
- **行列の変換の使い回し：** 行列の要素は、積の結果から作った変換を覚えておきます ([ntt_double.md](../convolve/ntt_double.md) の `lift`)。長さが倍の積に使うときは、`forward_upper` で後ろ半分だけを足します。

変換の計算は、1 回の jump で長さ $k$ の変換 16 本分ほどになります。変換を作り直して長さ $2k$ で掛けると、40 本分ほどかかります。

それ以外の核では、積を範囲の積 (`convolve_range`) で取ります。

出典: Library Checker の inv_of_polynomials の最速の写し (submission 409589、2026-11-28 と 12-22 に参照)。
