---
title: 多項式の拡張 gcd (half-gcd)
documentation_of: ../../neo/base/core/poly/poly_extgcd.hpp
---

$f x + g y = \gcd(f, g)$ を満たす $(d, x, y)$ を $O(M(n) \log n)$ で求めます。

```cpp
template <class Conv, class K> std::vector<K> poly_extgcd(const std::vector<K>& f, const std::vector<K>& g, std::vector<K>& x, std::vector<K>& y);
```

`f` と `g` は末尾の 0 を取り除いた係数の vector です (0 は空)。`x` と `y` に係数が入り、戻り値は $d = \gcd(f, g)$ です。$d$ は monic にしません ($f$ と $g$ の線形結合のまま)。`f` と `g` は空でないことが要ります。

## 中身

half-gcd の jump で、$f$ と $g$ の余りの列をまとめて進めます。

- `jump(a, b, k)` は、$\deg a > \deg b$ のときに商の行列 $R$ を返します。$R (a, b)$ の 1 行目が $\deg a - k$ 次以上、2 行目がそれ未満になるような、余りの列の続きの 2 項です。次数 $k$ の jump は、$k$ の 6 割の jump で 1 段進め、その行列を $(a, b)$ に掛けてから残りをもう 1 本の jump で進め、2 つの行列を掛けます。最初の 1 回は $k = \deg b$ で、余りの列の最後まで進めます。
- 下の段 ($k \le 32$) は、学校式の互除法です。割るたびに割る多項式の先頭係数を掛けて (逆元を取らずに) 進め、余りは定数倍されたままになります。係数の配列は固定の大きさで取り、段の中では確保をしません。
- 行列と多項式の積は、核が積を変換と積と逆変換に分けて回せるとき ([ntt.md](../convolve/ntt.md) の「変換の使い回し」) は、長さ $L$ の巡回の積 ($x^L - 1$ で折り返す) で取り、行列と多項式の変換を使い回します。本当の積の次数が $L$ 未満になるように $L$ を取るので、折り返した項は入りません。それ以外の核では範囲の積 (`convolve_range`) で取ります。
- 最後の $d$ は、余りの列の最後の 2 項の 1 つ目からそのまま取ります ($f x + g y$ を積み直しません)。

商と余りは最初の 1 回だけ `poly_divmod_fast` (Newton 法の逆数) を使い、あとは jump の中で求めます。$M(n)$ は選んだ核の速さになります。今の Library の `extgcd` (`mylib/fft/extgcd.hpp`) と同じ half-gcd で、下の段の進め方と行列の積の取り方が違います。
