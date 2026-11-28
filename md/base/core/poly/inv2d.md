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
- 核は `dft` / `idft` を持つ単独の NTT (`ntt.hpp` の `Ntt` など) をテンプレート引数で受けます。$K$ は法がコンパイル時に決まった `ZMod` です。
- $n = 1$ と $m = 1$ は 1 変数の `fps::inv` に落とします。

## 中身

全次数 $i + j$ について Newton 法 $g \leftarrow 2g - g^2 f$ を回します。$g$ が全次数 $\ell$ まで正しいとき、段の幅を $2\ell$ にすると、$2g - g^2 f$ は $\ell$ 次未満で $g$ に一致します。$g$ の台は $\ell$ 次未満なので、$\ell$ 次以上 $2\ell$ 次未満の帯では $2g = 0$ になり、そこが新しい値になります。段は $\ell$ を倍にしながら $n + m - 1$ まで進めます。

積は多変数の畳み込み (`multivariate_convolve`) を $(\min(n, 2\ell), \min(m, 2\ell))$ で切り詰めて使います。この畳み込みの添字は最初の次元が速いので、行優先の配列とは `dim` の順を入れ替えます。

procon-judge の yosupo-inv-of-formal-power-series-2d ($NM \le 500000$) で測りました。Xeon 6975P-C の x64-gcc (run 46172008852) の合計は 3943.6 ms です。
