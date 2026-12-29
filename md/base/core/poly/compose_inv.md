---
title: 合成の逆
documentation_of: ../../neo/base/core/poly/compose_inv.hpp
---

$f(0) = 0$、$f'(0) \ne 0$ の $f$ に対して、$f(g) \equiv g(f) \equiv x \pmod{x^n}$ となる $g$ の先頭 $n$ 項を求めます。

```cpp
template <class Conv, class K>
std::vector<K> compose_inv(const std::vector<K>& f, int n);
```

- `compose_inv<Conv>(f, n)`: 合成の逆の先頭 $n$ 項 ($g[0] = 0$)。手間は $O(M(n) \log n)$。`f[0] = 0` が要り、$n \ge 2$ なら `f[1] != 0` も要ります。
- $K$ は素数体の元で、$-1/(n-1)$ 乗の指数に法を読むので `mod()` が要ります (`ZMod` なら満たします)。$n$ は 1 以上、法以下であることが要ります。
- 核はテンプレート引数 `Conv` で受けます。省くと既定の核になります。

## 中身

$f$ を $f'(0)$ で割って $f = x + \cdots$ とし、$m = n - 1$ と置いて、Lagrange 反転の鏡像の形

<!-- textlint-disable ja-technical-writing/max-comma -->
$$m [x^m] f(x)^i = [x^{m-i}]\, i\, (g(x)/x)^{-m} \qquad (i = 1, \dots, m)$$
<!-- textlint-enable ja-technical-writing/max-comma -->

を使います。

1. 左辺の $[x^m] f(x)^i$ を、[power projection](compose.md) で全部の $i$ についてまとめて求めます。
2. 右辺から $(g/x)^{-m}$ の先頭 $m$ 項が分かります。
3. それを $-1/m$ 乗 ([fps::pow](fps.md)) して $g/x$ に戻し、$x$ を掛けて、最初の正規化を戻します。

出典: noshi91「合成逆関数の $O(N \log^2 N)$」<https://noshi91.hatenablog.com/entry/2024/03/16/224034>。

procon-judge の yosupo-compositional-inverse-of-formal-power-series ($N \le 8000$) と `-large` ($N \le 131072$) で、Newton 法 (合成を $f$ と $f'$ の 2 回呼ぶ方法) と書き比べて、この方法を選びました。
