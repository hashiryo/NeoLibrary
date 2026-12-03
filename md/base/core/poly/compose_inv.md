---
title: 合成の逆
documentation_of: ../../neo/base/core/poly/compose_inv.hpp
---

$f(0) = 0$、$f'(0) \ne 0$ の $f$ に対して、$f(g) \equiv g(f) \equiv x \pmod{x^n}$ となる $g$ の先頭 $n$ 項を求めます。

```cpp
template <class Conv, class K>
std::vector<K> compose_inv(const std::vector<K>& f, int n);
```

- `compose_inv<Conv>(f, n)`: 合成の逆の先頭 $n$ 項 ($g[0] = 0$)。手間は $O(M(n) \log n)$。
- $K$ は素数体の元で、$-1/n$ 乗の指数に法を読むので `mod()` が要ります (`ZMod` なら満たします)。
- 核はテンプレート引数 `Conv` で受け、畳み込みの共通の口、核が持つ変換の口 (`dft`、`idft`、`even_dft`)、`fps::inv` / `fps::pow` に渡します。省くと既定の核になります。

## 中身

Lagrange 反転の鏡像の形

<!-- textlint-disable ja-technical-writing/max-comma -->
$$n [x^n] f(x)^i = [x^{n-i}]\, i\, (g(x)/x)^{-n} \qquad (i = 1, \dots, n)$$
<!-- textlint-enable ja-technical-writing/max-comma -->

を使います。$f$ を $f/f'(0)$ に正規化して $f = x + \cdots$ とし、$[x^m] f(x)^i$ ($m = n - 1$) を $i = 0, \dots, m$ でまとめて出します。ここが肝で、$1/(1 - y f(x))$ を $x$ について Bostan–Mori ($x \to x^2$ の半分化) で $k = 0$ になるまで割ります。剰余環の変数 $y$ の次数が $i$ を持ちます。

肝の段は、核の口に合わせて 2 本の道を持ちます。

- 核が変換の口 (`dft`、`idft`、`even_dft`) を持ち、$m \ge 32$ で $4M \le 2^{20}$ のとき ($m = n - 1$、$M$ は $m$ 以上の最小の 2 の冪): 段を変換の値のまま進めます。$P$ と $Q$ は x を下位に置いた長さ $4M$ の 1 本の配列で、1 段は `dft(4M)` を 2 本、点ごとの積 ($P$ と $Q$ の両方に $Q(-x)$ を掛ける)、`even_dft` と `idft(2M)` を 2 本ずつで済みます。x の偶奇の選択が奇数の段は、巡回の $x^{-1}$ 倍を挟んで `even_dft` で取ります。
- それ以外のとき (核に変換の口が無い、`Naive` に回る法、`ntt_friendly` でない素数、実行時の法など): 段ごとに [x の次数][y の次数] の並びを、y の次数が桁上がりしない間隔 (stride) で 1 本の配列に潰し、2 本の畳み込み (`convolve_range`) を組み直します。

どちらの道も、最後に $P(0, y)/Q(0, y)$ を `fps::inv` で出します。得られた $C(x) = \sum_i (m [x^m] f^i / i)\, x^{m-i}$ は $(g/x)^{-m}$ の先頭 $m$ 項を逆順に並べたものなので、$-1/m$ 乗 (`fps::pow`) で $g/x$ に戻し、$x$ を掛けて正規化を戻します。

出典: noshi91「合成逆関数の $O(N \log^2 N)$」<https://noshi91.hatenablog.com/entry/2024/03/16/224034>。

procon-judge の yosupo-compositional-inverse-of-formal-power-series ($N \le 8000$) と `-large` ($N \le 131072$) で、Newton 法 (合成を $f$ と $f'$ の 2 回呼ぶ形) と書き比べました。Xeon 6975P-C の x64-gcc (run 46172008852) の合計は、小さい方が 107.1 対 230.6 ms です。large は 2933.7 対 5902.3 ms で、この形が 2 倍速いです。
