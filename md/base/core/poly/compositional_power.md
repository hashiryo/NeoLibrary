---
title: 合成羃
documentation_of: ../../neo/base/core/poly/compositional_power.hpp
---

$f(0) = 0$、$f'(0) \ne 0$ の $f$ について、$f$ を $k$ 回合成した $f^{\langle k \rangle} \bmod x^n$ を求めます。手間は $O(n \log^2 n + \log k)$ です。

```cpp
template <class Conv, class K>
std::vector<K> compositional_power(const std::vector<K>& f, unsigned long long k, int n);
```

- `compositional_power<Conv>(f, k, n)`: $f^{\langle k \rangle} \bmod x^n$ の先頭 $n$ 項。$k = 0$ のときは $x$ を返します。
- $K$ は法 $p$ が素数の `ZMod` で、$n < p$ であることが要ります。法は `mod()` で読みます。
- 核はテンプレート引数 `Conv` で受けます。省くと、include した核のうち `K` を受け持つ既定の核になります。
- 指数 $k$ は `unsigned long long` で受けます。$a^k$ の指数には $k$ をそのまま使い、流れ $R_k$ には $k \bmod p$ を渡します。

## 中身

noya2 の解説 [形式的冪級数の合成羃](https://noya2ruler.github.io/cp-editorials/yukicoder-3885/) の第 4〜7 章の方法です。元の問題は yukicoder No.3885 General Compositional Power で、ここではその row (係数列) だけを求めます。col (指数をずらした係数列) はまだ入っていません。

$f$ と合成可換な標準形 $S$ を座標 $J$ ($f \circ J = J \circ S$) で作ると、$f^{\langle k \rangle} = J \circ S^{\langle k \rangle} \circ J^{-1}$ になります。次の順に計算します。

1. **線形化の Newton 法 (LinearStep)**: $f \circ P \equiv P \circ (ax) \pmod{x^m}$ を満たす $P$ から、$u = O(x^m)$ で $P \leftarrow P \circ (x + u)$ を更新して $\bmod x^{2m-1}$ まで進めます。$a^{i-1} = 1$ で残差が消せない次数 $i$ が現れたら、そこで止まって $g = i - 1$ とします。$n$ まで進めば $S = ax$、$J = P$ として $f^{\langle k \rangle} = P \circ (a^k x) \circ P^{-1}$ で答えが出ます。
2. **初期座標 (Seed)**: $g+1$ 次で止まったとき、$c$ と $\beta$ を求め、$f \circ J_0 \equiv J_0 \circ (aB) \pmod{x^{\min(n, 2g+2)}}$ ($B = x + cx^{g+1} + \beta x^{2g+1}$) を満たす $J_0$ を作ります。$2g+1 \ge n$ のときは $\beta = 0$ とします。
3. **流れ (Flow)**: $\rho = (g+1)/2 - \beta/c^2$、$\eta = cx^{g+1}/(1 + c\rho x^g)$ とし、$R_k = xQ(x^g)$、$W = Q^{-g}$ が $W + c\rho z \log W = 1 - gckz$ ($z = x^g$) を満たすことを使って $R_k$ を Newton 法で求めます。標準形は $S = aR_1$ です。
4. **共役の Newton 法 (Lift)**: $f \circ J \equiv J \circ S \pmod{x^m}$ の $J$ を $N = 2m - g - 1$ まで上げます。補正は $u = \eta v$、$v \circ S - v = b = h/\eta$ の形で、次数を $g$ で割った余りごとに分けます。$a^s \ne 1$ なら $v_s = (a^s e^y - 1)^{-1}(D)(\pi_s b)$、$a^s = 1$ なら $v_s = \int (y/(e^y - 1))(D)(\pi_s b)/\eta\, dx$ です。
5. **復元**: $f^{\langle k \rangle} = J \circ (a^k R_k) \circ J^{-1} \bmod x^n$ で戻します。

$F(D)(b) = \sum_i F_i D^i(b)$ は、$D(w) = \eta w'$ の係数行列の列 $Z_d$ が満たす漸化式 $Z_{d+g} = (cdy - c\rho)Z_d + b_{d+g} + c\rho b_d$ を使い、$F$ との内積 $\langle F, Z_d \rangle$ を、同じ余り $s$ の列をまとめて分割統治で求めます。右半分に渡す内積は [middle_product](../convolve/convolve.md) で作ります。

合成には [compose](compose.md) と [compose_inv](compose_inv.md) を、FPS の演算には [fps](fps.md) を使います。LinearStep、Seed、Flow、Lift と $F(D)(b)$ の分割統治は内部の名前空間に閉じています。
