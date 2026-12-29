---
title: 合成羃
documentation_of: ../../neo/base/core/poly/compositional_power.hpp
---

$f(0) = 0$、$f'(0) \ne 0$ の $f$ について、$f$ を $k$ 回合成した $f^{\langle k \rangle} \bmod x^n$ と、指数をずらした $[x^{n-1}] f^{\langle k+i \rangle}$ ($i = 0, \dots, n-1$) を求めます。手間は $O(n \log^2 n + \log k)$ です。

```cpp
template <class K, class Conv = convolve_internal::Auto>
class CompositionalPower {
 public:
  CompositionalPower(const std::vector<K>& f, int n);
  std::vector<K> power(unsigned long long k) const;
  std::vector<K> column(unsigned long long k) const;
};
template <class Conv = convolve_internal::Auto, class K>
std::vector<K> compositional_power(const std::vector<K>& f, unsigned long long k, int n);
template <class Conv = convolve_internal::Auto, class K>
std::vector<K> compositional_power_column(const std::vector<K>& f, unsigned long long k, int n);
```

- `CompositionalPower<K, Conv> cp(f, n)`: 前処理 (座標 $J$) を 1 回だけ行います。同じ型に $k$ を変えて `power` と `column` を何度でも呼べます。
- `cp.power(k)`: $f^{\langle k \rangle} \bmod x^n$ の先頭 $n$ 項。$k = 0$ のときは $x$ を返します。
- `cp.column(k)`: $[x^{n-1}] f^{\langle k+i \rangle}$ ($i = 0, \dots, n-1$) の $n$ 項。
- `compositional_power<Conv>(f, k, n)`: `CompositionalPower<K, Conv>(f, n).power(k)` を呼ぶだけの関数です。
- `compositional_power_column<Conv>(f, k, n)`: `CompositionalPower<K, Conv>(f, n).column(k)` を呼ぶだけの関数です。
- $K$ は法 $p$ が素数の `ZMod` で、$1 \le n < p$ であることが要ります。法は `mod()` で読みます。
- 核はテンプレート引数 `Conv` で受けます。省くと、include した核のうち `K` を受け持つ既定の核になります。
- 指数 $k$ は `unsigned long long` で受けます。$a^k$ の指数には $k$ をそのまま使い、流れ $R_k$ には $k \bmod p$ を渡します。
- $n = 1$ のときは $f$ を読まず、`power` も `column` も 0 を 1 つ返します。

$k$ に依らない前処理は型が持って使い回します。コンストラクタで座標 $J$ を作り、$J$ の逆関数は `power` を初めて呼んだときに、col の重み $\lambda$ と $Q_r$ は `column` を初めて呼んだときに作ります。そのため、`power` だけを使う人に col の前処理は掛かりません。`compositional_power` と `compositional_power_column` は呼ぶたびに新しい型を作るので、1 回ずつ呼ぶときの手間は前と同じです。

## 中身

noya2 の解説 [形式的冪級数の合成羃](https://noya2ruler.github.io/cp-editorials/yukicoder-3885/) の第 4〜7 章と応用 1 の方法です。元の問題は yukicoder No.3885 General Compositional Power で、`compositional_power` が row (指数を固定した係数列)、`compositional_power_column` が col (指数をずらした係数列) に当たります。

### row

$f$ と合成可換な標準形 $S$ を座標 $J$ ($f \circ J = J \circ S$) で作ると、$f^{\langle k \rangle} = J \circ S^{\langle k \rangle} \circ J^{-1}$ になります。次の順に計算します。

1. **線形化の Newton 法 (LinearStep)**: $f \circ P \equiv P \circ (ax) \pmod{x^m}$ を満たす $P$ から、$u = O(x^m)$ で $P \leftarrow P \circ (x + u)$ を更新して $\bmod x^{2m-1}$ まで進めます。$a^{i-1} = 1$ で残差が消せない次数 $i$ が現れたら、そこで止まって $g = i - 1$ とします。$n$ まで進めば $S = ax$、$J = P$ として $f^{\langle k \rangle} = P \circ (a^k x) \circ P^{-1}$ で答えが出ます。
2. **初期座標 (Seed)**: $g+1$ 次で止まったとき、$c$ と $\beta$ を求め、$f \circ J_0 \equiv J_0 \circ (aB) \pmod{x^{\min(n, 2g+2)}}$ ($B = x + cx^{g+1} + \beta x^{2g+1}$) を満たす $J_0$ を作ります。$2g+1 \ge n$ のときは $\beta = 0$ とします。
3. **流れ (Flow)**: $\rho = (g+1)/2 - \beta/c^2$、$\eta = cx^{g+1}/(1 + c\rho x^g)$ とし、標準形を $S = aR_1$ とします。$R_k$ は流れで、$R_k = xQ(x^g)$、$W = Q^{-g}$ が $W + c\rho z \log W = 1 - gckz$ ($z = x^g$) を満たすことを使って Newton 法で求められます。実装では $S$ を陽に作らず、流れの補題 $J \circ S^{\langle t \rangle} = \exp(tD)(J \circ (a^t x))$ を使います。
4. **共役の Newton 法 (Lift)**: $f \circ J \equiv J \circ S \pmod{x^m}$ の $J$ を $N = 2m - g - 1$ まで上げます。$J \circ S = \exp(D)(J \circ (ax))$ は $F(D)(b)$ の分割統治で求めます (補遺 A1)。補正は $u = \eta v$、$v \circ S - v = b = h/\eta$ の形で、次数を $g$ で割った余りごとに分けます。$a^s \ne 1$ なら $v_s = (a^s e^y - 1)^{-1}(D)(\pi_s b)$、$a^s = 1$ なら $v_s = \int (y/(e^y - 1))(D)(\pi_s b)/\eta\, dx$ です。余りごとの列の長さが 16 以下のときは、逆数と $F(D)(b)$ の内積を配列で直接計算します。
5. **復元**: $J \circ S^{\langle k \rangle}$ も $J \circ S^{\langle k \rangle} = \exp(kD)(J \circ (a^k x))$ として求め、$f^{\langle k \rangle} = (J \circ S^{\langle k \rangle}) \circ J^{-1} \bmod x^n$ で戻します。

Newton 法の精度は $n$ から逆算します。$m$ から mod $x^N$ まで進めるのに LinearStep は $m \ge \lceil (N + 1)/2 \rceil$、Lift は $m \ge \lceil (N + g + 1)/2 \rceil$ で足りるので、$N$ を $n$、$\lceil (n + 1)/2 \rceil$ と半分にしていきます。こうすると $N$ が 2 の冪をわずかに超える所がなくなり、畳み込みの長さの切り上げが抑えられます。LinearStep で目標 $T$ が $2m - 2$ の段は $M$ を 1 つ手前で打ち切ることになるので、そこで止まったときは $M = \min(2m - 1, n)$ で同じ段をやり直してから Seed に渡します。

$F(D)(b) = \sum_i F_i D^i(b)$ は、$D(w) = \eta w'$ の係数行列の列 $Z_d$ が満たす漸化式 $Z_{d+g} = (cdy - c\rho)Z_d + b_{d+g} + c\rho b_d$ を使い、$F$ との内積 $\langle F, Z_d \rangle$ を、同じ余り $s$ の列をまとめて分割統治で求めます。右半分に渡す内積は [middle_product](../convolve/convolve.md) で作ります。幅が 16 以下の区間は再帰を打ち切って直接進めます。

### col

`column` は型が持つ座標 $J$ と標準形 $S$ の係数 ($a, g, c, \rho$) を使います。$d = n - 1$、$\lambda_v = [x^d](J^{-1})^v$ とおき、$\Lambda(P) = [x^d](P \circ J^{-1}) = \sum_v \lambda_v [x^v] P$ とすると、求めたい値は $\mathrm{ans}_t = \Lambda(J \circ S^{\langle t \rangle})$ ($t = k, \dots, k+n-1$) です。

- **重み**: $\lambda_0 = 0$ で、$1 \le v \le d$ では Lagrange の反転公式から $\lambda_v = (v/d)[x^{d-v}](x/J)^d$ です。$\exp(d \log(x/J))$ を求めれば $O(d \log d)$ で得られます。
- **線形化できたとき**: $S = ax$ なので、$J \circ S^{\langle t \rangle}$ の $v$ 次係数は $a^{vt}[x^v]J$ です。そこで $P(z) = \sum_v \lambda_v [x^v]J\, z^v$ とおくと $\mathrm{ans}_t = P(a^t)$ になります。これを [geometric](geometric.md) の等比点評価で $a^k, a^{k+1}, \dots, a^{k+n-1}$ 上でまとめて求めます。点が重なっても使えます。
- **線形化が止まったとき**: $S = aR_1$ で、$R_t$ と $a^t x$ は合成可換です。$J$ を次数の余り $s$ ($0 \le s < g$) ごとに $J = \sum_s J_s$ と分けると、流れの補題から $J_s \circ S^{\langle t \rangle} = a^{st} \sum_i \frac{t^i}{i!} D^i(J_s)$ です。
- **$W_s$ の計算**: $\Lambda$ の線形性を使うと $\mathrm{ans}_t = \sum_s a^{st} P_s(t)$ と書けます。ここで $P_s(T) = \sum_i [y^i] W_s\, T^i / i!$、$W_s = \sum_j \lambda_{s+gj} Z_{s+gj}$ です。$Z_v = \sum_i ([x^v] D^i(J)) y^i$ は導分 $D(w) = \eta w'$ の係数行列の列です。同じ余り $s$ の列 $C_j = Z_{s+gj}$ は $C_{j+1} = (c(s+gj)y - c\rho) C_j + \gamma_{j+1} + c\rho \gamma_j$ ($\gamma_j = [x^{s+gj}]J$) を満たします (最終列では $A = 1$、$e = 0$)。列の重み付き和 $W_s$ は、row の $F(D)(b)$ の分割統治を転置した形で求めます。
- **列の分割統治**: 区間 $l \le j < r$ の列を $C_r = A C_l + B$、重み付き和を $\sum_{j=l}^{r-1} \lambda_{s+gj} C_j = U C_l + V$ にまとめます。左右の子からは $A = A_R A_L$ と $B = A_R B_L + B_R$ を作ります。同じく $U = U_L + U_R A_L$ と $V = V_L + U_R B_L + V_R$ です。短い区間 (幅 16 以下) は再帰を打ち切って直接進めます。
- **評価**: $Q_r(T) = \sum_s a^{sr} P_s(T)$ ($0 \le r < g$) とおくと $\mathrm{ans}_t = Q_{t \bmod g}(t)$ です。$Q_r$ は次数ごとに $P_s$ の係数を等比点評価して作ります ($g \le 64$ のときは直接足します)。$t$ のうち $t \bmod g = r$ のものは $t_0 + gx$ の形なので、$Q_r(t_0 + gx)$ に直して ([taylor_shift](taylor_shift.md))、[sample_shift](sample_shift.md) の `sample_points_eval` で $0, 1, \dots$ 上の値を求めます。$Q_r$ の長さ ($\lfloor d / g \rfloor + 1$) が 32 以下のときは Horner 法で各点を直接評価します。

`CompositionalPower` は座標 $J$ を持ち、$J^{-1}$ は `power` を初めて呼んだときに作って保持します。col の重み $\lambda$ から作る $P$ (線形化できたとき) または $Q_r$ は、`column` を初めて呼んだときに作って保持します。同じ型に $k$ を変えて問い合わせると、前処理をやり直しません。

合成には [compose](compose.md) と [compose_inv](compose_inv.md) を、FPS の演算には [fps](fps.md) を使います。LinearStep、Seed、Flow、Lift、$F(D)(b)$ の分割統治、列の重み付き和の分割統治は内部の名前空間に閉じています。
