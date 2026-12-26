---
title: 線形マトロイドのパリティ
documentation_of: ../../../neo/algo/optimize/matroid/linear_matroid_parity.hpp
---

台集合 $0, \dots, 2m-1$ が組に分かれていて (組 $i$ は $2i$ と $2i+1$)、要素 $x$ に $r$ 次元のベクトル $\boldsymbol{a}_x$ が付いているとします。体は $\mathbb{Z}/p\mathbb{Z}$ で、$p$ は奇素数です。組の集合 $S$ が独立とは、$S$ の組のベクトル $2|S|$ 本が線形独立なことです。独立になる組の数の最大を求めます。

```cpp
template <class Z> int linear_matroid_parity_size(int r, const std::vector<Z>& a, std::uint64_t seed = 0);
template <class Z> int linear_matroid_parity_size(int r, const std::vector<int>& offset, const std::vector<int>& pos, const std::vector<Z>& val, std::uint64_t seed = 0);
template <class Z> std::vector<int> linear_matroid_parity_set(int r, const std::vector<Z>& a, std::uint64_t seed = 0);
template <class Z> std::vector<int> linear_matroid_parity_set(int r, const std::vector<int>& offset, const std::vector<int>& pos, const std::vector<Z>& val, std::uint64_t seed = 0);
template <class Z> std::vector<int> linear_matroid_parity_prefix_sizes(int r, const std::vector<Z>& a, std::uint64_t seed = 0);
template <class Z> std::vector<int> linear_matroid_parity_prefix_sizes(int r, const std::vector<int>& offset, const std::vector<int>& pos, const std::vector<Z>& val, std::uint64_t seed = 0);
```

`Z` は [ZMod](../../../base/core/algebra/ZMod.md) で、法は奇素数にします。`linear_matroid_parity_size` は最大の組の数を返し、`linear_matroid_parity_set` は大きさが最大の組の番号を昇順に返します。`linear_matroid_parity_prefix_sizes` は、組を先頭から 1 つずつ足したときの最大の組の数 (長さ $m$。$i$ 番目は組 $0$ から組 $i$ までの答え) を返します。

ベクトルの渡し方は 2 通りあります。

- 密な形: `a.size() = 2mr` で、要素 $x$ のベクトルは `a[x * r]` から `a[x * r + r - 1]` までです。
- 非零の形: `offset.size() = 2m + 1` で、要素 $x$ のベクトルの非零は `(pos[j], val[j])` ($offset[x] \le j < offset[x+1]$) です。大きい $r$ でベクトルが疎なときは、こちらを使います。

## 中身

Lovász の定理により、組 $i$ の 2 本のベクトルを $\boldsymbol{a}_i, \boldsymbol{b}_i$ として、組ごとの乱数 $x_i$ を入れた交代行列

$$ M = \sum_i x_i (\boldsymbol{a}_i \boldsymbol{b}_i^T - \boldsymbol{b}_i \boldsymbol{a}_i^T) $$

を作ると、最大の組の数は $\operatorname{rank}(M) / 2$ に等しくなります。誤るのは、期待する rank の小行列式が、選んだ $x$ でどれも $0$ になったときだけです。小行列式は $x$ について $2|\text{答え}|$ 次以下なので、誤る確率は $2|\text{答え}| / p$ 以下です (Schwartz–Zippel)。$p = 998244353$ なら $10^{-6}$ ほどです。

乱数は種から splitmix64 で作り、$0$ は避けます。種に $0$ を渡すと固定の種を使うので、同じ入力には同じ答えを返します。作られた入力 (ハック) が来るかもしれない場面では、時刻などから作った種を渡してください。

組の取り出しは、組を 1 つずつ外して大きさが変わらないかを試す素朴な方法です。大きさが変わらない組は外したままにして、最後に残った組が答えです (計算量は組の数だけ rank を回して $O(m r^3)$)。大きさだけ要るときは `linear_matroid_parity_size` を使ってください。速い取り出し (Cheung–Lau–Leung の方法) は入れていません。

行列は $r \times r$ の [`Matrix`](../../../base/core/linalg/Matrix.md) で、交代行列を作ってから [`matrix_rank`](../../compute/linalg/matrix_rank.md) で rank を求めます。計算量は $O(m \cdot \mathrm{nnz}(\boldsymbol a_i) \cdot \mathrm{nnz}(\boldsymbol b_i) + r^3)$ で、メモリは $r^2$ 個です。$r = 500$ の密に近い行列の rank は、手元 (Apple M2 Max) で 7 ms ほどです。掃き出しをこのヘッダに持っていたとき (1 行ずつ要を選ぶ素朴な形) は同じ行列で 35 ms かかっていました。

`matrix_rank` は ZMod の行列を u64 で持ち、要を 8 本ずつ貯めて残りの行を 1 回だけ読み書きするので、交代行列でもそのまま使えます。法が奇数なら AVX2 の道を通ります。交代行列に限った 2 × 2 の要を使う形も試しました。遅らせた更新では要を 2 本ずつにしても残りの行の掛け算の回数が変わらないので、素朴に書いた 2 × 2 の形は $r = 500$ の 1773 の行列で 16 ms と、`matrix_rank` の 5 ms より遅くなりました。

## 前置きごとの答え

`linear_matroid_parity_prefix_sizes` は、$M$ を明示的に持ち、組を 1 つ足すたびに rank を更新します。$B$ を $M[B,B]$ が正則な添字の集合、$W = M[B,B]^{-1}$ とすると、$v$ が行空間に入るのは $v_O = -C^T W v_B$ のときです ($C = M[B,O]$、$O$ は $B$ の外)。そこで射影のずれ $\rho(v) = v_O + C^T W v_B$ を作ると、新しい組の 2 本の $\rho$ が独立なときだけ rank が 2 増えます (Schur 補の計算)。増えないときも $M$ は変わるので、$W$ は Woodbury の式で直します。増えるときは、$B$ に足す 2 つの添字を $M'$ の $B$ に関する Schur 補の非零から選び、ブロックの逆行列の式で $W$ を作り直します。

1 組あたり $O((\mathrm{nnz}(a) + \mathrm{nnz}(b)) |B| + |B| \cdot |O| + |B|^2)$ で、全体は $O(m r^2)$ です。メモリは $M$ と $W$ で $2 r^2$ 個です。`linear_matroid_parity_size` を前置きごとに $m$ 回呼ぶと $O(m r^3)$ になるので、前置きが要るときはこちらを使ってください。yukicoder 1774 の公式の 95 ケース (頂点 500、大三角 1000) が手元で 0.56 s でした。

法が小さいと、途中で $M'[B,B]$ が特異になり、`assert` で止まることがあります ($p = 7$ では起きやすいです)。1 組あたりの確率は高々 $1 / (p - 1)$ で、$p = 998244353$ なら現実にはまず起きません。止まったときは別の種を渡してください。

前置きの答えは、小さい乱択 4000 件で、前置きごとに `linear_matroid_parity_size` を呼んだ値と、同じ種で前置きごとに $M$ の rank を求め直した値の両方と一致しました。ASan と UBSan を付けた回も一致しています。

## 使い方

グラフの辺を組にする (グラフ的マトロイドのパリティ) なら、辺 $uv$ のベクトルを $e_u - e_v$ にして、非零の形で渡します。yukicoder 1773 のように三角形 (大三角) を選ぶ問題は、組を辺 $(u,v)$ と $(v,w)$ の 2 本にします。3 本目の辺 $e_w - e_u$ は 2 本の和なので、選んだ大三角の 3 辺が作るグラフの閉路が大三角だけなのは、組のベクトルが独立なのと同じです。辺を共有する 2 つの大三角は、2 本のベクトルの張る空間が重なるので、独立になりません。

```cpp
using Z = ZMod<998244353>;
std::vector<int> offset(2 * m + 1), pos;
std::vector<Z> val;
for (int i = 0; i < m; ++i) {
  // 組 i は大三角 (u, v, w) の辺 (u, v) と (v, w)
  offset[2 * i] = (int)pos.size();
  pos.push_back(u), val.push_back(Z(1));
  pos.push_back(v), val.push_back(Z(-1));
  offset[2 * i + 1] = (int)pos.size();
  pos.push_back(v), val.push_back(Z(1));
  pos.push_back(w), val.push_back(Z(-1));
}
offset[2 * m] = (int)pos.size();
int answer = linear_matroid_parity_size(n, offset, pos, val);
```

頂点ごとの上限つきの辺の選び方 (最大 b-マッチング、AtCoder ABC 482 G) は、頂点 $v$ に $A_v$ 次元の区画を割り当てます。$v$ の $k$ 本目の辺の要素には、座標 $j$ に $k^j$ を入れたベクトルを入れます。どの $A_v$ 本を選んでもヴァンデルモンドの行列式が $0$ でないので、この線形マトロイドは「頂点 $v$ の要素は $A_v$ 個まで」という分割マトロイドになります。辺の両端の要素を組にすると、最大の組の数が辺数の最大になります。

```cpp
// 頂点 v の区画は st[v] から st[v] + A[v] まで。cnt[v] は v の次の辺の番号 (k)。
const int r = st[n];
std::vector<int> offset(2 * m + 1), pos;
std::vector<Z> val;
for (int i = 0; i < m; ++i) {
  const auto [u, v] = edges[i];
  const int ku = cnt[u]++, kv = cnt[v]++;
  offset[2 * i] = (int)pos.size();
  Z pw(1);
  for (int j = 0; j < A[u]; ++j, pw *= Z(ku)) pos.push_back(st[u] + j), val.push_back(pw);
  offset[2 * i + 1] = (int)pos.size();
  pw = Z(1);
  for (int j = 0; j < A[v]; ++j, pw *= Z(kv)) pos.push_back(st[v] + j), val.push_back(pw);
}
offset[2 * m] = (int)pos.size();
int answer = linear_matroid_parity_size(r, offset, pos, val);  // 選べる辺の数の最大
```
