---
title: Alien Trick (WQS 二分探索)
documentation_of: ../../neo/algo/optimize/search/alien_trick.hpp
---

ちょうど $x$ 個を選ぶ制約つきの最小化を、1 個選ぶごとに罰金 $\lambda$ を足した、個数を制約しない最小化に置き換えて解きます。罰金つきの問題を解く関数 `solve` を渡すと、ちょうど $x$ 個のときの最適値を返します。WQS 二分探索とも呼びます。

```cpp
template <class Solve> auto alien_trick(long long x, long long lo, long long hi, const Solve& solve);
template <class Solve> auto alien_trick_real(long long x, long double lo, long double hi, int iterations, const Solve& solve);
```

`solve(λ)` は (罰金込みの最小値, それを達成する個数のひとつ) の組を返します。罰金は $f(k) + \lambda k$ の形で足します。`lo` と `hi` は、`solve(lo)` の個数が $x$ 以上、`solve(hi)` の個数が $x$ 以下になる $\lambda$ の両端です。返るのは、ちょうど $x$ 個のときの最小値 $f(x)$ です。最大化は、$f$ の符号を反転した最小化として渡します。

```cpp
// ちょうど x 個選んで最小にする。罰金 λ で個数を自由にした DP を solve に書く。
auto solve = [&](long long lam) -> std::pair<long long, long long> {
  // (罰金込みの最小値, 選んだ個数) を返す
};
long long f = alien_trick(x, -(mx + 1) * (x + 1), 1, solve);
```

## 前提

- $f(k)$ (ちょうど $k$ 個のときの最小値) が整数値で下に凸であること。
- `solve(lo).second >= x >= solve(hi).second`。$x$ が実行可能な個数の範囲に入っていることも要ります。

凸性は問題ごとに証明が要ります。証明の型は、個数の違う 2 つの解を選んだ要素の順にマージして奇数番目と偶数番目に分ける形 (選ぶ要素に全順序があるとき)、最小費用流の流量ごとの費用、重みつきマッチングの大きさごとの重み、Monge な最短路の長さなどです (AtCoder のアルゴリズム講座の Alien Trick の回が、それぞれの証明を書いています)。$f$ が整数値なら、$x$ を最適な個数のひとつにする整数の $\lambda$ が存在します。

## 同点のときの個数

罰金込みの最小値を与える個数が複数あるとき、`solve` はどれを返してもかまいません。最小の個数にそろえる必要も、最大にそろえる必要もありません。枠組みは二分の終わりに両端の $\lambda$ で答えを作るので、返す個数の選び方に依りません。片方の $\lambda$ だけで答えを復元する実装では、二分の判定と個数の tie break を対応させる必要がありますが、この口はそこを気にしなくてよい形にしています。

## λ の型と範囲

`alien_trick` は $\lambda$ を `long long` で二分します。$f$ が整数値なら整数の $\lambda$ で足りるからです。`alien_trick_real` は $\lambda$ を `long double` で二分し、`iterations` 回だけ幅を半分にして打ち切ります。費用が実数のときに使い、値も実数で返す想定です。

$\lambda$ の範囲は、`solve(lo)` の個数が $x$ 以上で `solve(hi)` の個数が $x$ 以下になるように決めます。$f$ が非減少で、階差 $f(k+1) - f(k)$ が $M$ 以下と分かっているなら、`lo = -M - 1`、`hi = 1` で足ります。$\lambda < -M$ では $f(k) + \lambda k$ が $k$ について狭義単調減少なので最大の個数が、$\lambda > 0$ では狭義単調増加なので 0 個が選ばれます。たとえば、ちょうど $x$ 個の和を最小にする問題で各要素が $A$ 以下なら、$f(k) \le x A$ から $M = x A$ とれます。$lo \cdot x$ と、罰金込みの値が `long long` に収まる範囲で決めてください。

## 中身

$\lambda$ を大きくすると選ぶ個数は減る (広義単調減少) ので、個数が $x$ をまたぐ $\lambda$ を二分します。二分の不変条件は `solve(lo).second >= x >= solve(hi).second` で、`hi = lo + 1` で終わります。$x$ を最適な個数のひとつにする整数 $\lambda^*$ は $\lambda^* \le lo$ か $\lambda^* \ge hi$ のどちらかなので、$h(\lambda) = \min_k (f(k) + \lambda k)$ として $f(x) = \max(h(lo) - lo \cdot x,\ h(hi) - hi \cdot x)$ で復元できます。両端の値は二分の途中で解いたものを使い回すので、`solve` の呼び出しは高々 $2 + \lceil \log_2 (hi - lo) \rceil$ 回です。

## 使うときの目安

- 「ちょうど $k$ 個」を DP の状態に持つと重いが、罰金つきなら状態が 1 つ減って軽い、という問題に向きます。
- 個数を返さずに $\lambda$ について Fibonacci 探索や三分探索をする形もあります。$g(\lambda) = h(\lambda) - \lambda x$ が上に凸なので同じ答えが出ますが、`solve` の呼び出しは増えます。個数が自然に取れるなら、こちらの二分のほうが軽くなります。
- 分数計画 (比の最大化) は [Dinkelbach](dinkelbach.md) のほうを使います。

procon-judge の self-alien-choose (N = 2 * 10^5 まで、10 ケース) で、この枠組みを使う提出と手書きの二分の提出が、手元 (Apple M2 Max) の 10 ケースで AC でした。algo 時間の合計は 126.6 ms と 126.4 ms で同じくらいです。個数を返さずに $\lambda$ について Fibonacci 探索をする参照実装は 57.6 ms で、内側の DP が (値, 個数) の組を持たないぶん速くなっています。枠組みのぶんは 0.2 ms です。
