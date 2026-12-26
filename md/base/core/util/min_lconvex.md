---
title: L 凸な関数の最小 (座標ごとの山登り)
documentation_of: ../../neo/base/core/util/min_lconvex.hpp
---

L 凸な f の最小を、座標を alpha ずつ動かす山登りで求めます。alpha は改善しなくなるまで半分にしていきます。

```cpp
template <class TD, class TR, class F> std::pair<TR, std::vector<TD>> min_lconvex(const F& f, std::vector<TD> x, TD alpha);
```

返すのは (f の最小値, その x) です。各段で 2^n 通りの部分集合を試すので、座標の数は 30 程度までを想定します。

f は L 凸な関数で、すべての座標に同じ数を足しても値が変わらないことを前提にします。L 凸とは、座標ごとの最大 $x \vee y$ と最小 $x \wedge y$ について $f(x) + f(y) \ge f(x \vee y) + f(x \wedge y)$ が成り立つことです。1 変数の凸関数 $\varphi_i$、$\psi_{ij}$ を使った $\sum \psi_{ij}(x_i - x_j)$ がこの形です。$\sum \varphi_i(x_i)$ のように、全体をずらすと値が変わる関数は、座標 $x_0$ を 1 つ足して $\varphi_i(x_i - x_0)$ に直すと使えます (求める点は $x_i - x_0$)。前提を満たさない関数を渡すと、最小に届かないことがあります。

## 使い方

```cpp
std::vector<long long> x(n, 0);
auto [value, best] = min_lconvex<long long, long long>(f, x, 1LL << 30);
```
