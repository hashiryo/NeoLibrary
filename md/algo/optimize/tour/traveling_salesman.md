---
title: 巡回セールスマン (Held–Karp) とハミルトン路
documentation_of: ../../../neo/algo/optimize/tour/traveling_salesman.hpp
---

すべての頂点をちょうど 1 度通って出発点へ戻る閉路 (巡回) の重みの和の最小と、始点と終点を決めないハミルトン路の重みの和の最小を、Held–Karp のビット DP で求めます。

```cpp
template <class T> struct TravelingSalesman {
  T cost;
  std::vector<int> order;  // 巡回の順。order[0] == 0 で、order.back() から order[0] へ戻る
};
template <class T> struct HamiltonianPath {
  T cost;
  std::vector<int> order;  // 通る順
};
template <class Dist>
std::optional<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>>
traveling_salesman(int n, const Dist& d);
template <class Dist>
std::optional<TravelingSalesman<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>>>
traveling_salesman_with_order(int n, const Dist& d);
template <class Dist>
std::optional<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>>
hamiltonian_path(int n, const Dist& d);
template <class Dist>
std::optional<HamiltonianPath<std::ranges::range_value_t<std::ranges::range_value_t<Dist>>>>
hamiltonian_path_with_order(int n, const Dist& d);
```

距離の行列 `d` (n 行 n 列、有向) を渡します。`d[i][j]` が頂点 i から頂点 j への辺の重みです。辺が無い所は `INF = std::numeric_limits<T>::max() / 4` 以上の値を入れます。重みは負でもかまいません。道の途中の和も含めて `T` に収まり、途中の和も `INF` 未満である必要があります。負の重みがあると、途中までの和が最後の和より大きくなることがあります。和が `INF` 以上になった道は、そのあとに負の重みを足しても届かないものとして扱われます。

返すのは最小のコストです。届かないときは `std::nullopt` を返します。`n = 0` と `n = 1` はコスト 0 で、`n = 1` の順は `{0}` です。

巡回は出発点を 0 に固定して返します。閉路を回しても和は変わらないので、始点を選ぶ必要はありません。

## 例

AOJ DPL_2_A の例です。0 から 1、2、3 を通って 0 へ戻る巡回の最小は 16 です。

```cpp
std::vector<std::vector<int>> d = {
    {INF, 2, INF, INF},
    {INF, INF, 3, 9},
    {1, INF, INF, 6},
    {INF, INF, 4, INF},
};
auto tour = traveling_salesman_with_order(4, d);
// tour->cost = 16、tour->order = {0, 1, 3, 2}
```

始点と終点を決めないハミルトン路の最小は 7 です (3 -> 2 -> 0 -> 1)。

```cpp
auto path = hamiltonian_path_with_order(4, d);
// path->cost = 7、path->order = {3, 2, 0, 1}
```

## 中身

`dp[S][v]` を「S の頂点をちょうど 1 度通って v で終わる道の最小」とします。S から v を外した集合 S' について、`dp[S'][u] + d[u][v]` の u についての最小が `dp[S][v]` です。S を小さい順に見れば S' は先に埋まっています。

巡回は 0 を S に入れず、0 から出て v で終わる道だけを持ちます。状態が半分になり、最後に `dp[全部][v] + d[v][0]` の最小を取ります。ハミルトン路は S にすべての頂点を入れ、1 頂点の S の dp を 0 から始め、最後に `dp[全部][v]` の最小を取ります。

u についての最小は、列 `d[u][v]` を転置して v 行に並べておき、`dp[S']` の行と並べて足して min を取ります。行の幅は 8 列 (T が 4 byte) か 4 列 (8 byte) の倍数に広げ、はみ出した所を INF にして、端数を分岐なしで読みます。整数と浮動小数点数は AVX2 (arm では SIMDe) の 8 列か 4 列ずつ、ほかの型はスカラーで回します。負の重みがあるときは、INF の所を足さないように列を選ってから足します (`INF + 負 < INF` になり、届かない所が届く扱いになるためです)。

順を返す版は、表を余分に持たず、最後の状態から `dp[S'][u] + d[u][v] == dp[S][v]` になる u を探して戻ります。足し算の順も同じなので、浮動小数点数でも等号で比べられます。

状態の数は、巡回で $2^{n-1} n$、ハミルトン路で $2^n n$ です。時間は $O(n^2 2^n)$ で、巡回はその半分です。

記憶域は、巡回で $2^{n-1} \times \lceil n / L \rceil L \times \mathrm{sizeof}(T)$、ハミルトン路で $2^n \times \lceil n / L \rceil L \times \mathrm{sizeof}(T)$ です ($L$ は 4 byte なら 8、8 byte なら 4、それ以外は 1)。`T` が 8 byte なら n = 20 で巡回が 84 MB ほど、ハミルトン路が 168 MB ほどです。`int` なら巡回が 50 MB ほど、ハミルトン路が 101 MB ほどです。n = 20 くらいまでを目安にしてください。

## 確かめたこと

順列の全探索と、n <= 8 の乱択 (int、`long long`、`double`、負の重みを含む) で、4 つの口のコストと順が一致しました。n = 1、2、辺の無い組、巡回の無い入力、重み 0、和が INF に近い大きな重みも見ています。ASan と UBSan でも同じ乱択が通りました。
