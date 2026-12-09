---
title: 接続行列の方程式 A x = b
documentation_of: ../../neo/algo/compute/graph/incidence_matrix_equation.hpp
---

有向グラフの接続行列 $A$ について $A x = b$ を解きます。解が無ければ空の列を返します。

```cpp
template <EdgeRange Es, class T>
std::vector<T> incidence_matrix_equation(int n, const Es& es, std::vector<T> b);
```

頂点は 0 から n - 1 の番号で、`es` は有向辺の列です。辺 i は `es[i]` の `[0]` から `[1]` への向きで、$A$ の列 i は頂点 `[1]` に +1、頂点 `[0]` に -1 を持ちます。つまり $(A x)_v$ は、v に入る辺 (v が `[1]` の辺) の x の和から、v から出る辺 (v が `[0]` の辺) の x の和を引いたものです。`es` は [EdgeRange](../../../base/core/graph/EdgeRange.md) を満たす並びなら何でも渡せます (`std::vector<std::array<int, 2>>`、`std::vector<std::pair<int, int>>`、メンバが 2 つの自前の struct の並び)。多重辺と自己ループがあってもかまいません。

`T` は環の元の型で、整数、`bool` (GF(2))、[ZMod](../../../base/core/algebra/ZMod.md) などを渡せます。`b` は長さ n で、関数の中で書き換えるので値で受け取ります。

返す列は長さ m で、解が無ければ空です。解が複数あるときは、DFS で作った全域森の辺だけに流し、森にない辺を 0 にした 1 つを返します。辺の向きを逆にした x も別の解になるので、答えが 1 つに決まらない問題では、どれを返すかを問題の側で決めます。頂点と辺の数の和に比例する時間で解けます。

```cpp
std::vector<std::array<int, 2>> es = {{0, 1}, {1, 2}};
// x = {1, 2} のとき A x = {-1, -1, 2}
incidence_matrix_equation(3, es, std::vector<long long>{-1, -1, 2});  // {1, 2}
```

## 中身

各連結成分で DFS をして全域森を作り、葉から根へ解きます。頂点に残っている b を、その頂点に下りた森の辺の x にして、根の側の b に足します。森の辺に流せば、どの頂点の式も満たされます。根に残った b が 0 でなければ解が無いので、空の列を返します。解があるかどうかは、連結成分ごとの b の和が 0 か (GF(2) なら 1 の数の偶奇) と同じです。

隣接は、`adjacency.hpp` の `adjacency_edge` が、辺の列から、頂点ごとに接する辺の番号を辺の番号の昇順に並べた CSR として組みます。自己ループの辺は、その頂点の式に +x と -x で入るので、解には効きません (GF(2) でも同じです)。

procon-judge の atcoder-abc155-f、agc035-b (どちらも GF(2)、raw) がこの関数を使います。今の Library の版と同じ答えを返すことを、乱択 300 通り (n = 0 と 1、森、閉路、非連結、多重辺、自己ループ、整数と GF(2)) で確かめました。
