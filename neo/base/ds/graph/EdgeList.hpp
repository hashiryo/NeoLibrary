#pragma once
#include <cstddef>
#include <ranges>
#include <tuple>
#include <type_traits>
#include <vector>
// 辺の列。辺は 2 つの端点 (頂点の番号) を持つ struct で、構造化束縛で [u, v] に分けられる。辺の型を決め打ちせず、
// 要素を構造化束縛で 2 つの端点に分けられる並びなら何でもアルゴリズムに渡せる (vector<Edge>、vector<array<int, 2>>、
// vector<pair<int, int>>)。EdgeList は入力を読むときの入れ物で、アルゴリズムには並び (es) だけを渡す。
//   Edge:     メンバ 2 つ (u, v)。to(x) は両端の XOR で、x が u なら v、v なら u を返す。
//   EdgeList: 頂点の数 n と辺の列 es。add_edge(u, v) は辺の番号 (0 始まり) を返す。1 始まりの入力を直す口は
//             付けない (呼ぶ側で a - 1, b - 1 とする)。
//   EdgeRange: 辺の並びを受ける口の判定。番号で引ける範囲で、要素を構造化束縛で 2 つの端点に分けられるもの。
//             int の列 (親の列など) を辺の並びと取り違えない。
struct Edge {
 int u, v;
 int to(int x) const { return u ^ v ^ x; }
};
struct EdgeList {
 int n= 0;
 std::vector<Edge> es;
 EdgeList()= default;
 explicit EdgeList(int n): n(n) {}
 EdgeList(int n, std::size_t m): n(n), es(m) {}
 int add_edge(int u, int v) {
  es.push_back({u, v});
  return int(es.size()) - 1;
 }
};
namespace edge_list_internal {
// タプルの口 (std::pair、std::array、std::tuple) を持つ型の要素数。持たない型は 0。
template <class T, class= void> struct tuple_arity: std::integral_constant<std::size_t, 0> {};
template <class T> struct tuple_arity<T, std::void_t<decltype(std::tuple_size<T>::value)>>: std::integral_constant<std::size_t, std::tuple_size<T>::value> {};
// 要素を構造化束縛で 2 つの端点に分けられる型か。集約でメンバが 2 つの型 (Edge など。int 2 つで初期化できて、
// int 3 つでは初期化できない) と、要素数が 2 のタプルの口を持つ型を受ける。int や vector はどちらでもない。
template <class T> concept edge_value= (std::is_aggregate_v<T> && requires { T{int(), int()}; } && !requires { T{int(), int(), int()}; }) || tuple_arity<T>::value == 2;
}
template <class R> concept EdgeRange= std::ranges::random_access_range<R> && std::ranges::sized_range<R> && edge_list_internal::edge_value<std::ranges::range_value_t<R>>;
