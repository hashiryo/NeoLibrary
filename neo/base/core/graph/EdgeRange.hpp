#pragma once
#include <cstddef>
#include <ranges>
#include <tuple>
#include <type_traits>
// 辺の並びを受ける口の判定 (EdgeRange)。辺の型は決め打ちせず、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも
// アルゴリズムに渡せる (vector<Edge>、vector<array<int, 2>>、vector<pair<int, int>>、メンバが 2 つの自前の struct の並び)。
// アルゴリズムはこのヘッダだけを include する。辺の型 (Edge) と入力を読むときの入れ物 (EdgeList) は EdgeList.hpp にあり、
// こちらには無いので、同じ提出にグローバルな Edge を持つライブラリを混ぜても名前がぶつからない。
//   edge_value: 要素を構造化束縛で 2 つの端点に分けられる型か。
//   EdgeRange:  番号で引ける範囲で、要素が edge_value の型の並び。int の列 (親の列など) を辺の並びと取り違えない。
namespace edge_range_internal {
// タプルの口 (std::pair、std::array、std::tuple) を持つ型の要素数。持たない型は 0。
template <class T, class= void> struct tuple_arity: std::integral_constant<std::size_t, 0> {};
template <class T> struct tuple_arity<T, std::void_t<decltype(std::tuple_size<T>::value)>>: std::integral_constant<std::size_t, std::tuple_size<T>::value> {};
// 要素を構造化束縛で 2 つの端点に分けられる型か。集約でメンバが 2 つの型 (Edge など。int 2 つで初期化できて、
// int 3 つでは初期化できない) と、要素数が 2 のタプルの口を持つ型を受ける。int や vector はどちらでもない。
template <class T> concept edge_value= (std::is_aggregate_v<T> && requires { T{int(), int()}; } && !requires { T{int(), int(), int()}; }) || tuple_arity<T>::value == 2;
}  // namespace edge_range_internal
template <class R> concept EdgeRange= std::ranges::random_access_range<R> && std::ranges::sized_range<R> && edge_range_internal::edge_value<std::ranges::range_value_t<R>>;
