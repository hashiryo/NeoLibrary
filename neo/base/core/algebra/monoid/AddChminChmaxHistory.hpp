#pragma once
#include <limits>
#include <type_traits>
// 区間加算、区間 chmin、区間 chmax と、区間の和、最大、最小、区間の歴史最大のモノイド
// monoid::AddChminChmaxHistory<V> (Segment Tree Beats)。V は 64 bit 以下の符号付き整数。
// 値は {sum, max, min, history_max} で、sum は long long、max と min と history_max は V。history_max は、
// 値を書き換える操作のたびに各位置の値を max で重ねたもので、はじめの値も含む。
// 作用は {lb, ub, add} で、x -> min(max(x, lb), ub) + add。chmin(x)、chmax(x)、add(x) で作り、1 回に 1 つを渡す。
// 速い木は neo/base/ds/range/segtree/ChminChmaxAddHistory.hpp にあり、このヘッダは読まない。
// mp と cp は置かない。作用の履歴は作用の列の順に依るので、1 つの作用に合成して表せない。
namespace monoid {
template <class V> struct AddChminChmaxHistory {
 using commute= void;
 static_assert(std::is_integral_v<V> && std::is_signed_v<V> && sizeof(V) <= 8, "V は 64 bit 以下の符号付き整数");
 struct T {
  long long sum;
  V max, min, history_max;
  T()= default;
  constexpr T(long long s, V mx, V mn, V h): sum(s), max(mx), min(mn), history_max(h) {}
  // 1 要素の値。
  constexpr T(V x): sum(x), max(x), min(x), history_max(x) {}
  constexpr bool operator==(const T&) const= default;
 };
 struct E {
  V lb, ub, add;
 };
 static constexpr E chmin(V x) { return {std::numeric_limits<V>::lowest(), x, 0}; }
 static constexpr E chmax(V x) { return {x, std::numeric_limits<V>::max(), 0}; }
 static constexpr E add(V x) { return {std::numeric_limits<V>::lowest(), std::numeric_limits<V>::max(), x}; }
 static constexpr T ti() { return {0, std::numeric_limits<V>::lowest(), std::numeric_limits<V>::max(), std::numeric_limits<V>::lowest()}; }
 static constexpr T op(const T& a, const T& b) {
  return {a.sum + b.sum, a.max < b.max ? b.max : a.max, b.min < a.min ? b.min : a.min, a.history_max < b.history_max ? b.history_max : a.history_max};
 }
};
}
