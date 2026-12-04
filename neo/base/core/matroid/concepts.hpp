#pragma once
#include <concepts>
#include <vector>
// マトロイドの型が持つ操作の判定。算法は、この判定で持っている操作だけを使う道を選ぶ。
//   Independence: size()、build(I)、can_add(x)。型はどれもこれを持つ (台集合の大きさと、独立集合 I への要素の追加の判定)。
//   Exchange:     can_exchange(y, x)。y が I にあり x が I に無いとき、I - y + x が独立かを答えられる型が持つ。
//   Circuit:      circuit(x, f)。I + x が独立でないとき、I + x のただ 1 つの閉路に入る I の要素 y ごとに f(y) を呼べる
//                 型が持つ。
//   Incremental:  add(x)。独立と分かっている要素を、中の構造を作り直さずに足せる型が持つ (足したあと次の build まで、
//                 can_add だけを正しく保つ)。Add という名前は、遅延セグメント木の作用に提出が struct Add と付けることが
//                 多く、その提出がこのヘッダを読むと名前がぶつかって CE になるので使わない。
//   Decremental:  erase(x)。I に入っている要素を、中の構造を作り直さずに外せる型が持つ (外したあと can_add、
//                 can_exchange、circuit はそのまま正しい)。
//   Updatable:    add と erase の両方を持ち、どちらのあとも次の build を待たずに can_add、can_exchange、circuit が
//                 正しい型が持つ (Incremental の約束より強い。算法はこのとき build を全部省く)。
// 名前は、代数の構造の判定 (neo/base/core/algebra/concepts.hpp の Monoid、Group、Commutative) と同じく、性質の名前を
// 並べた形にしている。マトロイドの用語の base (基) は、algorithm の土台と紛れるので使わない。
// 判定は呼ぶ式で書く。circuit は template、add は型によって引数の形が変わりうるので、algebra/concepts.hpp の &M::op の形
// (名前が 1 つの関数に決まることを見る) は使えない。
template <class M>
concept Independence= requires(M& m, const std::vector<int>& I, int x) {
 { m.size() } -> std::convertible_to<int>;
 m.build(I);
 { m.can_add(x) } -> std::convertible_to<bool>;
};
template <class M>
concept Exchange= Independence<M> && requires(M& m, int y, int x) {
 { m.can_exchange(y, x) } -> std::convertible_to<bool>;
};
template <class M>
concept Circuit= Independence<M> && requires(M& m, int x) { m.circuit(x, [](int) {}); };
template <class M>
concept Incremental= Independence<M> && requires(M& m, int x) { m.add(x); };
template <class M>
concept Decremental= Independence<M> && requires(M& m, int x) { m.erase(x); };
template <class M>
concept Updatable= Incremental<M> && Decremental<M>;
