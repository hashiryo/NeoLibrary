#pragma once
#include <type_traits>
// ライブラリが受ける構造 (値の型と static 関数を並べた struct) の判定。名前は族ごとに決める。
//   Monoid:      using T と op(T, T)、ti() (演算が 1 つの族)
//   Action:      using T、using E、mp(T&, E)、cp(E&, E) (遅延セグメント木の作用)
//   ActionLen:   mp(T&, E, int) の形 (作用が区間の長さを受ける。Euler Tour Tree と部分木の遅延用)
//   Commutative: using commute (可換であることの印)
//   Group:       Monoid と inv(a) (群。逆元を持つモノイド)
// 受ける範囲は、今の SegmentTree などの std::void_t と decltype(&M::op) の特殊化と同じにする。関数を呼ぶ式
// (requires(typename M::T a) { M::op(a, a); }) では書かない。&M::op で、名前が 1 つの関数に決まることまで見る。
// 構造 M から値の型 T と作用の型 E を取り出す ValueOf と ActionOf もここに置く。M が T (E) を持たなければ、
// 値の型は M 自身 (int などの型を値として渡す口)、作用の型は char (作用なしの印) になる。
template <class M>
concept Monoid= requires {
 typename M::T;
 &M::op;
 &M::ti;
};
template <class M>
concept Action= requires {
 typename M::T;
 typename M::E;
 &M::mp;
 &M::cp;
};
template <class M, bool = Action<M>>
struct ActionLenV: std::false_type {};
template <class M>
struct ActionLenV<M, true>: std::integral_constant<bool, requires(typename M::T& v, const typename M::E& e, int len) { M::mp(v, e, len); }> {};
template <class M>
concept ActionLen= ActionLenV<M>::value;
template <class M>
concept Commutative= requires { typename M::commute; };
template <class M>
concept Group= Monoid<M> && requires(typename M::T a) { M::inv(a); };
// 構造 M の値の型。M が型 T を持てばその T、持たなければ M 自身 (int などの型を値として並べる口)。
template <class M, class= void>
struct ValueOf {
 using type= M;
};
template <class M>
struct ValueOf<M, std::void_t<typename M::T>> {
 using type= typename M::T;
};
// 構造 M の作用の型。M が型 E を持てばその E、持たなければ char (作用なしの印)。
template <class M, class= void>
struct ActionOf {
 using type= char;
};
template <class M>
struct ActionOf<M, std::void_t<typename M::E>> {
 using type= typename M::E;
};
