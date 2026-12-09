#pragma once
#include <type_traits>
#include "neo/base/core/algebra/PlusTimes.hpp"
#include "neo/base/core/algebra/monoid/Additive.hpp"
// ライブラリが構造を受ける場所 (Matrix や SquareMatrix のテンプレート引数) に書かれた型を、構造に読み替える。
// X が値の型 T を持つなら、X は構造 (値の型と static 関数を並べた struct) そのもの。持たないなら演算子つきの型
// (int、double、ZMod など) で、PlusTimes<X> (普通の + と ×) の略記として扱う。値を持つ struct (T が自分自身) も構造。
template <class X, class = void> struct StructureOf { using type= PlusTimes<X>; };
template <class X> struct StructureOf<X, std::void_t<typename X::T>> { using type= X; };
template <class X> using structure_of= typename StructureOf<X>::type;
// 群を受ける場所に書かれた型の読み替え。G が値の型 T を持つなら G を群そのものとして、持たないなら数の型とみなし、
// 加法の群 monoid::Additive<PlusTimes<G>> として扱う。ポテンシャル付き union-find が使う。
template <class G, class = void> struct GroupOf { using type= monoid::Additive<PlusTimes<G>>; };
template <class G> struct GroupOf<G, std::void_t<typename G::T>> { using type= G; };
namespace structure_internal {
// bool は演算子つきの型だが、+ が論理和で群にならないので、xor の群として読む (今の Library の
// UnionFind_Potentialized<bool> と同じ)。
struct XorBool {
 using T= bool;
 using commute= void;
 static T ti() { return false; }
 static T op(T a, T b) { return a != b; }
 static T inv(T a) { return a; }
};
}  // namespace structure_internal
template <> struct GroupOf<bool> { using type= structure_internal::XorBool; };
