#pragma once
#include <concepts>
#include <type_traits>
// ライブラリが受ける構造 (値の型と static 関数を並べた struct) の判定。名前は族ごとに決める。
//   Semigroup:    using T と op(T, T) (単位元の要らない族。SparseTable など)
//   Monoid:       Semigroup と ti() (演算が 1 つの族)
//   Evaluable:    static eval(const T&, const X&) (T の値 f を X の値 x に当てる。SegmentTree と PathProduct の prod_eval)
//   Action:       using T、using E、mp(T&, E)、cp(E&, E) (遅延セグメント木の作用)
//   ActionLen:    mp(T&, E, int) の形 (作用が区間の長さを受ける)
//   ActionMayFail: mp が bool を返す形 (作用が節に収まらなかったら偽。Segment Tree Beats)
//   Commutative:  using commute (可換であることの印)
//   CpCommutative: using cp_commute (作用の合成 cp が可換であることの印)
//   Idempotent:   using idempotent (冪等であることの印。op(a, a) = a)
//   Group:        Monoid と inv(a) (群。逆元を持つモノイド)
//   Semiring:     using T と zero()、one()、add(T, T)、mul(T, T) (半環)
//   Ring:         Semiring と sub(T, T) (環)
//   FloatingValue: using T の T が浮動小数点の型 (T を持たなければ偽)
// 受ける範囲は、今の SegmentTree などの std::void_t と decltype(&M::op) の特殊化と同じにする。関数を呼ぶ式
// (requires(typename M::T a) { M::op(a, a); }) では書かない。&M::op で、名前が 1 つの関数に決まることまで見る。
// Evaluable だけは値の型 X ごとに M::eval(f, x) を呼べるかを見るので、呼ぶ式で書く (SegmentTree と PathProduct の
// prod_eval の static_assert と同じ範囲を受ける)。
// 構造 M から値の型 T と作用の型 E を取り出す ValueOf と ActionOf もここに置く。M が T (E) を持たなければ、
// 値の型は M 自身 (int などの型を値として渡す口)、作用の型は char (作用なしの印) になる。
// 作用を当てる呼び方 (mp の 4 つの形) は apply_action にそろえる。偽を返したら節に収まらなかった (Beats)。
template <class M>
concept Semigroup= requires {
 typename M::T;
 &M::op;
};
template <class M>
concept Monoid= Semigroup<M> && requires {
 &M::ti;
};
// M::T の値 f を X の値 x に当てる static な eval(f, x) を持つか。
template <class M, class X>
concept Evaluable= requires(const typename M::T& f, const X& x) { M::eval(f, x); };
template <class M>
concept Semiring= requires {
 typename M::T;
 &M::add;
 &M::mul;
 &M::zero;
 &M::one;
};
template <class M>
concept Ring= Semiring<M> && requires {
 &M::sub;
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
concept ActionMayFail= Action<M> && (
    requires(typename M::T& v, const typename M::E& e) { { M::mp(v, e) } -> std::same_as<bool>; } ||
    requires(typename M::T& v, const typename M::E& e, int len) { { M::mp(v, e, len) } -> std::same_as<bool>; });
// 作用 mp の 4 つの形 (bool を返す Beats の 2 つと void の 2 つ、長さつきと長さなし) をそろえて呼ぶ。偽を返したら
// 作用が節に収まらなかったので、呼ぶ側は子へ下りて作り直す (葉では必ず真を返すこと)。Len は区間の長さの型。
template <class M, class Len= int>
bool apply_action(typename M::T& v, const typename M::E& x, Len len) {
 if constexpr(ActionMayFail<M>) {
  if constexpr(ActionLen<M>) return M::mp(v, x, len);
  else return M::mp(v, x);
 } else {
  if constexpr(ActionLen<M>) M::mp(v, x, len);
  else M::mp(v, x);
  return true;
 }
}
// 要素が 1 つも無いかもしれない節 (木の辺だけを持つ節など) に作用を当てる。長さを受けない作用は、要素が無ければ当てない
// (最小値の ti() に加算すると、桁あふれするか、ti() でなくなる)。長さを受ける作用は、長さ 0 で値を変えないこと。
template <class M>
void apply_action_nonempty(typename M::T& v, const typename M::E& x, int len) {
 if constexpr(!ActionLen<M>)
  if(!len) return;
 apply_action<M>(v, x, len);
}
template <class M>
concept Commutative= requires { typename M::commute; };
template <class M>
concept CpCommutative= requires { typename M::cp_commute; };
template <class M>
concept Idempotent= requires { typename M::idempotent; };
template <class M>
concept Group= Monoid<M> && requires(typename M::T a) { M::inv(a); };
// M::T が浮動小数点の型か。M が型 T を持たない (int などの型を値として渡す口) ときは偽。
template <class M, class= void>
struct FloatingValueV: std::false_type {};
template <class M>
struct FloatingValueV<M, std::void_t<typename M::T>>: std::is_floating_point<typename M::T> {};
template <class M>
concept FloatingValue= FloatingValueV<M>::value;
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
