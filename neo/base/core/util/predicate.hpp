#pragma once
#include <type_traits>
// 形の決まった述語 Ge<V> (値が x 以上) と Le<V> (値が x 以下)。セグメント木の max_right と min_left に渡すと、
// 最小の木 (monoid::Min、monoid::AssignMin、monoid::AddMin) は Ge を、最大の木 (monoid::Max、monoid::AssignMax、
// monoid::AddMax) は Le を受けて、子を 16 個持つ形では段ごとに 16 個の子を AVX2 の 1 回の比較と movemask で見る
// 速い道に入る。どちらも operator() を持つので、速い道の無い構造 (汎用の SegmentTree、Fenwick など) にもそのまま
// 普通の述語として渡せ、答えは同じ条件のラムダを渡したときと変わらない。速い道に入るのは、述語の値の型が木の
// 値の型に収まるとき (同じ型か、木より狭い符号付き整数。木が long long で Ge<int> など) だけ。収まらない型は、
// 比べる型が切り詰められて黙って違う答えにならないよう、16 個の子を持つ木では組めない。
template <class V> struct Ge {
 V x;
 constexpr bool operator()(const V& m) const { return m >= x; }
};
template <class V> struct Le {
 V x;
 constexpr bool operator()(const V& m) const { return m <= x; }
};
namespace predicate_internal {
// 述語の値の型 U が木の値の型 V にそのまま収まるか。符号付き整数で V と同じ幅か狭ければ、木の中の値も x も
// 木の型でそのまま比べられる。16 個の子を持つ木の max_right と min_left が、比べる型を切り詰めないための判定に使う。
template <class U, class V> constexpr bool fits= std::is_integral_v<U> && std::is_signed_v<U> && sizeof(U) <= sizeof(V);
}

