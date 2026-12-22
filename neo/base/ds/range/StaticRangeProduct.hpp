#pragma once
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/ds/range/BlockDisjointSparseTable.hpp"
#include "neo/base/ds/range/BlockSparseTable.hpp"
#include "neo/base/ds/range/RangeMin.hpp"
#include "neo/base/core/algebra/monoid/Min.hpp"
// 静的な列の区間積の口。中の構造を、具体的な型の特殊化、宣言した法則、汎用の順に選ぶ。
//   具体的な型: 32 bit の値の monoid::Min と monoid::Max は RangeMin。RangeMin が受ける値の型は
//               std::vector<unsigned> だけなので、Min<int> は符号の bit を反転して unsigned の順序に直し、
//               Max は順序を反転して最小に読み替える (Max<int> は unsigned(x) ^ 0x7fffffff) 写しをコンストラクタで
//               当て、prod の答えを逆の写しで戻す。64 bit の型は法則の道に回す。
//   冪等:       M が using idempotent = void; を名乗れば BlockSparseTable。op(a, a) = a の印。
//   群:         M が inv と commute を名乗れば接頭辞の積。区間は inv(pre[l]) と pre[r] の積で出す。
//   汎用:       どれも無ければ BlockDisjointSparseTable。結合法則だけで使える。
// 群の道は、M::T が浮動小数点の型のときは外して汎用の道に回す。接頭辞の差を取ると桁が落ちるため。
// 区間の k 番目など、値の多重集合で決まる問いは WaveletMatrix と WaveletMatrixSum を直に使う。
namespace static_range_product_internal {
struct UseRangeMin {};
struct UseBlockSparse {};
struct UsePrefix {};
struct UseBlockDisjoint {};
// RangeMin に渡すための、順序を保つ写し。RangeMin は std::vector<unsigned> しか受けないので、32 bit の値は
// この写しを通す。Min<int> は符号の bit を反転して unsigned の順序に直し、Max<unsigned> は bit をすべて反転し、
// Max<int> は unsigned(x) ^ 0x7fffffff で順序を反転して最小に読み替える。
// どれも自分自身が逆の写しになる (f(f(x)) = x)。特殊化は 4 つだけで、ほかの型は法則の道に回す。
template <class M> struct RangeMinMap;  // 特殊化だけを置く。
template <> struct RangeMinMap<monoid::Min<unsigned>> {
 static constexpr bool identity= true;
 static unsigned map(unsigned x) { return x; }
 static unsigned unmap(unsigned x) { return x; }
};
template <> struct RangeMinMap<monoid::Min<int>> {
 static constexpr bool identity= false;
 static unsigned map(int x) { return unsigned(x) ^ 0x80000000u; }
 static int unmap(unsigned x) { return int(x ^ 0x80000000u); }
};
template <> struct RangeMinMap<monoid::Max<unsigned>> {
 static constexpr bool identity= false;
 static unsigned map(unsigned x) { return ~x; }
 static unsigned unmap(unsigned x) { return ~x; }
};
template <> struct RangeMinMap<monoid::Max<int>> {
 static constexpr bool identity= false;
 static unsigned map(int x) { return unsigned(x) ^ 0x7fffffffu; }
 static int unmap(unsigned x) { return int(x ^ 0x7fffffffu); }
};
template <class M> inline constexpr bool is_range_min_v= requires { RangeMinMap<M>::identity; };
template <class M> struct IsMin: std::bool_constant<is_range_min_v<M>> {};
// M で選ばれる構造の札。static_assert で振り分けを見るために外から読めるようにしてある。
template <class M> struct Choice {
 using type= std::conditional_t<IsMin<M>::value, UseRangeMin,
  std::conditional_t<Idempotent<M>, UseBlockSparse,
   std::conditional_t<Commutative<M> && Group<M> && !FloatingValue<M>, UsePrefix, UseBlockDisjoint>>>;
};
template <class M> using ChoiceType= typename Choice<M>::type;
// モノイドの M を、札の構造で持つ。prod だけを出す。
template <class M, class Choice> class Storage;
template <class M> class Storage<M, UseRangeMin> {
public:
 using element_type= typename M::T;
 explicit Storage(const std::vector<element_type>& a): rm(prepare(a)) {}
 [[gnu::always_inline]] element_type prod(int l, int r) const { return RangeMinMap<M>::unmap(rm.min(l, r)); }
private:
 // 写しが要らない型は、渡された列をそのまま RangeMin に渡す (コピーしない)。
 static decltype(auto) prepare(const std::vector<element_type>& a) {
  if constexpr(RangeMinMap<M>::identity) return (a);
  else {
   std::vector<unsigned> b(a.size());
   for(std::size_t i= 0; i < a.size(); ++i) b[i]= RangeMinMap<M>::map(a[i]);
   return b;
  }
 }
 RangeMin rm;
};
template <class M> class Storage<M, UseBlockSparse> {
public:
 using element_type= typename M::T;
 explicit Storage(const std::vector<element_type>& a): st(a) {}
 [[gnu::always_inline]] element_type prod(int l, int r) const { return st.prod(l, r); }
private:
 BlockSparseTable<M> st;
};
template <class M> class Storage<M, UsePrefix> {
public:
 using element_type= typename M::T;
 explicit Storage(const std::vector<element_type>& a): pre(a.size() + 1, M::ti()) {
  for(std::size_t i= 0; i < a.size(); ++i) pre[i + 1]= M::op(pre[i], a[i]);
 }
 [[gnu::always_inline]] element_type prod(int l, int r) const { return M::op(M::inv(pre[l]), pre[r]); }
private:
 std::vector<element_type> pre;
};
template <class M> class Storage<M, UseBlockDisjoint> {
public:
 using element_type= typename M::T;
 explicit Storage(const std::vector<element_type>& a): st(a) {}
 [[gnu::always_inline]] element_type prod(int l, int r) const { return st.prod(l, r); }
private:
 BlockDisjointSparseTable<M> st;
};
template <class M> class Product: public Storage<M, ChoiceType<M>> {
 using Base= Storage<M, ChoiceType<M>>;
public:
 using element_type= typename Base::element_type;
 explicit Product(const std::vector<element_type>& a): Base(a) {}
};
}  // namespace static_range_product_internal
// 列から作り、prod(l, r) で T を返す。
template <class M> using StaticRangeProduct= static_range_product_internal::Product<M>;
