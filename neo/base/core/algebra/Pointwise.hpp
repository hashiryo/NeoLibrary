#pragma once
#include <cstddef>
#include <tuple>
#include <utility>
// tuple の成分ごとの四則。Pointwise<Ks...> は Ks... を成分に持つ tuple で、+、-、*、/ とその複合代入を成分ごとに行う。
// 1 つの値から作ると、全成分をその値で埋める。成分には四則の閉じた型 (ZMod など) を並べる。
// 今の Library の Pointwise と同じ口 (tuple を継承し、N と Self を持つ)。
template <class... Ks> struct Pointwise: std::tuple<Ks...> {
 static constexpr int N= sizeof...(Ks);
 using Self= Pointwise;
 using std::tuple<Ks...>::tuple;
 // 1 つの値で全成分を埋める。
 template <class T> [[gnu::always_inline]] Pointwise(const T& v) { fill(v, std::make_index_sequence<N>()); }
 template <class T, std::size_t... I> [[gnu::always_inline]] void fill(const T& v, std::index_sequence<I...>) { (void(std::get<I>(*this)= v), ...); }
 template <std::size_t... I> [[gnu::always_inline]] void add_assign(const Self& r, std::index_sequence<I...>) { ((std::get<I>(*this)+= std::get<I>(r)), ...); }
 template <std::size_t... I> [[gnu::always_inline]] void sub_assign(const Self& r, std::index_sequence<I...>) { ((std::get<I>(*this)-= std::get<I>(r)), ...); }
 template <std::size_t... I> [[gnu::always_inline]] void mul_assign(const Self& r, std::index_sequence<I...>) { ((std::get<I>(*this)*= std::get<I>(r)), ...); }
 template <std::size_t... I> [[gnu::always_inline]] void div_assign(const Self& r, std::index_sequence<I...>) { ((std::get<I>(*this)/= std::get<I>(r)), ...); }
 [[gnu::always_inline]] Self& operator+=(const Self& r) {
  add_assign(r, std::make_index_sequence<N>());
  return *this;
 }
 [[gnu::always_inline]] Self& operator-=(const Self& r) {
  sub_assign(r, std::make_index_sequence<N>());
  return *this;
 }
 [[gnu::always_inline]] Self& operator*=(const Self& r) {
  mul_assign(r, std::make_index_sequence<N>());
  return *this;
 }
 [[gnu::always_inline]] Self& operator/=(const Self& r) {
  div_assign(r, std::make_index_sequence<N>());
  return *this;
 }
 [[gnu::always_inline]] Self operator+(const Self& r) const {
  Self ret= *this;
  ret+= r;
  return ret;
 }
 [[gnu::always_inline]] Self operator-(const Self& r) const {
  Self ret= *this;
  ret-= r;
  return ret;
 }
 [[gnu::always_inline]] Self operator*(const Self& r) const {
  Self ret= *this;
  ret*= r;
  return ret;
 }
 [[gnu::always_inline]] Self operator/(const Self& r) const {
  Self ret= *this;
  ret/= r;
  return ret;
 }
};
