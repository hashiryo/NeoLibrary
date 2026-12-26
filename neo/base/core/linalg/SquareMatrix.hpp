#pragma once
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/algebra/structure.hpp"
// 大きさを型で決める N × N の行列。std::array に行優先で持つ (a[i * N + j] が i 行 j 列) ので、セグメント木の要素にしても
// ヒープを使わず、N が定数なので内側のループが展開される。テンプレート引数 X は構造の場所で、Matrix と同じく
// neo/base/core/algebra/structure.hpp の読み替えで構造 M を決める。要素の型は M::T。引き算 (sub) とスカラー倍は、構造が
// それを持つときだけ使える。要素の型が ZMod なら、積の成分ごとに N 個の積を u64 の和にためて 1 回だけ還元する。値は表現のまま
// (2M 未満) 掛け、和が u64 を溢れうるとき (法が 2^30 に近いと N > 4) だけ M 未満に直してから掛ける。さらに N > 16 なら、
// 17 個目からは 8 段ごとに和の 2^32 の位を 2^32 mod M に掛けて畳む。procon-judge の atcoder-abc246-h の zmod_fixed_acc を
// 写したもので、積と和のたびに還元する形の 1.6 倍 (x64-gcc) と 1.9 倍 (x64-clang) の速さだった。
namespace square_matrix_internal {
// 法は neo/base/core/algebra/ZMod.hpp の zmod_mod_v。ZMod でなければ -1。
template <class T> struct mod_param: std::integral_constant<int, zmod_mod_v<T>> {};
// ZMod の値を表現のまま (2M 未満) 読む。
template <class Z> constexpr unsigned raw(Z x) { return std::bit_cast<unsigned>(x); }
// 表現のまま (2M 未満) の値どうしの積を、いくつまで u64 に足せるか。ZMod<0> は法が 2^30 未満なので 4。
template <class Z> constexpr unsigned long long raw_terms() {
 constexpr unsigned long long M= mod_param<Z>::value;
 if constexpr(M == 0) return 4;
 else return ~0ull / ((2 * M - 1) * (2 * M - 1));
}
// sum_k x[k] y[k s] を、還元を 1 回で。L は項の数、x と y は Z の配列で、y は s 個おきに読む。
template <class Z, int L, int S> constexpr Z dot(const Z* x, const Z* y) {
 using u64= unsigned long long;
 if constexpr(L <= raw_terms<Z>()) {
  u64 t= 0;
  for(int k= 0; k < L; ++k) t+= u64(raw(x[k])) * raw(y[k * S]);
  return Z(t);
 } else if constexpr(L <= 16) {
  u64 t= 0;
  for(int k= 0; k < L; ++k) t+= u64(x[k].val()) * y[k * S].val();
  return Z(t);
 } else {
  const u64 R= (u64(1) << 32) % Z::mod();
  u64 t= 0;
  for(int k= 0; k < L; ++k) {
   t+= u64(x[k].val()) * y[k * S].val();
   if(k >= 15 && (k & 7) == 7 && k + 1 < L) t= (t >> 32) * R + unsigned(t);
  }
  return Z(t);
 }
}
}
template <class X, int N> struct SquareMatrix {
 using M= structure_of<X>;
 static_assert(Semiring<M>, "M には半環 (using T、static T zero()、one()、add(T, T)、mul(T, T)) が要る");
 using T= typename M::T;
 static_assert(N >= 1);
 std::array<T, N * N> a;
 constexpr SquareMatrix() { a.fill(M::zero()); }
 constexpr SquareMatrix(const std::array<T, N * N>& a): a(a) {}
 static constexpr SquareMatrix identity() {
  SquareMatrix r;
  for(int i= 0; i < N; ++i) r.a[i * N + i]= M::one();
  return r;
 }
 constexpr T* operator[](int i) { return a.data() + i * N; }
 constexpr const T* operator[](int i) const { return a.data() + i * N; }
 constexpr SquareMatrix& operator+=(const SquareMatrix& r) {
  for(int i= 0; i < N * N; ++i) a[i]= M::add(a[i], r.a[i]);
  return *this;
 }
 constexpr SquareMatrix& operator-=(const SquareMatrix& r) {
  for(int i= 0; i < N * N; ++i) a[i]= M::sub(a[i], r.a[i]);
  return *this;
 }
 constexpr SquareMatrix& operator*=(const T& c) {
  const T k= c;  // c が自分の要素でも正しく動くよう、先に写す
  for(auto& x: a) x= M::mul(x, k);
  return *this;
 }
 friend constexpr SquareMatrix operator+(SquareMatrix l, const SquareMatrix& r) { return l+= r; }
 friend constexpr SquareMatrix operator-(SquareMatrix l, const SquareMatrix& r) { return l-= r; }
 friend constexpr SquareMatrix operator*(SquareMatrix l, const T& c) { return l*= c; }
 friend constexpr SquareMatrix operator*(const T& c, SquareMatrix r) {
  for(auto& x: r.a) x= M::mul(c, x);
  return r;
 }
 // 行列の積。ZMod なら成分ごとの内積を 1 回で還元する。構造 M が速い道 (neo/base/core/algebra/semiring.hpp の MinPlus と MaxPlus の
 // fast_one_sided、fast_bounded、fast_mul、fast_fix) を持ち、両方の値が同じ範囲にあれば、INF の比べのない i-k-j で掛ける
 // (GCC が列の向きをベクトル化する)。片側の範囲では項ごとに fast_fix(fast_mul(x, y)) (min(x + y, INF)) を足し、両側の範囲では
 // fast_mul (和 x + y) を足してから成分ごとに fast_fix で直す。片側の範囲で和を最後に直す形は、手元 (arm の clang) の
 // cf-1609-e で 15% 遅かった。それ以外は mul_slow。片側の範囲の積だけを呼び出し元に展開し、両側の範囲を調べる道は展開しない
 // 関数 (mul_other) に分ける (全部を 1 つにすると GCC が展開しなくなり、cf-1609-e の 3 × 3 の積が手元で 3 割遅かった)。
 static constexpr bool has_fast= requires(const T* p, T x) {
  M::fast_mul(x, x);
  M::fast_one_sided(p, p, std::size_t(N));
  M::fast_bounded(p, std::size_t(N));
  M::fast_fix(x, false);
 };
 template <bool B> [[gnu::always_inline]] static constexpr SquareMatrix fast_product(const SquareMatrix& l, const SquareMatrix& r) {
  SquareMatrix c;
  for(int i= 0; i < N; ++i)
   for(int k= 0; k < N; ++k) {
    const T x= l.a[i * N + k];
    for(int j= 0; j < N; ++j) {
     if constexpr(B) c.a[i * N + j]= M::add(c.a[i * N + j], M::fast_mul(x, r.a[k * N + j]));
     else c.a[i * N + j]= M::add(c.a[i * N + j], M::fast_fix(M::fast_mul(x, r.a[k * N + j]), false));
    }
   }
  if constexpr(B)
   for(auto& v: c.a) v= M::fast_fix(v, true);
  return c;
 }
 [[gnu::noinline]] static constexpr SquareMatrix mul_other(const SquareMatrix& l, const SquareMatrix& r) {
  if(M::fast_bounded(l.a.data(), N * N) && M::fast_bounded(r.a.data(), N * N)) return fast_product<true>(l, r);
  return mul_slow(l, r);
 }
 friend constexpr SquareMatrix operator*(const SquareMatrix& l, const SquareMatrix& r) {
  if constexpr(square_matrix_internal::mod_param<T>::value >= 0) {
   SquareMatrix c;
   for(int i= 0; i < N; ++i)
    for(int j= 0; j < N; ++j) c.a[i * N + j]= square_matrix_internal::dot<T, N, N>(&l.a[i * N], &r.a[j]);
   return c;
  } else if constexpr(has_fast) {
   if(M::fast_one_sided(l.a.data(), r.a.data(), N * N)) return fast_product<false>(l, r);
   return mul_other(l, r);
  } else return mul_slow(l, r);
 }
 // 要素の演算子だけで掛ける。N <= 8 なら成分ごとの和をレジスタに持ち (i-k-j だと和の読み書きが積ごとにメモリを通る)、
 // それより大きければ i-k-j の順に足す。
 static constexpr SquareMatrix mul_slow(const SquareMatrix& l, const SquareMatrix& r) {
  SquareMatrix c;
  if constexpr(N <= 8) {
   for(int i= 0; i < N; ++i)
    for(int j= 0; j < N; ++j) {
     T s= M::mul(l.a[i * N], r.a[j]);
     for(int k= 1; k < N; ++k) s= M::add(s, M::mul(l.a[i * N + k], r.a[k * N + j]));
     c.a[i * N + j]= s;
    }
  } else {
   for(int i= 0; i < N; ++i)
    for(int k= 0; k < N; ++k) {
     const T x= l.a[i * N + k];
     for(int j= 0; j < N; ++j) c.a[i * N + j]= M::add(c.a[i * N + j], M::mul(x, r.a[k * N + j]));
    }
  }
  return c;
 }
 constexpr SquareMatrix& operator*=(const SquareMatrix& r) { return *this= *this * r; }
 // 列ベクトルとの積 A v。
 friend constexpr std::array<T, N> operator*(const SquareMatrix& l, const std::array<T, N>& v) {
  std::array<T, N> r;
  for(int i= 0; i < N; ++i) {
   if constexpr(square_matrix_internal::mod_param<T>::value >= 0) r[i]= square_matrix_internal::dot<T, N, 1>(&l.a[i * N], v.data());
   else {
    T s= M::zero();
    for(int j= 0; j < N; ++j) s= M::add(s, M::mul(l.a[i * N + j], v[j]));
    r[i]= s;
   }
  }
  return r;
 }
 // A^k。二分累乗。
 constexpr SquareMatrix pow(uint64_t k) const {
  SquareMatrix r= identity(), b= *this;
  for(; k; k>>= 1) {
   if(k & 1) r= r * b;
   if(k > 1) b= b * b;
  }
  return r;
 }
 friend constexpr bool operator==(const SquareMatrix& l, const SquareMatrix& r) { return l.a == r.a; }
 friend constexpr bool operator!=(const SquareMatrix& l, const SquareMatrix& r) { return !(l == r); }
};
