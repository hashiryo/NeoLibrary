#pragma once
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/monoid/Min.hpp"
#include "neo/base/core/algebra/monoid/Sum.hpp"
#include "neo/base/core/set_fps/generic.hpp"
#include "neo/base/core/set_fps/zeta_simd.hpp"
// 部分集合と上位集合のゼータ変換・メビウス変換、アダマール変換、OR と AND と XOR の畳み込み。長さは 2 冪で、その場で書き換える。
//   subset_zeta(f):    f[S] <- sum_{T ⊆ S} f[T]
//   subset_mobius(f):  subset_zeta の逆
//   supset_zeta(f):    f[S] <- sum_{S ⊆ T} f[T]
//   supset_mobius(f):  supset_zeta の逆
//   hadamard(f):       f[S] <- sum_T (-1)^{|S ∩ T|} f[T]
//   or_convolve(f, g)、and_convolve(f, g)、xor_convolve(f, g): h[S] = sum_{U op T = S} f[U] g[T]
//   subset_zeta<M>(f): f[S] <- op_{T ⊆ S} f[T] (モノイドのゼータ)
//   supset_zeta<M>(f): f[S] <- op_{S ⊆ T} f[T]
//   subset_zeta(f, k) など: 長さ k^n の列を k 進の n 桁と見て、桁ごとに y ≤ x (subset) か y ≥ x (supset) で畳む。メビウスと
//   モノイドの形も同じ (k >= 2)。O(n k^n)。
// 環の形は値の型 T の演算子を使う。ゼータは +=、メビウスとアダマールは -= も使う。xor_convolve は 2^n で割る (T(1) / 2^n が
// 0 でなければそれを掛け、0 なら T の割り算で 2^n で割る。法が偶数の ZMod では割れない)。ZMod (neo/base/core/algebra/ZMod.hpp) と
// 32 bit か 64 bit の整数は AVX2 の核で行う (整数の和は 2^32 か 2^64 を法とする)。ほかの型は今の Library の写しの汎用の道。
// モノイドの形の M は SegmentTree と同じ決まりの構造体で、using T と static T op(T a, T b) を使う (ti は使わない)。op は結合的で
// 可換なこと。標準の構造体 monoid::Sum<V>、monoid::Min<V>、monoid::Max<V> (neo/base/core/algebra/monoid/Sum.hpp と Min.hpp) で、
// V が 32 bit か 64 bit の整数 (Sum は ZMod も) なら AVX2 の核、ほかの M は op を 1 つずつ呼ぶ汎用の道。どれも O(n 2^n)。
template <unsigned MOD> class ZMod;
namespace sps {
namespace zeta_internal {
template <class T> struct is_zmod: std::false_type {};
template <unsigned M> struct is_zmod<ZMod<M>>: std::true_type {};
template <class T> constexpr bool is_word= std::is_integral_v<T> && !std::is_same_v<T, bool> && (sizeof(T) == 4 || sizeof(T) == 8);
// 標準の構造体の見分け。kind は 0 がほか、1 が Sum、2 が Min、3 が Max。
template <class M> struct std_monoid {
 static constexpr int kind= 0;
 using V= char;  // is_word が偽になる型
};
template <class W> struct std_monoid<monoid::Sum<W>> {
 static constexpr int kind= 1;
 using V= W;
};
template <class W> struct std_monoid<monoid::Min<W>> {
 static constexpr int kind= 2;
 using V= W;
};
template <class W> struct std_monoid<monoid::Max<W>> {
 static constexpr int kind= 3;
 using V= W;
};
template <class T> inline __m256i zmod_m2() { return _mm256_set1_epi32(int(T::mod() << 1)); }
// 環の向きのある変換。INV ならメビウス。速い核で受けたら true。
template <bool UP, bool INV, class T> inline bool ring_fast(std::vector<T>& f) {
 if constexpr(is_zmod<T>::value) {
  static_assert(sizeof(T) == 4);
  if constexpr(INV) return sps_zeta_internal::directed<4, UP>(f.data(), f.size(), sps_zeta_internal::ZSub{zmod_m2<T>()});
  else return sps_zeta_internal::directed<4, UP>(f.data(), f.size(), sps_zeta_internal::ZAdd{zmod_m2<T>()});
 } else if constexpr(is_word<T>) {
  if constexpr(sizeof(T) == 4) {
   if constexpr(INV) return sps_zeta_internal::directed<4, UP>(f.data(), f.size(), sps_zeta_internal::Sub32{});
   else return sps_zeta_internal::directed<4, UP>(f.data(), f.size(), sps_zeta_internal::Add32{});
  } else {
   if constexpr(INV) return sps_zeta_internal::directed<8, UP>(f.data(), f.size(), sps_zeta_internal::Sub64{});
   else return sps_zeta_internal::directed<8, UP>(f.data(), f.size(), sps_zeta_internal::Add64{});
  }
 } else return false;
}
// モノイドの汎用の道。今の Library の汎用の道と同じく、半分ずつ再帰してから合わせる。
template <class M, bool UP> void monoid_rec(typename M::T* A, std::size_t l) {
 if(l > 128) {
  l>>= 1, monoid_rec<M, UP>(A, l), monoid_rec<M, UP>(A + l, l);
  for(std::size_t s= 0; s < l; ++s)
   if constexpr(UP) A[s + l]= M::op(A[s + l], A[s]);
   else A[s]= M::op(A[s], A[s + l]);
 } else
  for(std::size_t k= 1; k < l; k<<= 1)
   for(std::size_t i= 0; i < l; i+= 2 * k)
    for(std::size_t j= i; j < i + k; ++j)
     if constexpr(UP) A[j + k]= M::op(A[j + k], A[j]);
     else A[j]= M::op(A[j], A[j + k]);
}
template <class M, bool UP> inline bool monoid_fast(std::vector<typename M::T>& f) {
 using S= std_monoid<M>;
 using V= typename S::V;
 if constexpr(S::kind == 1 && is_zmod<V>::value) return sps_zeta_internal::directed<4, UP>(f.data(), f.size(), sps_zeta_internal::ZAdd{zmod_m2<V>()});
 else if constexpr(S::kind != 0 && is_word<V>) {
  static_assert(std::is_same_v<typename M::T, V>);
  constexpr bool SG= std::is_signed_v<V>, MX= S::kind == 3;
  if constexpr(S::kind == 1) {
   if constexpr(sizeof(V) == 4) return sps_zeta_internal::directed<4, UP>(f.data(), f.size(), sps_zeta_internal::Add32{});
   else return sps_zeta_internal::directed<8, UP>(f.data(), f.size(), sps_zeta_internal::Add64{});
  } else {
   if constexpr(sizeof(V) == 4) return sps_zeta_internal::directed<4, UP>(f.data(), f.size(), sps_zeta_internal::MinMax32<MX, SG>{});
   else return sps_zeta_internal::directed<8, UP>(f.data(), f.size(), sps_zeta_internal::MinMax64<MX, SG>{});
  }
 } else return false;
}
template <class M, bool UP> inline void monoid_zeta(std::vector<typename M::T>& f) {
 assert(!(f.size() & (f.size() - 1)));
 if(!monoid_fast<M, UP>(f)) monoid_rec<M, UP>(f.data(), f.size());
}
// ---- k 進 ----
// 長さ N = k^n の列を、桁ごとに 1 つずつ変換する。桁の重み P (= k^d) の段では、桁 d の値が j の列 (P 個ずつ連続) を、j - 1 の
// 列 (UP のとき) か j + 1 の列から受け取る。ゼータは j を受け手の順に、逆変換 (INV) は逆の順に回して、渡し手が元の値のうちに
// 使う。E が 0 でなければ、P 個の列のうち 32 byte ずつを vf (sps_zeta の演算) で、残りを sf で行う。
// 桁ごとに列の全体を読み書きすると、メモリの速さで決まって AVX2 の差が出なかった (procon-judge の self-sps-kary-zeta の
// run 44090035723)。そこで bit の形と同じく、いちばん上の桁で k 個の塊に分けて再帰し、64 KB 以下の塊では下の桁を順に回す。
// 桁ごとの変換は互いに可換なので、段の順は結果に効かない。
template <bool UP, bool INV, int E, class T, class VF, class SF> [[gnu::always_inline]] inline void kary_digit(T* A, std::size_t N, std::size_t k, std::size_t P, VF vf, SF sf) {
 const bool vec= E != 0 && P * E >= 32;
 for(std::size_t base= 0; base < N; base+= P * k) {
  auto step= [&](std::size_t jd, std::size_t js) __attribute__((always_inline)) {
   T* d= A + base + jd * P;
   const T* s= A + base + js * P;
   std::size_t r= 0;
   if constexpr(E != 0) {
    if(vec) r= sps_zeta_internal::run_vec<E>(reinterpret_cast<char*>(d), reinterpret_cast<const char*>(s), P, vf);
    // 残りは 32 byte に満たない (P < 32 / E の段と、P を 32 byte で割った余り)。clang はここも重なりを調べる検査付きでベクトル化
    // し、1 個か 3 個を合わせるたびに検査と前後の分岐を通るので止める (gcc は 1 個ずつの素直なループにする)。procon-judge の
    // self-sps-kary-zeta の x64-clang で、3 進の max (int、3^13) が 4.42 ms から 2.14 ms になった (EPYC 9V45、run 44283421160)。
#ifdef __clang__
#pragma clang loop vectorize(disable) interleave(disable) unroll(disable)
#endif
    for(; r < P; ++r) d[r]= sf(d[r], s[r]);
   } else
    for(; r < P; ++r) d[r]= sf(d[r], s[r]);
  };
  if constexpr(UP) {
   if constexpr(!INV)
    for(std::size_t j= 1; j < k; ++j) step(j, j - 1);
   else
    for(std::size_t j= k - 1; j >= 1; --j) step(j, j - 1);
  } else {
   if constexpr(!INV)
    for(std::size_t j= k - 1; j-- > 0;) step(j, j + 1);
   else
    for(std::size_t j= 0; j + 1 < k; ++j) step(j, j + 1);
  }
 }
}
template <bool UP, bool INV, int E, class T, class VF, class SF> void kary_rec(T* A, std::size_t N, std::size_t k, VF vf, SF sf) {
 if(N * sizeof(T) <= (std::size_t(1) << 16) || N <= k) {
  for(std::size_t P= 1; P < N; P*= k) kary_digit<UP, INV, E>(A, N, k, P, vf, sf);
  return;
 }
 const std::size_t Q= N / k;
 for(std::size_t j= 0; j < k; ++j) kary_rec<UP, INV, E>(A + j * Q, Q, k, vf, sf);
 kary_digit<UP, INV, E>(A, N, k, Q, vf, sf);
}
template <bool UP, bool INV, int E, class T, class VF, class SF> void kary(T* A, std::size_t N, std::size_t k, VF vf, SF sf) {
 assert(k >= 2);
 [[maybe_unused]] std::size_t m= N;
 while(m % k == 0) m/= k;
 assert(m == 1);
 if(N > 1) kary_rec<UP, INV, E>(A, N, k, vf, sf);
}
template <bool UP, bool INV, class T> inline void ring_kary(std::vector<T>& f, std::size_t k) {
 auto sf= [](T a, const T& b) {
  if constexpr(is_word<T>) {
   using U= std::make_unsigned_t<T>;
   if constexpr(INV) return T(U(a) - U(b));
   else return T(U(a) + U(b));
  } else {
   if constexpr(INV) a-= b;
   else a+= b;
   return a;
  }
 };
 if constexpr(is_zmod<T>::value) {
  if constexpr(INV) kary<UP, INV, 4>(f.data(), f.size(), k, sps_zeta_internal::ZSub{zmod_m2<T>()}, sf);
  else kary<UP, INV, 4>(f.data(), f.size(), k, sps_zeta_internal::ZAdd{zmod_m2<T>()}, sf);
 } else if constexpr(is_word<T>) {
  if constexpr(sizeof(T) == 4) {
   if constexpr(INV) kary<UP, INV, 4>(f.data(), f.size(), k, sps_zeta_internal::Sub32{}, sf);
   else kary<UP, INV, 4>(f.data(), f.size(), k, sps_zeta_internal::Add32{}, sf);
  } else {
   if constexpr(INV) kary<UP, INV, 8>(f.data(), f.size(), k, sps_zeta_internal::Sub64{}, sf);
   else kary<UP, INV, 8>(f.data(), f.size(), k, sps_zeta_internal::Add64{}, sf);
  }
 } else kary<UP, INV, 0>(f.data(), f.size(), k, 0, sf);
}
template <class M, bool UP> inline void monoid_kary(std::vector<typename M::T>& f, std::size_t k) {
 using S= std_monoid<M>;
 using V= typename S::V;
 auto sf= [](typename M::T a, const typename M::T& b) { return M::op(a, b); };
 if constexpr(S::kind == 1 && is_zmod<V>::value) kary<UP, false, 4>(f.data(), f.size(), k, sps_zeta_internal::ZAdd{zmod_m2<V>()}, sf);
 else if constexpr(S::kind != 0 && is_word<V>) {
  constexpr bool SG= std::is_signed_v<V>, MX= S::kind == 3;
  if constexpr(S::kind == 1) {
   if constexpr(sizeof(V) == 4) kary<UP, false, 4>(f.data(), f.size(), k, sps_zeta_internal::Add32{}, sf);
   else kary<UP, false, 8>(f.data(), f.size(), k, sps_zeta_internal::Add64{}, sf);
  } else {
   if constexpr(sizeof(V) == 4) kary<UP, false, 4>(f.data(), f.size(), k, sps_zeta_internal::MinMax32<MX, SG>{}, sf);
   else kary<UP, false, 8>(f.data(), f.size(), k, sps_zeta_internal::MinMax64<MX, SG>{}, sf);
  }
 } else kary<UP, false, 0>(f.data(), f.size(), k, 0, sf);
}
}  // namespace zeta_internal
namespace zeta_internal {
// 汎用の道。t は sps_generic::rec の種類。32 bit と 64 bit の整数は、AVX2 の核と同じく 2^32 か 2^64 を法とするよう、符号なしで計算する。
template <int t, class T> void generic_rec(std::vector<T>& f) {
 if constexpr(is_word<T>) sps_generic::rec<t>(reinterpret_cast<std::make_unsigned_t<T>*>(f.data()), int(f.size()));
 else sps_generic::rec<t>(f.data(), int(f.size()));
}
// 項ごとの積 f[s] *= g[s]。整数は同じく符号なしで掛ける。
template <class T> void pointwise_mul(std::vector<T>& f, const std::vector<T>& g) {
 if constexpr(is_word<T>) {
  using U= std::make_unsigned_t<T>;
  for(std::size_t s= 0; s < f.size(); ++s) f[s]= T(U(f[s]) * U(g[s]));
 } else
  for(std::size_t s= 0; s < f.size(); ++s) f[s]*= g[s];
}
}  // namespace zeta_internal
template <class T> void subset_zeta(std::vector<T>& f) {
 if(!zeta_internal::ring_fast<true, false>(f)) zeta_internal::generic_rec<0>(f);
}
template <class T> void subset_mobius(std::vector<T>& f) {
 if(!zeta_internal::ring_fast<true, true>(f)) zeta_internal::generic_rec<1>(f);
}
template <class T> void supset_zeta(std::vector<T>& f) {
 if(!zeta_internal::ring_fast<false, false>(f)) zeta_internal::generic_rec<2>(f);
}
template <class T> void supset_mobius(std::vector<T>& f) {
 if(!zeta_internal::ring_fast<false, true>(f)) zeta_internal::generic_rec<3>(f);
}
template <class T> void hadamard(std::vector<T>& f) {
 bool done= false;
 if constexpr(zeta_internal::is_zmod<T>::value) {
  const __m256i m2= zeta_internal::zmod_m2<T>();
  done= sps_zeta_internal::butterfly<4>(f.data(), f.size(), sps_zeta_internal::Bfly<sps_zeta_internal::ZAdd, sps_zeta_internal::ZSub>{{m2}, {m2}});
 } else if constexpr(zeta_internal::is_word<T>) {
  if constexpr(sizeof(T) == 4) done= sps_zeta_internal::butterfly<4>(f.data(), f.size(), sps_zeta_internal::Bfly<sps_zeta_internal::Add32, sps_zeta_internal::Sub32>{});
  else done= sps_zeta_internal::butterfly<8>(f.data(), f.size(), sps_zeta_internal::Bfly<sps_zeta_internal::Add64, sps_zeta_internal::Sub64>{});
 }
 if(!done) zeta_internal::generic_rec<4>(f);
}
template <class M> void subset_zeta(std::vector<typename M::T>& f) { zeta_internal::monoid_zeta<M, true>(f); }
template <class M> void supset_zeta(std::vector<typename M::T>& f) { zeta_internal::monoid_zeta<M, false>(f); }
// k 進 (長さ k^n、k >= 2)。添字を k 進の n 桁と見て、桁ごとに y ≤ x (subset) か y ≥ x (supset) で畳む。k = 2 なら上と同じ。
template <class T> void subset_zeta(std::vector<T>& f, int k) { zeta_internal::ring_kary<true, false>(f, k); }
template <class T> void subset_mobius(std::vector<T>& f, int k) { zeta_internal::ring_kary<true, true>(f, k); }
template <class T> void supset_zeta(std::vector<T>& f, int k) { zeta_internal::ring_kary<false, false>(f, k); }
template <class T> void supset_mobius(std::vector<T>& f, int k) { zeta_internal::ring_kary<false, true>(f, k); }
template <class M> void subset_zeta(std::vector<typename M::T>& f, int k) { zeta_internal::monoid_kary<M, true>(f, k); }
template <class M> void supset_zeta(std::vector<typename M::T>& f, int k) { zeta_internal::monoid_kary<M, false>(f, k); }
template <class T> std::vector<T> or_convolve(std::vector<T> f, std::vector<T> g) {
 subset_zeta(f), subset_zeta(g);
 zeta_internal::pointwise_mul(f, g);
 subset_mobius(f);
 return f;
}
template <class T> std::vector<T> and_convolve(std::vector<T> f, std::vector<T> g) {
 supset_zeta(f), supset_zeta(g);
 zeta_internal::pointwise_mul(f, g);
 supset_mobius(f);
 return f;
}
template <class T> std::vector<T> xor_convolve(std::vector<T> f, std::vector<T> g) {
 hadamard(f), hadamard(g);
 zeta_internal::pointwise_mul(f, g);
 hadamard(f);
 // 2^n は T に直してから割る (今の Library の汎用の道は size_t で割るので、long long の負の値で誤る)。
 const T N= T(f.size());
 if(T iv= T(1) / N; iv == 0)
  for(std::size_t s= 0; s < f.size(); ++s) f[s]/= N;
 else
  for(std::size_t s= 0; s < f.size(); ++s) f[s]*= iv;
 return f;
}
}  // namespace sps
