#pragma once
// 同じ列を何度も掛ける道具 (fps.hpp の Newton 法など) が、変換を使い回すために持つ、巡回の積の作業場。
// 核が変換の口を持てば (convolve.hpp の has_transform) 列の変換を覚える。持たなければ列そのものを覚え、積のたびに convolve_range を呼ぶ。どちらの核でも、使う側は同じ式で書ける。
// 領域は Area が最初に 1 回だけ取り、Spectrum はその区画を指す。段ごとに取り直すと、新しいページに触る費用が計算の 2 割を超える。
// 長さ l はどれも 2 の冪で、16 以上。積の関数は、区画の中身を積の係数に替え、lo 次の係数の位置を返す。正しいのは [lo, hi) だけで、次に書き換えるまで読める。
// 積はどれも mod x^l - 1 で、cyclic と relay のほかは、l 次以上の項が折り返して [lo, hi) に重ならないことを使う側が保つ。
#include <algorithm>
#include <cstddef>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/ntt_double.hpp"
#include "neo/base/core/util/alloc.hpp"

template <class Conv, class K> class Spectrum {
 using Kern= kernel_t<Conv, K>;
 using Buf= std::vector<K, alloc_internal::AllocNoInit<K>>;
 K* v;
 int n= 0;  // 列そのものを覚えるときの、項の数
 // a[0..len) を区画の先頭に写し、長さ l の残りを 0 にする。後ろ半分が丸ごと空けば、そこは埋めずに l / 2 を返す (核の変換の pad に渡す)。a は区画の中を指していてもよい。
 int load(const K* a, int len, int l) {
  if (a != v) std::copy(a, a + len, v);
  const bool low= 2 * len <= l;
  for (int i= len, e= low ? l / 2 : l; i < e; ++i) v[i]= K();
  return low ? l / 2 : 0;
 }
 static int upper(int hi, int l) { return hi <= l / 2 ? l / 2 : 0; }  // 後ろ半分が要らなければ l / 2 (核の逆変換の pad に渡す)
 void range(const K* a, int len, const Spectrum& b, int lo, int hi) {
  Buf r(hi - lo);
  convolve_range<Kern>(a, len, b.v, b.n, lo, hi, r.data()), std::copy(r.begin(), r.end(), v);
 }
 // a b を x^l - 1 で割った余りを区画に置く。
 void fold(const K* a, int len, const Spectrum& b, int l) {
  Buf r(2 * l);
  convolve_range<Kern>(a, len, b.v, b.n, 0, 2 * l, r.data());
  for (int i= 0; i < l; ++i) v[i]= r[i] + r[i + l];
 }
public:
 static constexpr bool TRANS= convolve_internal::has_transform<Kern, K>;
 // 長さ l の区画 count 個。
 class Area {
  Buf buf;
  std::size_t l;
 public:
  Area(int l, int count): buf(std::size_t(l) * count), l(l) {}
  Spectrum operator[](int i) { return Spectrum(buf.data() + l * i); }
 };
 explicit Spectrum(K* v= nullptr): v(v) {}
 K* data() const { return v; }
 // a[0..len) を、長さ l 以下の積に使えるようにする (len <= l)。a は、この区画の中を指していてもよい (times も同じ)。
 void assign(const K* a, int len, int l) {
  if constexpr (TRANS) {
   const int pad= load(a, len, l);
   Kern::forward(v, l, pad);
  } else {
   if (a != v) std::copy(a, a + len, v);
   n= len;
  }
 }
 // a[0..l) の長さ l の変換を覚えているときに、長さ 2 l の変換に伸ばす。
 void extend(const K* a, int l) {
  if constexpr (TRANS) NttDouble<Kern>::forward_upper(v + l, a, l);
  else assign(a, l, 2 * l);
 }
 // a[0..len) と b の積。
 const K* times(const K* a, int len, const Spectrum& b, int l, int lo, int hi) {
  if constexpr (TRANS) {
   const int pad= load(a, len, l);
   return Kern::times(v, b.v, l, pad, upper(hi, l)), v + lo;
  } else return range(a, len, b, lo, hi), v;
 }
 // a と b の積。自分が a や b でもよい。
 const K* product(const Spectrum& a, const Spectrum& b, int l, int lo, int hi) {
  if constexpr (TRANS) return Kern::product(v, a.v, b.v, l, upper(hi, l)), v + lo;
  else return range(a.v, a.n, b, lo, hi), v;
 }
 // a と b の積の先頭 hi 項。l 次以上の項が折り返した分も足す。
 const K* cyclic(const Spectrum& a, const Spectrum& b, int l, int hi) {
  if constexpr (TRANS) return product(a, b, l, 0, hi);
  else return fold(a.v, a.n, b, l), v;
 }
 // a[0..l) と b の積を x^l - 1 で割った余りに c を掛けた積の、先頭 hi 項 (hi <= l)。b は長さ l、c は長さ 2 l で覚えたもの。区画は 2 l 個要る。
 const K* relay(const K* a, const Spectrum& b, const Spectrum& c, int l, int hi) {
  if constexpr (TRANS) {
   std::copy(a, a + l, v + l), Kern::forward(v + l, l), Kern::mul(v + l, v + l, b.v, l), NttDouble<Kern>::doubling(v, v + l, l);
   return Kern::product(v, v, c.v, 2 * l, l), v;
  } else return fold(a, l, b, l), range(v, l, c, 0, hi), v;
 }
 // a[0] b[0] + a[1] b[1] + ... (terms 組、8 組まで)。自分が a[0] や b[0] でもよいが、ほかではいけない。変換のまま足し合わせるので、係数に戻すのは 1 回で済む。
 const K* sum(const Spectrum* a, const Spectrum* b, int terms, int l, int lo, int hi) {
  if constexpr (TRANS) {
   const K *x[8], *y[8];
   for (int t= 0; t < terms; ++t) x[t]= a[t].v, y[t]= b[t].v;
   return Kern::product_sum(v, x, y, terms, l, upper(hi, l)), v + lo;
  } else {
   Buf r(hi - lo);
   product(a[0], b[0], l, lo, hi);
   for (int t= 1; t < terms; ++t) {
    convolve_range<Kern>(a[t].v, a[t].n, b[t].v, b[t].n, lo, hi, r.data());
    for (int i= 0; i < hi - lo; ++i) v[i]+= r[i];
   }
   return v;
  }
 }
};
