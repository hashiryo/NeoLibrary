#pragma once
// 同じ列を何度も掛ける道具 (fps.hpp の Newton 法など) が、変換を使い回すために持つ、巡回の積の作業場。
// 核が変換の口を持てば (convolve.hpp の has_transform) 列の変換を覚える。持たなければ列そのものを覚え、積のたびに convolve_range を呼ぶ。どちらの核でも、使う側は同じ式で書ける。
// 長さ l はどれも 2 の冪で、16 以上。積は mod x^l - 1 で、l 次以上の項が折り返して [lo, hi) に重ならないことは、使う側が保つ。
// 積の関数は、作業場の中身を積の係数に替え、lo 次の係数の位置を返す。正しいのは [lo, hi) だけで、次に書き換えるまで読める。
#include <algorithm>
#include <cstddef>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/util/alloc.hpp"

template <class Conv, class K> class Spectrum {
 using Kern= kernel_t<Conv, K>;
 static constexpr bool TRANS= convolve_internal::has_transform<Kern, K>;
 std::vector<K, alloc_internal::AllocNoInit<K>> v;  // 変換か、列そのもの
 // a[0..n) を写し、size 個まで広げる。後ろの l / 2 個が丸ごと空けば、そこは 0 で埋めずに l / 2 を返す。a は自分の中を指していてもよい。
 int load(const K* a, int n, std::size_t size) {
  if (decltype(v) u; v.capacity() < size) u.resize(size), std::copy(a, a + n, u.data()), v.swap(u);
  else {  // a が自分の中なら、縮めるのは写したあと
   if (v.size() < size) v.resize(size);
   if (a != v.data()) std::copy(a, a + n, v.data());
   v.resize(size);
  }
  const int half= n <= int(size) / 2 ? int(size) / 2 : 0;
  std::fill(v.data() + n, v.data() + (half ? half : size), K());
  return half;
 }
 void range(const K* a, int n, const Spectrum& b, int lo, int hi) {
  decltype(v) r(hi - lo);
  convolve_range<Kern>(a, n, b.v.data(), int(b.v.size()), lo, hi, r.data()), v.swap(r);
 }
public:
 // a[0..n) を、長さ l 以下の積に使えるようにする (n <= l)。a は、この作業場が返した位置でもよい (times も同じ)。
 void assign(const K* a, int n, int l) {
  if constexpr (TRANS) {
   const int pad= load(a, n, l);
   Kern::forward(v.data(), l, pad);
  } else load(a, n, n);
 }
 // a[0..n) と b の積。
 const K* times(const K* a, int n, const Spectrum& b, int l, int lo, int hi) {
  if constexpr (TRANS) {
   const int pad= load(a, n, l);
   return Kern::times(v.data(), b.v.data(), l, pad, hi <= l / 2 ? l / 2 : 0), v.data() + lo;
  } else return range(a, n, b, lo, hi), v.data();
 }
 // a と b の積。自分が a や b でもよい。
 const K* product(const Spectrum& a, const Spectrum& b, int l, int lo, int hi) {
  if constexpr (TRANS) return v.resize(l), Kern::product(v.data(), a.v.data(), b.v.data(), l, hi <= l / 2 ? l / 2 : 0), v.data() + lo;
  else return range(a.v.data(), int(a.v.size()), b, lo, hi), v.data();
 }
 // a b + c d。自分が c や d でないこと。
 const K* product_sum(const Spectrum& a, const Spectrum& b, const Spectrum& c, const Spectrum& d, int l, int lo, int hi) {
  if constexpr (TRANS) {
   v.resize(l), Kern::mul(v.data(), a.v.data(), b.v.data(), l), Kern::template mul<true>(v.data(), c.v.data(), d.v.data(), l);
   return Kern::inverse(v.data(), l, hi <= l / 2 ? l / 2 : 0), v.data() + lo;
  } else {
   decltype(v) s(hi - lo);
   convolve_range<Kern>(c.v.data(), int(c.v.size()), d.v.data(), int(d.v.size()), lo, hi, s.data());
   range(a.v.data(), int(a.v.size()), b, lo, hi);
   for (int i= 0; i < hi - lo; ++i) v[i]+= s[i];
   return v.data();
  }
 }
 // a と b の積の [l, hi) (hi <= 2 l)。[0, l) が known(0), known(1), ... だと分かっているときに、折り返した分を引いて、長さ l の積で求める。
 template <class F> const K* product_above(const Spectrum& a, const Spectrum& b, int l, int hi, const F& known) {
  product(a, b, l, TRANS ? 0 : l, TRANS ? hi - l : hi);
  if constexpr (TRANS)
   for (int i= 0; i < hi - l; ++i) v[i]-= known(i);
  return v.data();
 }
};
