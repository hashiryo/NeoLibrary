#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/nt/isqrt.hpp"
#include "neo/base/core/nt/quotient.hpp"
#include "neo/base/core/util/mmap_alloc.hpp"
#include "neo/base/core/util/simd.hpp"
// Dirichlet 級数を、商の列 Q_N = { ⌊N/x⌋ } の上の累積和だけで持つ型。
// f の値は i ≤ K = ⌊√N⌋ だけ差分で持てるので、CumSumQuotient と同じ並び (F(n) を n ≤ K は X[n]、n > K は X[K + N/n]) に置く。
//   DirichletSeriesQuotient<T> f(CumSumQuotient<T>(N));  // f の累積和を Q_N の上で埋めてから包む
//   f.sum(n)       // F(n) (n は Q_N の要素)
//   f * g          // Dirichlet 畳み込み h = f * g の累積和 (Q_N の上だけ)
//   h / g          // h = f * g となる f の累積和 (g(1) が逆元を持つこと)
//   f.inv()        // Dirichlet 逆元 (f(1) が逆元を持つこと)
// 逆元は、T が inv() を持てばそれで、浮動小数なら割り算で求める。整数の型では、先頭が 1 か -1 のときだけ割れる。
//
// DirichletSeries との違いは、√N より下の値をすべて持たず、Q_N の上だけで計算すること。
// DirichletSeries の関数のコンストラクタは 1..K (K は √N より大きい) の全部で f を呼ぶ。
// そのため、Q_N の上の累積和だけを与える Library Checker の dirichlet_convolution_and_prefix_sums のような問題には使えない。
//
// 畳み込みも割り算も逆元も O(N^{2/3})。H(x) = Σ_{ab ≤ x} f(a) g(b) を、x ≤ K は約数の上の和で、x = N/z (z ≤ L = ⌊N/(K+1)⌋) は次のように求める。
// x ≤ K の和は、区間 [lo, hi) (hi ≤ 2 lo) ごとに、a < b の組を 1 回だけ見て f(a) g(b) + g(a) f(b) を足す。
// a, b ≥ 2 ならどちらも lo より小さいので、割り算と逆元でも昇順に決まる。
// 以下では c = ⌊N^{1/3}⌋ とする。
// - z ≤ c は双曲線の方法 H(x) = Σ_{a ≤ s} (f(a) G(x/a) + g(a) F(x/a)) - F(s) G(s) (s = ⌊√x⌋)。
// - z > c は v = ⌊N/z²⌋ < z で分けた H(x) = Σ_{a ≤ v} (f(a) G(x/a) + g(a) F(x/a)) + I(z) - F(v) G(z) - G(v) F(z)。
//   I(z) は a, b ≤ z で abz ≤ N の組の f(a) g(b) の和で、z を 1 つ進めるごとに、新しく入る組を足し、ab が N/z を超えた組を引いて保つ。
// どちらの和も、x/a が K より大きい項 (a ≤ L/z) は大きい側の累積和で最後に足す。
// 残りの項は、a < b ≤ √(N/a) の組 (a, b) ごとに t = ⌊N/(ab)⌋ を 1 回だけ求め、z = a の和、z = b の和、I から組を引く位置 t の 3 か所に配る。
// 組の数は O(N^{2/3}) で、t は帯に分けて回すので、読み書きする場所は帯の中に収まる。
// 方法は reinsirk の Dirichlet_Prefix_Sums (CC0、https://github.com/reinsirk/sirkit-cpp-library) の考え方による。
//
// T が ZMod (法 < 2^30) のときは、値を u32 に写し、積の和を u64 に溜めて 2^63 を越えたら法の倍数を引く。
// ⌊d / b⌋ は、N < 2^49 かつ b ≤ min(K, 2^18) なら逆数の表 (min(K, 2^18) + 1 個) と double の積で求める (誤差は 1 / (2b) 未満で、切り捨てが狂わない)。
// それより大きい b と N ≥ 2^49 では整数の割り算。
// x86-64 では、ZMod の組を AVX2 で 4 組ずつ配る。b ≤ √d なら連続する b の t はどれも違うので、4 組の書き込みはぶつからない。
// SIMDe を通すと 1 組ずつの計算より遅いので、x86-64 でないときは 1 組ずつ配る。
namespace dsq_internal {
using u32= unsigned;
using u64= unsigned long long;
using isqrt_internal::icbrt;
using isqrt_internal::isqrt;
// 値 V と積の和 A の扱い。ZMod 以外は T のまま計算する。
template <class T, bool = is_zmod_v<T>> struct Ring {
 using V= T;
 using A= T;
 V in(const T& x) const { return x; }
 T out(const V& x) const { return x; }
 A lift(const V& x) const { return x; }
 V get(const A& s) const { return s; }
 A dot(const V& a, const V& b, const V& c, const V& d) const { return a * b + c * d; }
 A mul(const V& a, const V& b) const { return a * b; }
 void add(A& s, const A& t) const { s+= t; }
 void add2(A& s, const A& t) const { s+= t; }  // 縮めずに足す。fold まで 2 回まで
 void fold(A&) const {}
 void sub(A& s, const A& t) const { s-= t; }  // t は dot か mul か lift の値
 V vadd(const V& a, const V& b) const { return a + b; }
 V vsub(const V& a, const V& b) const { return a - b; }
 V vmul(const V& a, const V& b) const { return a * b; }
 V vinv(const V& a) const {
  if constexpr(requires { a.inv(); }) return a.inv();
  else if constexpr(std::is_floating_point_v<V>) return V(1) / a;
  else {
   assert(a == V(1) || a == V(-1));
   return a;
  }
 }
 bool zero(const V& a) const { return a == V(); }
};
template <class T> struct Ring<T, true> {
 using V= u32;
 using A= u64;
 u32 m= T::mod();
 u64 cut= ((u64(1) << 31) / m * m) << 32;  // 2^62 以上 2^63 以下の m の倍数
 u64 mm2= 2 * u64(m) * m;
 Ring() { assert(m < (1u << 30)); }
 V in(const T& x) const { return x.val(); }
 T out(V x) const { return T::raw(x); }
 A lift(V x) const { return x; }
 V get(A s) const { return u32(s % m); }
 A dot(V a, V b, V c, V d) const { return u64(a) * b + u64(c) * d; }
 A mul(V a, V b) const { return u64(a) * b; }
 // s < 2^63 と t < 2m^2 < 2^61 なら、足して cut を引いた値も 2^63 未満。add2 で 2 回足してから fold しても同じ。
 void add(A& s, A t) const { s+= t, s= std::min(s, s - cut); }
 void add2(A& s, A t) const { s+= t; }
 void fold(A& s) const { s= std::min(s, s - cut); }
 void sub(A& s, A t) const { add(s, mm2 - t); }
 V vadd(V a, V b) const { return a + b >= m ? a + b - m : a + b; }
 V vsub(V a, V b) const { return a >= b ? a - b : a + m - b; }
 V vmul(V a, V b) const { return u32(u64(a) * b % m); }
 V vinv(V a) const { return out(a).inv().val(); }
 bool zero(V a) const { return a == 0; }
};
template <class T> class Solver {
 using R= Ring<T>;
 using V= typename R::V;
 using A= typename R::A;
 using P2= std::array<V, 2>;
 // どの要素も使う前に書く。2^19 byte 以上なら、Linux では huge page を頼む。
 template <class X> using Vec= std::vector<X, alloc_internal::MmapAllocNoInit<X, std::size_t(1) << 19>>;
 R r;
 u64 n;
 std::size_t K, L;
 Vec<P2> pt;      // (f(i), g(i)) (i ≤ K)
 Vec<P2> pf;      // (G(i), F(i)) (i ≤ K)。最後に大きい側を決めるときは、(G(N/z), F(N/z)) を z の位置に上書きする
 Vec<A> part;     // part[z]: x = N/z の和の残り
 Vec<A> ex;       // ex[t]: I から t で引く組の積
 Vec<double> rec;  // rec[b] = 1 / b (N < 2^49 のとき min(K, 2^18) + 1 個)
 A dot(const P2& x, const P2& y) const { return r.dot(x[0], y[0], x[1], y[1]); }
 A cross(const P2& x, const P2& y) const { return r.dot(x[0], y[1], x[1], y[0]); }
 A diag(const P2& x) const { return r.mul(x[0], x[1]); }
 std::size_t quo(u64 d, std::size_t b) const { return b < rec.size() ? std::size_t((double(d) + 0.5) * rec[b]) : std::size_t(d / b); }
#ifdef __x86_64__
 // ZMod の値の組を 4 つずつ扱う道具。1 つの組は 64 bit の下と上の 32 bit に入っている。
 struct Simd {
  __m256i cut;
  explicit Simd(const R& r): cut(_mm256_set1_epi64x((long long)r.cut)) {}
  [[gnu::always_inline]] static __m256i load(const void* p) { return _mm256_loadu_si256((const __m256i*)p); }
  // 4 か所の 64 bit を集める。
  template <class X> [[gnu::always_inline]] static __m256i gather(const X* a, const X* b, const X* c, const X* d) {
   const auto two= [](const void* x, const void* y) __attribute__((always_inline)) { return _mm_loadh_pi(_mm_castsi128_ps(_mm_loadl_epi64((const __m128i*)x)), (const __m64*)y); };
   return _mm256_castps_si256(_mm256_insertf128_ps(_mm256_castps128_ps256(two(a, b)), two(c, d), 1));
  }
  [[gnu::always_inline]] static __m256i high(__m256i x) { return _mm256_srli_epi64(x, 32); }
  // x0 y0 + x1 y1
  [[gnu::always_inline]] static __m256i dot(__m256i x0, __m256i x1, __m256i y0, __m256i y1) { return _mm256_add_epi64(_mm256_mul_epu32(x0, y0), _mm256_mul_epu32(x1, y1)); }
  // cut は下の 32 bit が 0 なので、x と x - cut の小さいほうを 32 bit ずつ選べば、64 bit の値を比べて選ぶのと同じになる。
  [[gnu::always_inline]] __m256i fold(__m256i x) const { return _mm256_min_epu32(x, _mm256_sub_epi64(x, cut)); }
  [[gnu::always_inline]] static A sum(const R& r, __m256i x) {
   alignas(32) u64 v[4];
   _mm256_store_si256((__m256i*)v, x);
   A s= A();
   for(u64 y: v) r.add(s, r.lift(r.get(y)));
   return s;
  }
 };
 // b ∈ [b, e) (8 の倍数個) の組を 4 組ずつ配り、行 a に足す和を返す。
 static A row4(const R& rr, P2 u, double dd, std::size_t b, std::size_t e, const double* __restrict rp, const P2* __restrict ptp, const P2* __restrict pfp, A* __restrict pp, A* __restrict ep) {
  const Simd v(rr);
  const __m256i a0= _mm256_set1_epi64x(u[0]), a1= _mm256_set1_epi64x(u[1]);
  const __m256d dv= _mm256_set1_pd(dd);
  const auto four= [&](std::size_t b) __attribute__((always_inline)) {
   const __m128i t= _mm256_cvttpd_epi32(_mm256_mul_pd(dv, _mm256_loadu_pd(rp + b)));
   const u32 t0= u32(_mm_cvtsi128_si32(t)), t1= u32(_mm_extract_epi32(t, 1)), t2= u32(_mm_extract_epi32(t, 2)), t3= u32(_mm_extract_epi32(t, 3));
   const __m256i y0= v.gather(pfp + t0, pfp + t1, pfp + t2, pfp + t3), y1= v.high(y0), x0= v.load(ptp + b), x1= v.high(x0);
   _mm256_storeu_si256((__m256i*)(pp + b), v.fold(_mm256_add_epi64(v.load(pp + b), v.dot(a0, a1, y0, y1))));
   const __m256i w= v.fold(_mm256_add_epi64(v.gather(ep + t0, ep + t1, ep + t2, ep + t3), v.dot(a1, a0, x0, x1)));
   const __m128i lo= _mm256_castsi256_si128(w), hi= _mm256_extracti128_si256(w, 1);
   _mm_storel_epi64((__m128i*)(ep + t0), lo), _mm_storeh_pi((__m64*)(ep + t1), _mm_castsi128_ps(lo));
   _mm_storel_epi64((__m128i*)(ep + t2), hi), _mm_storeh_pi((__m64*)(ep + t3), _mm_castsi128_ps(hi));
   return v.dot(x0, x1, y0, y1);
  };
  __m256i s= _mm256_setzero_si256();
  for(; b < e; b+= 8) s= _mm256_add_epi64(s, four(b)), s= v.fold(_mm256_add_epi64(s, four(b + 4)));
  return v.sum(rr, s);
 }
#endif
 // 行 a の b ∈ [b, e) の組を配る。d = N/a。
 // 配列は __restrict のポインタで、還元の定数はローカルの写しで持つ (メンバのままだと、配列へ書くたびに定数を読み直す)。
 void row(std::size_t a, std::size_t b, std::size_t e, u64 d) {
  const P2* __restrict ptp= pt.data();
  const P2* __restrict pfp= pf.data();
  A* __restrict pp= part.data();
  A* __restrict ep= ex.data();
  const R rr= r;
  const P2 u= ptp[a];
  A s= pp[a];
  const auto step= [&](std::size_t b, std::size_t t) __attribute__((always_inline)) {
   const P2 x= ptp[b], y= pfp[t];
   rr.add2(s, rr.dot(x[0], y[0], x[1], y[1]));
   rr.add(pp[b], rr.dot(u[0], y[0], u[1], y[1]));
   rr.add(ep[t], rr.dot(u[1], x[0], u[0], x[1]));
  };
  const std::size_t mid= std::clamp(rec.size(), b, e);
  const double dd= double(d) + 0.5, *rp= rec.data();
#ifdef __x86_64__
  if constexpr(is_zmod_v<T>)
   if(const std::size_t m= b + (mid - b) / 8 * 8; b < m) rr.add(s, row4(rr, u, dd, b, m, rp, ptp, pfp, pp, ep)), b= m;
#endif
  // 行の和 s は前の周の結果を待つので、2 周分を足してから 1 回だけ縮める。
  for(; b + 2 <= mid; b+= 2) step(b, std::size_t(dd * rp[b])), step(b + 1, std::size_t(dd * rp[b + 1])), rr.fold(s);
  for(; b < mid; ++b) step(b, std::size_t(dd * rp[b])), rr.fold(s);
  for(; b < e; ++b) step(b, std::size_t(d / b)), rr.fold(s);
  pp[a]= s;
 }
 // z ∈ [b, e) の和に、a = m の項を足す。
 void push(std::size_t m, std::size_t b, std::size_t e) {
  const P2* __restrict p= pf.data();
  A* __restrict q= part.data();
  const R rr= r;
  const P2 u= pt[m];
#ifdef __x86_64__
  if constexpr(is_zmod_v<T>) {
   const Simd v(rr);
   const __m256i u0= _mm256_set1_epi64x(u[0]), u1= _mm256_set1_epi64x(u[1]);
   for(; b + 4 <= e; b+= 4) {
    const P2* const w= p + b * m;
    const __m256i y= v.gather(w, w + m, w + 2 * m, w + 3 * m);
    _mm256_storeu_si256((__m256i*)(q + b), v.fold(_mm256_add_epi64(v.load(q + b), v.dot(u0, u1, y, v.high(y)))));
   }
  }
#endif
  for(; b < e; ++b) rr.add(q[b], rr.dot(u[0], p[b * m][0], u[1], p[b * m][1]));
 }
 // z = m の和に、a ∈ [b, e) の項を足す。
 void pull(std::size_t m, std::size_t b, std::size_t e) {
  const P2* __restrict p= pf.data();
  const P2* __restrict x= pt.data();
  const R rr= r;
  A s= part[m];
#ifdef __x86_64__
  if constexpr(is_zmod_v<T>)
   if(b + 4 <= e) {
    const Simd v(rr);
    __m256i t= _mm256_setzero_si256();
    for(; b + 4 <= e; b+= 4) {
     const P2* const w= p + b * m;
     const __m256i y= v.gather(w, w + m, w + 2 * m, w + 3 * m), z= v.load(x + b);
     t= v.fold(_mm256_add_epi64(t, v.dot(z, v.high(z), y, v.high(y))));
    }
    rr.add(s, v.sum(rr, t));
   }
#endif
  for(; b < e; ++b) rr.add(s, rr.dot(x[b][0], p[b * m][0], x[b][1], p[b * m][1]));
  part[m]= s;
 }
 void triples() {
  constexpr std::size_t W= 32768;
  const std::size_t c= std::size_t(icbrt(n));
  part.assign(K + 1, A());
  if(n < (u64(1) << 49)) {
   rec.resize(std::min<std::size_t>(K, std::size_t(1) << 18) + 1);
   for(std::size_t b= 1; b < rec.size(); ++b) rec[b]= 1.0 / double(b);
  }
  const bool whole= K <= W;  // t の全部が 1 つの帯に収まる
  std::vector<u32> root(whole ? 0 : c + 1);
  for(std::size_t a= 1; a <= c; ++a) {
   const u64 d= n / a;
   const std::size_t s= std::size_t(isqrt(d));
   if(u64(a) * a > L) {
    const std::size_t t= quo(d, a);
    r.add(part[a], dot(pt[a], pf[t])), r.add(ex[t], diag(pt[a]));
   }
   r.sub(part[a], diag(pf[s]));
   if(!whole) root[a]= u32(s);
   else if(const std::size_t b= std::max<std::size_t>(a, L / a) + 1; b <= s) row(a, b, s + 1, d);
  }
  // t ∈ [lo, hi) の帯ごとに、どの行でも t = ⌊d/b⌋ が帯に入る b だけを回す。
  // 帯の幅は c 以上にして、行の区切りの数を全体で O(√N) に抑える。t は √(N/c) ≥ c 以上。
  if(!whole)
   for(std::size_t lo= c, hi; lo <= K; lo= hi) {
    hi= std::min(K + 1, lo + std::max(W, c));
    for(std::size_t a= 1; a <= c; ++a) {
     const u64 d= n / a;
     const std::size_t b= std::max<u64>(a, d / hi) + 1, e= std::min<u64>(root[a], d / lo) + 1;
     if(b < e) row(a, b, e, d);
    }
   }
  // z > c: I(z) を保ちながら足す。
  if(c >= L) return;
  A in= diag(pf[c]);
  const bool small= n < (u64(1) << 53);  // double の割り算を切り捨てて正しい範囲
  for(std::size_t z= c + 1; z <= L; ++z) {
   const std::size_t v= small ? std::size_t(double(n) / (double(z) * double(z))) : std::size_t(n / (u64(z) * z));
   r.sub(in, r.lift(r.get(ex[z - 1])));
   r.add(in, dot(pt[z], pf[v]));
   r.add(part[z], r.lift(r.get(in)));
   r.sub(part[z], cross(pf[z], pf[v]));
  }
 }
public:
 // MUL は h = f * g、DIV は積 h と f から g、INV は h = δ の DIV。
 enum Op { MUL, DIV, INV };
private:
 V f1, g1, f1inv;
 // x ≤ K の範囲。MUL では Y が g の累積和で、答えは h の累積和。DIV では Y が h の累積和で、答えは g の累積和。
 template <Op OP> void dense(const std::vector<T>& X, const std::vector<T>* Y, std::vector<T>& Z) {
  const auto y= [&](std::size_t i) { return r.in((*Y)[i]); };
  V F= r.in(X[1]), G= V(), H= V();  // i までの累積和。H は DIV の Y
  f1= r.vsub(F, r.in(X[0]));
  if constexpr(OP != MUL) assert(!r.zero(f1)), f1inv= r.vinv(f1);
  if constexpr(OP == INV) g1= f1inv;
  else g1= r.vsub(y(1), y(0));
  if constexpr(OP == DIV) g1= r.vmul(g1, f1inv), H= y(1);
  V s= OP == MUL ? r.vmul(f1, g1) : g1;
  if constexpr(OP == MUL) G= y(1);
  else G= g1;
  pt[1]= {f1, g1}, pf[1]= {G, F}, Z[1]= r.out(s);
  // 区間ごとに小さい因子を走査し直すので、幅を √K 以上にして、その手間を全体で O(K) に抑える。
  const std::size_t block= std::max<std::size_t>(32768, isqrt(K) + 1);
  A* const acc= ex.data();
  for(std::size_t lo= 2; lo <= K;) {
   const std::size_t hi= lo + std::min({lo, K + 1 - lo, block});
   std::fill_n(acc, hi - lo, A());
   for(std::size_t a= 2; a * a < hi; ++a) {
    const P2 u= pt[a];
    if(a * a >= lo) r.add(acc[a * a - lo], diag(u));
    std::size_t b= std::max(a + 1, (lo + a - 1) / a);
    for(std::size_t p= a * b; p < hi; p+= a, ++b) r.add(acc[p - lo], cross(u, pt[b]));
   }
   for(std::size_t i= lo; i < hi; ++i) {
    const V Fi= r.in(X[i]), fi= r.vsub(Fi, F);
    A t= acc[i - lo];
    V gi;
    if constexpr(OP == MUL) {
     const V Gi= y(i);
     gi= r.vsub(Gi, G), G= Gi;
     r.add(t, r.dot(f1, gi, g1, fi)), s= r.vadd(s, r.get(t));
    } else {
     r.add(t, r.mul(g1, fi));
     V h= V();
     if constexpr(OP == DIV) {
      const V Hi= y(i);
      h= r.vsub(Hi, H), H= Hi;
     }
     gi= r.vmul(r.vsub(h, r.get(t)), f1inv), s= G= r.vadd(G, gi);
    }
    F= Fi, pt[i]= {fi, gi}, pf[i]= {G, F}, Z[i]= r.out(s);
   }
   lo= hi;
  }
 }
public:
 explicit Solver(u64 n_): n(n_), K(std::size_t(isqrt(n_))), L(std::size_t(n_ / (isqrt(n_) + 1))) {}
 // どの表も CumSumQuotient の並び (大きさ 2K + 1)。Y は INV では使わない。
 template <Op OP> void run(const std::vector<T>& X, const std::vector<T>* Y, std::vector<T>& Z) {
  if(!K) return;  // N = 0
  pt.resize(K + 1), pf.resize(K + 1), ex.resize(K + 1), pt[0]= pf[0]= P2{};
  dense<OP>(X, Y, Z);
  if(!L) return;
  std::fill(ex.begin(), ex.end(), A());
  triples();
  // x/a が K より大きい項 (a ≤ L/z) は、大きい側の累積和で足す。z の大きいほう (x の小さいほう) から決める。
  // w ∈ [lo, hi) の (G(N/w), F(N/w)) を決めたら、w = a z となる z の和へまとめて配る。
  // hi ≤ 2 lo なので、a ≥ 2 の配る先 z は lo より小さく、まだ決めていない。区間で切ると、読み書きする場所が近くにまとまる。
  for(std::size_t hi= L + 1, lo; hi > 1; hi= lo) {
   lo= std::max((hi + 1) / 2, hi - std::min<std::size_t>(hi - 1, 16384));
   for(std::size_t z= hi; z-- > lo;) {
    const V Fz= r.in(X[K + z]);
    A s= part[z];
    V Gz;
    if constexpr(OP == MUL) {
     Gz= r.in((*Y)[K + z]);
     r.add(s, r.dot(f1, Gz, g1, Fz)), Z[K + z]= r.out(r.get(s));
    } else {
     r.add(s, r.mul(g1, Fz));
     const V h= OP == DIV ? r.in((*Y)[K + z]) : r.in(T(1));
     Gz= r.vmul(r.vsub(h, r.get(s)), f1inv), Z[K + z]= r.out(Gz);
    }
    pf[z]= {Gz, Fz};
   }
   for(std::size_t m= 1; m * m < hi; ++m) {
    const std::size_t b= (lo + m - 1) / m, e= (hi - 1) / m + 1;
    if(m > 1) push(m, std::max(b, m), e);     // a = m ≤ z
    pull(m, std::max(b, m + 1), e);           // z = m < a
   }
  }
 }
};
}  // namespace dsq_internal
template <class T> struct DirichletSeriesQuotient {
 using u64= unsigned long long;
 CumSumQuotient<T> c;  // F on Q_N
 DirichletSeriesQuotient(u64 N): c(N) {}
 DirichletSeriesQuotient(const CumSumQuotient<T>& c_): c(c_) {}
 DirichletSeriesQuotient(CumSumQuotient<T>&& c_): c(std::move(c_)) {}
 // F(n)。n は Q_N の要素 (n ≤ K か、n = ⌊N/j⌋ の形)。
 [[gnu::always_inline]] T sum(u64 n) const { return c(n); }
 [[gnu::always_inline]] T sum() const { return c.sum(); }
 [[gnu::always_inline]] u64 N() const { return c.N; }
 [[gnu::always_inline]] std::size_t K() const { return c.K; }
 // h = f * g の累積和を Q_N の上で求める。O(N^{2/3})。
 DirichletSeriesQuotient operator*(const DirichletSeriesQuotient& r) const {
  assert(c.N == r.c.N), assert(c.K == r.c.K);
  DirichletSeriesQuotient ret(c.N);
  using S= dsq_internal::Solver<T>;
  S(c.N).template run<S::MUL>(c.X, &r.c.X, ret.c.X);
  return ret;
 }
 // h / g。h = f * g となる f の累積和を Q_N の上で求める。g(1) が逆元を持つことが前提。O(N^{2/3})。
 DirichletSeriesQuotient operator/(const DirichletSeriesQuotient& g) const {
  assert(c.N == g.c.N), assert(c.K == g.c.K);
  DirichletSeriesQuotient ret(c.N);
  using S= dsq_internal::Solver<T>;
  S(c.N).template run<S::DIV>(g.c.X, &c.X, ret.c.X);
  return ret;
 }
 // f の Dirichlet 逆元 g (f * g = δ) の累積和を Q_N の上で求める。f(1) ≠ 0 が前提。O(N^{2/3})。
 DirichletSeriesQuotient inv() const {
  DirichletSeriesQuotient ret(c.N);
  using S= dsq_internal::Solver<T>;
  S(c.N).template run<S::INV>(c.X, nullptr, ret.c.X);
  return ret;
 }
};
