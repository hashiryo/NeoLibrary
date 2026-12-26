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
#include "neo/base/core/util/simd.hpp"
// Dirichlet 級数を、商の列 Q_N = { ⌊N/x⌋ } の上の累積和だけで持つ型。f の値は i ≤ K = ⌊√N⌋ だけ
// 差分で持てるので、CumSumQuotient と同じ並び (F(n) を n ≤ K は X[n]、n > K は X[K + N/n]) に置く。
//   DirichletSeriesQuotient<T> f(CumSumQuotient<T>(N));  // f の累積和を Q_N の上で埋めてから包む
//   f.sum(n)       // F(n) (n は Q_N の要素)
//   f * g          // Dirichlet 畳み込み h = f * g の累積和 (Q_N の上だけ)
//   h / g          // h = f * g となる f の累積和 (g(1) が逆元を持つこと)
//   f.inv()        // Dirichlet 逆元 (f(1) が逆元を持つこと)
// 逆元は、T が inv() を持てばそれで、浮動小数なら割り算で求める。整数の型では、先頭が 1 か -1 のときだけ割れる。
//
// DirichletSeries との違いは、√N より下の値をすべて持たず、Q_N の上だけで計算すること。DirichletSeries の
// 関数のコンストラクタは 1..K (K は √N より大きい) の全部で f を呼ぶので、Q_N の上の累積和だけを与える Library
// Checker の dirichlet_convolution_and_prefix_sums のような問題には使えない。
//
// 畳み込みも割り算も逆元も O(N^{2/3})。H(x) = Σ_{ab ≤ x} f(a) g(b) を、x ≤ K は約数の上の和で、x = N/z
// (z ≤ L = ⌊N/(K+1)⌋) は次のように求める。
// x ≤ K の和は、区間 [lo, hi) (hi ≤ 2 lo) ごとに、a < b の組を 1 回だけ見て f(a) g(b) + g(a) f(b) を足す。a, b ≥ 2 なら
// どちらも lo より小さいので、割り算と逆元でも昇順に決まる。
// 以下では c = ⌊N^{1/3}⌋ とする。
// - z ≤ c は双曲線の方法 H(x) = Σ_{a ≤ s} (f(a) G(x/a) + g(a) F(x/a)) - F(s) G(s) (s = ⌊√x⌋)。
// - z > c は v = ⌊N/z²⌋ < z で分けた H(x) = Σ_{a ≤ v} (f(a) G(x/a) + g(a) F(x/a)) + I(z) - F(v) G(z) - G(v) F(z)。
//   I(z) は a, b ≤ z で abz ≤ N の組の f(a) g(b) の和で、z を 1 つ進めるごとに、新しく入る組を足し、ab が N/z を
//   超えた組を引いて保つ。
// どちらの和も、x/a が K より大きい項 (a ≤ L/z) は大きい側の累積和で最後に足す。残りの項は、a < b ≤ √(N/a) の組
// (a, b) ごとに t = ⌊N/(ab)⌋ を 1 回だけ求め、z = a の和、z = b の和、I から組を引く位置 t の 3 か所に配る。
// 組の数は O(N^{2/3}) で、t は帯に分けて回すので、読み書きする場所は帯の中に収まる。方法は reinsirk の
// Dirichlet_Prefix_Sums (CC0、https://github.com/reinsirk/sirkit-cpp-library) の考え方による。
// T が ZMod (法 < 2^30) のときは、値を u32 に写し、積の和を u64 に溜めて 2^63 を越えたら法の倍数を引く。
// ⌊d / b⌋ は、N < 2^49 かつ b ≤ min(K, 2^18) なら逆数の表 (min(K, 2^18) + 1 個) と double の積で求める (誤差は 1 / (2b) 未満で、
// 切り捨てが狂わない)。それより大きい b と N ≥ 2^49 では整数の割り算。
// ZMod では、逆数の表を使う b の範囲で組を配るループを AVX2 で 4 組ずつ回す。(F(t), G(t)) と t に配る和を 16 byte の 1 つの組に
// 置き、4 つの組を 128 bit ずつ読んで並べ替える。b ≤ √d なら連続する b の t はどれも違うので、4 組の書き込みはぶつからない。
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
 R r;
 u64 n;
 std::size_t K, L;
 std::vector<double> rec;  // rec[b] = 1 / b (N < 2^49 のとき min(K, 2^18) + 1 個)
 struct alignas(16) Cell {
  P2 pf;  // (F(t), G(t))
  A ex;   // I から t で引く組の積
 };
 std::vector<P2> pt;      // (f(i), g(i)) (i ≤ K)
 std::vector<Cell> cl;    // t ≤ K
 std::vector<A> part;     // part[z]: x = N/z の和の残り
 std::size_t quo(u64 d, std::size_t b) const { return b < rec.size() ? std::size_t((double(d) + 0.5) * rec[b]) : std::size_t(d / b); }
 // 行 a の b ∈ [lo, hi) の組を配る。d = N/a。配列は __restrict のポインタで、還元の定数はローカルの写しで持つ
 // (メンバのままだと、配列へ書くたびにコンパイラが定数を読み直し、同じ所へ 2 回書く)。
 void row(std::size_t a, std::size_t lo, std::size_t hi, u64 d) {
  const P2* __restrict ptp= pt.data();
  Cell* __restrict cp= cl.data();
  A* __restrict pp= part.data();
  const R rr= r;
  const V fa= ptp[a][0], ga= ptp[a][1];
  A s= pp[a];
  const auto step= [&](std::size_t b, std::size_t t) __attribute__((always_inline)) {
   const V fb= ptp[b][0], gb= ptp[b][1], Ft= cp[t].pf[0], Gt= cp[t].pf[1];
   rr.add2(s, rr.dot(fb, Gt, gb, Ft));
   rr.add(pp[b], rr.dot(fa, Gt, ga, Ft));
   rr.add(cp[t].ex, rr.dot(ga, fb, fa, gb));
  };
  const std::size_t mid= std::clamp(rec.size(), lo, hi);
  const double dd= double(d) + 0.5, *rp= rec.data();
  std::size_t b= lo;
#if defined(NEO_SIMD)
  if constexpr(is_zmod_v<T>) {
   if(b + 4 <= mid) {
    const __m256i cut= _mm256_set1_epi64x((long long)rr.cut);
    const __m256i av= _mm256_set1_epi64x((long long)(u64(fa) | u64(ga) << 32)), avs= _mm256_set1_epi64x((long long)(u64(ga) | u64(fa) << 32));
    const __m256d dv= _mm256_set1_pd(dd);
    // 下の 32 bit の積の和。cut は下の 32 bit が 0 なので、x と x - cut の小さいほうを 32 bit ずつ選べば 64 bit の比較になる。
    const auto dot4= [](__m256i x, __m256i y) __attribute__((always_inline)) {
     return _mm256_add_epi64(_mm256_mul_epu32(x, y), _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32)));
    };
    const auto fold4= [&](__m256i x) __attribute__((always_inline)) { return _mm256_min_epu32(x, _mm256_sub_epi64(x, cut)); };
    __m256i sv= _mm256_setzero_si256();
    for(; b + 4 <= mid; b+= 4) {
     const __m128i ti= _mm256_cvttpd_epi32(_mm256_mul_pd(dv, _mm256_loadu_pd(rp + b)));
     __m128i* const c0= reinterpret_cast<__m128i*>(cp + _mm_cvtsi128_si32(ti));
     __m128i* const c1= reinterpret_cast<__m128i*>(cp + _mm_extract_epi32(ti, 1));
     __m128i* const c2= reinterpret_cast<__m128i*>(cp + _mm_extract_epi32(ti, 2));
     __m128i* const c3= reinterpret_cast<__m128i*>(cp + _mm_extract_epi32(ti, 3));
     const __m256i even= _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_load_si128(c0)), _mm_load_si128(c2), 1);
     const __m256i odd= _mm256_inserti128_si256(_mm256_castsi128_si256(_mm_load_si128(c1)), _mm_load_si128(c3), 1);
     const __m256i pr= _mm256_unpacklo_epi64(even, odd), ex= _mm256_unpackhi_epi64(even, odd);  // (F, G) と t の和
     const __m256i prs= _mm256_shuffle_epi32(pr, 0xB1);                                         // (G, F)
     const __m256i x= _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ptp + b));           // (f(b), g(b))
     sv= fold4(_mm256_add_epi64(sv, dot4(x, prs)));
     __m256i* const pq= reinterpret_cast<__m256i*>(pp + b);
     _mm256_storeu_si256(pq, fold4(_mm256_add_epi64(_mm256_loadu_si256(pq), dot4(av, prs))));
     const __m256i en= fold4(_mm256_add_epi64(ex, dot4(avs, x)));
     const __m256i e2= _mm256_unpacklo_epi64(pr, en), o2= _mm256_unpackhi_epi64(pr, en);
     _mm_store_si128(c0, _mm256_castsi256_si128(e2)), _mm_store_si128(c2, _mm256_extracti128_si256(e2, 1));
     _mm_store_si128(c1, _mm256_castsi256_si128(o2)), _mm_store_si128(c3, _mm256_extracti128_si256(o2, 1));
    }
    alignas(32) u64 lane[4];
    _mm256_store_si256(reinterpret_cast<__m256i*>(lane), sv);
    for(u64 x: lane) rr.add(s, rr.lift(rr.get(x)));
   }
  }
#endif
  // 行の和 s は前の周の結果を待つので、2 周分を足してから 1 回だけ縮める。逆数の表がある b とない b で分ける。
  for(; b + 2 <= mid; b+= 2) step(b, std::size_t(dd * rp[b])), step(b + 1, std::size_t(dd * rp[b + 1])), rr.fold(s);
  for(; b < mid; ++b) step(b, std::size_t(dd * rp[b])), rr.fold(s);
  for(; b < hi; ++b) step(b, std::size_t(d / b)), rr.fold(s);
  pp[a]= s;
 }
 void triples() {
  const std::size_t c= std::size_t(icbrt(n));
  part.assign(K + 1, A());
  if(n < (u64(1) << 49)) {
   rec.resize(std::min<std::size_t>(K, std::size_t(1) << 18) + 1);
   for(std::size_t b= 1; b < rec.size(); ++b) rec[b]= 1.0 / double(b);
  }
  std::vector<std::size_t> first(c + 1), last(c + 1);
  for(std::size_t a= 1; a <= c; ++a) {
   const u64 d= n / a;
   const std::size_t s= std::size_t(isqrt(d));
   if(u64(a) * a > L) {
    const std::size_t t= quo(d, a);
    r.add(part[a], r.dot(pt[a][0], cl[t].pf[1], pt[a][1], cl[t].pf[0]));
    r.add(cl[t].ex, r.mul(pt[a][0], pt[a][1]));
   }
   r.sub(part[a], r.mul(cl[s].pf[0], cl[s].pf[1]));
   first[a]= std::max<std::size_t>(a, L / a) + 1, last[a]= s + 1;
  }
  // t ∈ [lo, hi) の帯ごとに、どの行でも t = ⌊d/b⌋ が帯に入る b だけを回す。帯の幅は c 以上にして、行の区切りの数を
  // 全体で O(√N) に抑える。
  const std::size_t width= std::max<std::size_t>(32768, c);
  for(std::size_t lo= 1; lo <= K; lo+= width) {
   const std::size_t hi= std::min(K + 1, lo + width);
   for(std::size_t a= 1; a <= c; ++a) {
    const u64 d= n / a;
    const std::size_t from= std::max<u64>(first[a], d / hi + 1), to= std::min<u64>(last[a], d / lo + 1);
    if(from < to) row(a, from, to, d);
   }
  }
  // z > c: I(z) を保ちながら足す。
  if(c >= L) return;
  A in= r.mul(cl[c].pf[0], cl[c].pf[1]);
  for(std::size_t z= c + 1; z <= L; ++z) {
   const std::size_t v= std::size_t(n / (u64(z) * z));
   r.sub(in, r.lift(r.get(cl[z - 1].ex)));
   r.add(in, r.dot(pt[z][0], cl[v].pf[1], pt[z][1], cl[v].pf[0]));
   r.add(part[z], r.lift(r.get(in)));
   r.sub(part[z], r.dot(cl[z].pf[1], cl[v].pf[0], cl[z].pf[0], cl[v].pf[1]));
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
  f1= r.vsub(r.in(X[1]), r.in(X[0]));
  if constexpr(OP != MUL) assert(!r.zero(f1)), f1inv= r.vinv(f1);
  if constexpr(OP == INV) g1= f1inv;
  else g1= r.vsub(y(1), y(0));
  if constexpr(OP == DIV) g1= r.vmul(g1, f1inv);
  V s= OP == MUL ? r.vmul(f1, g1) : g1;
  pt[1]= {f1, g1}, Z[1]= r.out(s);
  cl[1].pf[0]= r.in(X[1]), cl[1].pf[1]= s;
  if constexpr(OP == MUL) cl[1].pf[1]= y(1);
  // 区間ごとに小さい因子を走査し直すので、幅を √K 以上にして、その手間を全体で O(K) に抑える。
  const std::size_t block= std::max<std::size_t>(32768, isqrt(K) + 1);
  std::vector<A> acc(std::min(K, block));
  for(std::size_t lo= 2; lo <= K;) {
   const std::size_t hi= lo + std::min({lo, K + 1 - lo, block});
   std::fill_n(acc.begin(), hi - lo, A());
   for(std::size_t a= 2; a * a < hi; ++a) {
    const V fa= pt[a][0], ga= pt[a][1];
    if(a * a >= lo) r.add(acc[a * a - lo], r.mul(fa, ga));
    std::size_t b= std::max(a + 1, (lo + a - 1) / a);
    for(std::size_t p= a * b; p < hi; p+= a, ++b) r.add(acc[p - lo], r.dot(fa, pt[b][1], ga, pt[b][0]));
   }
   for(std::size_t i= lo; i < hi; ++i) {
    const V Fi= r.in(X[i]), fi= r.vsub(Fi, cl[i - 1].pf[0]);
    A t= acc[i - lo];
    V gi;
    cl[i].pf[0]= Fi;
    if constexpr(OP == MUL) {
     const V Gi= y(i);
     gi= r.vsub(Gi, cl[i - 1].pf[1]), cl[i].pf[1]= Gi;
     r.add(t, r.dot(f1, gi, g1, fi)), s= r.vadd(s, r.get(t));
    } else {
     r.add(t, r.mul(g1, fi));
     const V h= OP == DIV ? r.vsub(y(i), y(i - 1)) : V{};
     gi= r.vmul(r.vsub(h, r.get(t)), f1inv), s= r.vadd(s, gi), cl[i].pf[1]= s;
    }
    pt[i]= {fi, gi}, Z[i]= r.out(s);
   }
   lo= hi;
  }
 }
public:
 explicit Solver(u64 n_): n(n_), K(std::size_t(isqrt(n_))), L(std::size_t(n_ / (isqrt(n_) + 1))) {}
 // どの表も CumSumQuotient の並び (大きさ 2K + 1)。Y は INV では使わない。
 template <Op OP> void run(const std::vector<T>& X, const std::vector<T>* Y, std::vector<T>& Z) {
  if(!K) return;  // N = 0
  pt.assign(K + 1, P2{}), cl.assign(K + 1, Cell{});
  dense<OP>(X, Y, Z);
  if(!L) return;
  triples();
  // x/a が K より大きい項 (a ≤ L/z) を大きい側の累積和で足して、z の大きいほう (x の小さいほう) から決める。
  std::vector<P2> up(L + 1);  // (G, F) の x = N/z での値
  for(std::size_t z= L; z >= 1; --z) {
   const V Fz= r.in(X[K + z]);
   A s= part[z];
   for(std::size_t a= 2, w= 2 * z; w <= L; ++a, w+= z) r.add(s, r.dot(pt[a][0], up[w][0], pt[a][1], up[w][1]));
   V Gz;
   if constexpr(OP == MUL) {
    Gz= r.in((*Y)[K + z]);
    r.add(s, r.dot(f1, Gz, g1, Fz)), Z[K + z]= r.out(r.get(s));
   } else {
    r.add(s, r.mul(g1, Fz));
    const V h= OP == DIV ? r.in((*Y)[K + z]) : r.in(T(1));
    Gz= r.vmul(r.vsub(h, r.get(s)), f1inv), Z[K + z]= r.out(Gz);
   }
   up[z]= {Gz, Fz};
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
