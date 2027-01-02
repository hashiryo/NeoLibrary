#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstring>
#include <memory>
#include <new>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/algebra/monoid/Affine.hpp"
#include "neo/base/core/util/simd.hpp"
#include "neo/base/core/util/alloc.hpp"
// 列の木。構造体 M の決まりは SegmentTree と同じで、モノイドは T、ti、op、作用は E、mp、cp (mp は区間の長さを受けてもよい)。
// M の代わりに int などの型を渡すと値を並べるだけの列になる。REV で反転を選び、可換でないモノイドを反転するときは逆順の積も持つ
// (M に using commute = void を書くと省く)。永続にはできない (永続は WeightBalancedTree)。
// - 同じ型の木は節と塊の置き場を共有するので、別の木どうしで切り貼りできる。木を写すと中身ごと写す (std::vector と同じ)。split、
//   split3、+、+= は中身を移すので、元の木は空になる (const の木から作るときは写す)。同じ木をつなぐときは、右の側を写す。
// - monoid::AffineSum<ZMod<P>> (法が定数) の道は、葉が値の配列の範囲 (最大 CAP 個、既定は 512) を持ち、範囲を同じ置き場の別の
//   葉と共有できる AVL 木。分割では範囲を分けるだけで値を写さない。高さの差の許容は 1 から始め、反転が挿入と削除の半分以上で
//   256 回を超えたら 8 に広げる。葉が増えて木が粗くなったら、全体を平らにして作り直す。区間の和は印を配らずに根から下り、
//   先祖の作用を和に当てて求める。区間の反転は、2 つの境界で木を 3 つに割り、真ん中に反転の印を付けてつなぎ直す。区間への
//   作用は端の葉だけを配列に当て、残りは印を残す。葉の中の和と作用は AVX2 で 8 個ずつ行う (値は 2P 未満のままの値、掛け算は
//   Shoup の方法)。葉の一部の和は 64 bit で足してから P で割る。
// - ほかの型の道は、節が連続する値の配列 (塊、最大 CAP 個) を持つ treap。木が扱う節の数を値の数の CAP 分の 1 ほどにして、
//   木を下りる段数を減らす。塊の長さは、列の両端を除いて MIN 以上に保つ。併合では、境目の短い塊を MIN 以上になるまで続けて
//   まとめ、1 つに収まらなければ 2 つの塊で半分ずつに分け直す (各節に部分木の左端と右端の塊の長さを持つ)。満杯の塊への挿入は
//   塊を半分ずつに割り、空になった節は外す。区間の和と作用は形を変えずに根から下り、端の塊だけを触る。塊の遅延 (自分の塊へ
//   当てる作用と反転の印) は子へ配る遅延と別に持ち、塊の反転の印は添字の読み替えで済ませる。作用のあとの節は、長さも並びも
//   変わらないので積だけを求め直す。区間の反転は、両端の塊のうち区間の外にある部分を逆順にして互いの塊へ移してから、塊の
//   境界で割って印を付ける (Library Checker の nandhagk の 402977 の方法)。移したあとの塊が CAP を超えるときだけ区間の端で
//   塊を割り、MIN より短くなった塊はつなぎ直すときに隣の塊とまとめる。ほかの型では、MIN は CAP / 4、作るときは CAP * 3 / 4 ずつ。
// procon-judge の dynamic-sequence-range-affine-range-sum などで書き比べた (記録は algo-notes の notes/sequence-tree.md)。
namespace sequence_internal {
// モノイド、作用、可換の判定は neo/base/core/algebra/concepts.hpp (Monoid、Action、Commutative)。
// 値の型と作用の型は ValueOf と ActionOf から取る。
// 節の使わない欄の型 ([[no_unique_address]] で場所を取らない)。欄ごとに別の型にする (同じ型の空の欄は同じ番地に置けない)。
template <int> struct Nil {};
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。小さい確保も 64 byte 境界にする (塊を AVX2 で読むため)。
// ::monoid::AffineSum<ZMod<P>> (P は定数) かどうか。
template <class M> struct fast_affine: std::false_type {};
template <unsigned P> struct fast_affine<::monoid::AffineSum<ZMod<P>>>: std::bool_constant<P != 0> {};
using u32= unsigned;
using u64= unsigned long long;
// 塊の中の和と 1 次関数の作用を AVX2 で 8 個ずつ行う核。値はそのままの値を 2P 未満で持つ (ZMod と同じ)。
template <unsigned P> struct Kern {
 static constexpr u32 P2= 2 * P;
 struct Act {
  __m256i m, q, c;
 };
 static Act act(const std::array<ZMod<P>, 2>& f) {
  const u32 w= f[0].val();
  return {_mm256_set1_epi32(int(w)), _mm256_set1_epi32(int(u32((u64(w) << 32) / P))), _mm256_set1_epi32(int(f[1].val()))};
 }
 [[gnu::always_inline]] static __m256i mul(__m256i x, __m256i m, __m256i q) {
  const __m256i e= _mm256_mul_epu32(x, q), o= _mm256_mul_epu32(_mm256_srli_epi64(x, 32), q);
  const __m256i h= _mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xaa);
  return _mm256_sub_epi32(_mm256_mullo_epi32(x, m), _mm256_mullo_epi32(h, _mm256_set1_epi32(int(P))));
 }
 [[gnu::always_inline]] static __m256i mul_lanes(__m256i x, __m256i m, __m256i q) {
  const __m256i e= _mm256_mul_epu32(x, q), o= _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(q, 32));
  const __m256i h= _mm256_blend_epi32(_mm256_srli_epi64(e, 32), o, 0xaa);
  return _mm256_sub_epi32(_mm256_mullo_epi32(x, m), _mm256_mullo_epi32(h, _mm256_set1_epi32(int(P))));
 }
 [[gnu::always_inline]] static __m256i add(__m256i a, __m256i b) {
  const __m256i s= _mm256_add_epi32(a, b);
  return _mm256_min_epu32(s, _mm256_sub_epi32(s, _mm256_set1_epi32(int(P2))));
 }
 static u32 hsum(__m256i s) {
  const __m128i p2= _mm_set1_epi32(int(P2));
  __m128i t= _mm_add_epi32(_mm256_castsi256_si128(s), _mm256_extracti128_si256(s, 1));
  t= _mm_min_epu32(t, _mm_sub_epi32(t, p2));
  t= _mm_add_epi32(t, _mm_shuffle_epi32(t, 0x4e));
  t= _mm_min_epu32(t, _mm_sub_epi32(t, p2));
  t= _mm_add_epi32(t, _mm_shuffle_epi32(t, 0xb1));
  t= _mm_min_epu32(t, _mm_sub_epi32(t, p2));
  return u32(_mm_cvtsi128_si32(t));
 }
 [[gnu::always_inline]] static __m256i iota8() { return _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7); }
 // 葉の範囲は配列の途中から始まることがあるので、ずれていても読める命令を使う。
 [[gnu::always_inline]] static __m256i ld(const u32* p) { return _mm256_loadu_si256((const __m256i*)p); }
 [[gnu::always_inline]] static void st(u32* p, __m256i x) { _mm256_storeu_si256((__m256i*)p, x); }
 // a[lo, hi) の和を 2P 未満で。hi を越えるレーンは 0 に伏せて足す。
 static u32 sum_range(const u32* a, int lo, int hi) {
  if(lo >= hi) return 0;
  const __m256i L= _mm256_set1_epi32(lo - 1), H= _mm256_set1_epi32(hi), step= _mm256_set1_epi32(8);
  int k= lo >> 3;
  const int ke= (hi + 7) >> 3;
  __m256i idx= _mm256_add_epi32(iota8(), _mm256_set1_epi32(k << 3)), s0= _mm256_setzero_si256(), s1= s0;
  for(; k + 1 < ke; k+= 2) {
   const __m256i i1= _mm256_add_epi32(idx, step);
   const __m256i k0= _mm256_and_si256(_mm256_cmpgt_epi32(idx, L), _mm256_cmpgt_epi32(H, idx));
   const __m256i k1= _mm256_and_si256(_mm256_cmpgt_epi32(i1, L), _mm256_cmpgt_epi32(H, i1));
   s0= add(s0, _mm256_and_si256(ld(a + (k << 3)), k0));
   s1= add(s1, _mm256_and_si256(ld(a + (k << 3) + 8), k1));
   idx= _mm256_add_epi32(i1, step);
  }
  if(k < ke) s0= add(s0, _mm256_and_si256(ld(a + (k << 3)), _mm256_and_si256(_mm256_cmpgt_epi32(idx, L), _mm256_cmpgt_epi32(H, idx))));
  return hsum(add(s0, s1));
 }
 // a[0, len) に f を当てる。別の葉と配列を共有するので、len から先には書かない。
 static void transform_all(u32* a, int len, const Act& f) {
  int k= 0;
  for(; k + 8 <= len; k+= 8) st(a + k, add(mul(ld(a + k), f.m, f.q), f.c));
  if(k < len) {
   const u32 fm= u32(_mm256_cvtsi256_si32(f.m)), fq= u32(_mm256_cvtsi256_si32(f.q)), fc= u32(_mm256_cvtsi256_si32(f.c));
   for(; k < len; ++k) {
    const u64 x= a[k];
    const u64 h= (x * fq) >> 32;
    const u32 r= u32(x * fm) - u32(h * P) + fc;
    a[k]= r >= P2 ? r - P2 : r;
   }
  }
 }
 // a[lo, hi) に f を当て、当てる前の和を 2P 未満で返す。範囲の外のレーンはそのまま書き戻す。
 // 範囲に収まる 8 個の並びは伏せる処理を省き、端の並びだけを伏せる。
 static u32 transform_range(u32* a, int lo, int hi, const Act& f) {
  const __m256i L= _mm256_set1_epi32(lo - 1), H= _mm256_set1_epi32(hi), step= _mm256_set1_epi32(8);
  int k= lo >> 3;
  const int ke= (hi + 7) >> 3, kf= (lo + 7) >> 3, kl= hi >> 3;
  __m256i idx= _mm256_add_epi32(iota8(), _mm256_set1_epi32(k << 3)), s= _mm256_setzero_si256();
  for(; k < ke && k < kf; ++k) {
   const __m256i x= ld(a + (k << 3));
   const __m256i msk= _mm256_and_si256(_mm256_cmpgt_epi32(idx, L), _mm256_cmpgt_epi32(H, idx));
   st(a + (k << 3), _mm256_blendv_epi8(x, add(mul(x, f.m, f.q), f.c), msk));
   s= add(s, _mm256_and_si256(x, msk));
   idx= _mm256_add_epi32(idx, step);
  }
  for(; k < ke && k < kl; ++k) {
   const __m256i x= ld(a + (k << 3));
   st(a + (k << 3), add(mul(x, f.m, f.q), f.c));
   s= add(s, x);
  }
  if(k < ke) idx= _mm256_add_epi32(iota8(), _mm256_set1_epi32(k << 3));
  for(; k < ke; ++k) {
   const __m256i x= ld(a + (k << 3));
   const __m256i msk= _mm256_and_si256(_mm256_cmpgt_epi32(idx, L), _mm256_cmpgt_epi32(H, idx));
   st(a + (k << 3), _mm256_blendv_epi8(x, add(mul(x, f.m, f.q), f.c), msk));
   s= add(s, _mm256_and_si256(x, msk));
   idx= _mm256_add_epi32(idx, step);
  }
  return hsum(s);
 }
 // a[0, len) のうち [lo, hi) に in を、ほかに out を当て、当てたあとの和を 2P 未満で返す。
 static u32 transform2(u32* a, int len, int lo, int hi, const Act& in, const Act& out) {
  const __m256i L= _mm256_set1_epi32(lo - 1), H= _mm256_set1_epi32(hi), N= _mm256_set1_epi32(len), step= _mm256_set1_epi32(8);
  __m256i idx= iota8(), s= _mm256_setzero_si256();
  for(int k= 0; k < len; k+= 8) {
   const __m256i x= ld(a + k);
   const __m256i msk= _mm256_and_si256(_mm256_cmpgt_epi32(idx, L), _mm256_cmpgt_epi32(H, idx));
   const __m256i m= _mm256_blendv_epi8(out.m, in.m, msk), q= _mm256_blendv_epi8(out.q, in.q, msk), c= _mm256_blendv_epi8(out.c, in.c, msk);
   const __m256i y= add(mul_lanes(x, m, q), c);
   const __m256i inlen= _mm256_cmpgt_epi32(N, idx);
   st(a + k, _mm256_blendv_epi8(x, y, inlen));
   s= add(s, _mm256_and_si256(y, inlen));
   idx= _mm256_add_epi32(idx, step);
  }
  return hsum(s);
 }
};
template <class M, bool FA= fast_affine<M>::value> struct kern_of {
 using type= void;
};
template <class M> struct kern_of<M, true> {
 using type= Kern<M::T::mod()>;
};
template <class M, bool REV= false, int B= 0> class SequenceTreap {
 using T= typename ValueOf<M>::type;
 using E= typename ActionOf<M>::type;
 static constexpr bool MO= Monoid<M>, AC= Action<M>;
 static_assert(!ActionMayFail<M>, "Sequence does not take an action whose mp returns bool (Segment Tree Beats)");
 static constexpr bool FA= sequence_internal::fast_affine<M>::value;  // 塊の中を AVX2 の核で回す
 using K= typename sequence_internal::kern_of<M>::type;
 static constexpr bool CM= FA || Commutative<M>;  // 塊の積に値を順を問わずに足せる
 static constexpr bool RS= MO && REV && !CM;  // 逆順の積も持つ
 // MIN は塊の長さの下限 (列の両端を除く)、FILL は作るときの塊の長さ。
 static constexpr int CAP= B ? B : FA ? 512 : std::clamp<int>(int(512 / sizeof(T)) / 16 * 16, 16, 128), MIN= FA ? CAP / 8 : CAP / 4,
                      FILL= FA ? CAP / 4 : std::max(1, CAP * 3 / 4);
 static_assert(!FA || CAP % 8 == 0, "AVX2 の核は塊の大きさが 8 の倍数であること");
 static_assert(0 < CAP && CAP < 65536, "塊の長さは 16 bit に収める");
 template <int I> using Nil= sequence_internal::Nil<I>;
 using S= std::conditional_t<MO, T, Nil<0>>;
 using CF= std::conditional_t<MO, T, Nil<1>>;
 using SR= std::conditional_t<RS, T, Nil<2>>;
 using CB= std::conditional_t<RS, T, Nil<3>>;
 using EA= std::conditional_t<AC, E, Nil<4>>;
 using CE= std::conditional_t<AC, E, Nil<5>>;
 enum : unsigned char { RV= 1, LZ= 2, CRV= 4, CLZ= 8 };  // RV と LZ は子へ配る分、CRV と CLZ は自分の塊の分
 struct Node {
  int l, r, cnt;
  unsigned pri;
  unsigned short len, fr, bk;  // fr と bk は部分木の左端と右端の塊の長さ
  unsigned char fl;
  [[no_unique_address]] S sum;  // 部分木の積 (作用を当てたあとの値)
  [[no_unique_address]] CF cf;  // 塊を配列の順に畳んだ積 (作用を当てたあとの値)
  [[no_unique_address]] SR rsum;  // 部分木の逆順の積
  [[no_unique_address]] CB cb;  // 塊を配列の逆順に畳んだ積
  [[no_unique_address]] EA e;  // 子へ配る作用
  [[no_unique_address]] CE ce;  // 自分の塊へ当てる作用
 };
 static Node blank(unsigned pri) {
  Node n{};
  n.pri= pri;
  if constexpr(MO) n.sum= n.cf= M::ti();
  if constexpr(RS) n.rsum= n.cb= M::ti();
  if constexpr(FA) n.e= n.ce= E{T(1), T(0)};  // FA の道は作用を恒等写像で初めて、印で分けずに合成する
  return n;
 }
 template <class U> using Vec= std::vector<U, alloc_internal::Alloc<U>>;
 static inline Vec<Node> nd= Vec<Node>(1, blank(0));  // 0 は空の木
 // 塊の配列の間隔は、CAP より 1 キャッシュ行 (64 byte) 長くする。CAP のままだと (FA の道は 2 KB)、どの塊の先頭も番地の下位の bit
 // がそろい、短い塊はキャッシュの一部の組にしか入らない (procon-judge の dynamic-sequence の和だけのケースで 5% 遅かった)。
 static constexpr std::size_t STRIDE= CAP + std::max<std::size_t>(1, 64 / sizeof(T));
 static inline Vec<T> dat;  // 節 x の塊は dat[x STRIDE, x STRIDE + len)
 static inline std::vector<int> freed;
 // 乱数の種は起動の時刻から取る (決め打ちの種は、公開したライブラリでは hack で狙える)。
 static unsigned seed() {
  const auto t= (unsigned long long)std::chrono::steady_clock::now().time_since_epoch().count();
  const unsigned v= unsigned(t ^ (t >> 32)) ^ 2463534242u;
  return v ? v : 2463534242u;
 }
 static inline unsigned rs= seed();
 static inline std::vector<int> path, path2, path3;
 static inline std::vector<char> dl1, dl2, dl3;
 static inline std::vector<T> tmp;  // 反転で入れ替える塊の外の部分を一時的に置く
 static unsigned rnd() { return rs^= rs << 13, rs^= rs >> 17, rs^= rs << 5; }
 static T* arr(int x) { return dat.data() + std::size_t(x) * STRIDE; }
 // ZMod は u32 を 1 つ持つ標準レイアウトの型なので、塊を u32 の列として読み書きする。
 static sequence_internal::u32* raw(T* a) { return reinterpret_cast<sequence_internal::u32*>(a); }
 static const sequence_internal::u32* raw(const T* a) { return reinterpret_cast<const sequence_internal::u32*>(a); }
 // dst[0, n) に src[0, n) を逆順に写す (dst と src は重ならない)。
 static void rev_copy(T* dst, const T* src, int n) {
#if defined(__x86_64__)  // 機能マクロ (__AVX2__) は #pragma の target では立たないことがある (simd.hpp)
  if constexpr(FA) {
   static_assert(sizeof(T) == 4, "FA の道の値は 32 bit");
   sequence_internal::u32* d= raw(dst);
   const sequence_internal::u32* s= raw(src);
   const __m256i idx= _mm256_setr_epi32(7, 6, 5, 4, 3, 2, 1, 0);
   int i= 0;
   for(; i + 8 <= n; i+= 8) {
    const __m256i v= _mm256_loadu_si256((const __m256i*)(s + (n - i - 8)));
    _mm256_storeu_si256((__m256i*)(d + i), _mm256_permutevar8x32_epi32(v, idx));
   }
   for(; i < n; ++i) d[i]= s[n - 1 - i];
   return;
  }
#endif
  std::reverse_copy(src, src + n, dst);
 }
 static int make(unsigned pri) {
  if(!freed.empty()) {
   const int x= freed.back();
   freed.pop_back();
   nd[x]= blank(pri);
   return x;
  }
  nd.push_back(blank(pri));
  if(dat.size() < nd.size() * STRIDE) dat.resize(std::max(nd.size() * STRIDE, dat.size() * 2));
  return (int)nd.size() - 1;
 }
 static void release(int x) { freed.push_back(x); }
 // 配列の [lo, hi) を順に (rv なら逆順に) 畳む。
 static T fold(const T* a, int lo, int hi, bool rv) {
  if constexpr(FA) return T::raw(K::sum_range(raw(a), lo, hi));
  T s= M::ti();
  if(RS && rv)
   for(int i= hi; i-- > lo;) s= M::op(s, a[i]);
  else
   for(int i= lo; i < hi; ++i) s= M::op(s, a[i]);
  return s;
 }
 // FA の道で、塊の作用を当て終えた節 x の配列の [0, k)、[k, len)、[lo, hi) の和。短い側を足し、長い側は塊の和から引く。
 static T fa_prefix(int x, int k) {
  const auto* a= raw(arr(x));
  const int len= nd[x].len;
  if(2 * k <= len) return T::raw(K::sum_range(a, 0, k));
  return nd[x].cf - T::raw(K::sum_range(a, k, len));
 }
 static T fa_suffix(int x, int k) {
  const auto* a= raw(arr(x));
  const int len= nd[x].len;
  if(2 * k >= len) return T::raw(K::sum_range(a, k, len));
  return nd[x].cf - T::raw(K::sum_range(a, 0, k));
 }
 static T fa_range(int x, int lo, int hi) {
  const auto* a= raw(arr(x));
  const int len= nd[x].len;
  if(2 * (hi - lo) <= len) return T::raw(K::sum_range(a, lo, hi));
  return nd[x].cf - (T::raw(K::sum_range(a, 0, lo)) + T::raw(K::sum_range(a, hi, len)));
 }
 // 塊の列の順の積と、その逆順の積。
 static const T& lsum(const Node& n) {
  if constexpr(RS) return n.fl & CRV ? n.cb : n.cf;
  else return n.cf;
 }
 static const T& lrsum(const Node& n) {
  if constexpr(RS) return n.fl & CRV ? n.cf : n.cb;
  else return n.cb;
 }
 // 塊の積を求め直す。塊の遅延が残っていれば、畳んだ積に当てる。
 static void recalc(int x) {
  if constexpr(MO) {
   Node& n= nd[x];
   const T* a= arr(x);
   n.cf= fold(a, 0, n.len, false);
   if constexpr(RS) n.cb= fold(a, 0, n.len, true);
   if constexpr(AC)
    if(n.fl & CLZ) {
     apply_action<M>(n.cf, n.ce, n.len);
     if constexpr(RS) apply_action<M>(n.cb, n.ce, n.len);
    }
  }
 }
 static void pull(int x) {
  Node& n= nd[x];
  const Node &L= nd[n.l], &R= nd[n.r];
  n.cnt= L.cnt + n.len + R.cnt;
  n.fr= n.l ? L.fr : n.len, n.bk= n.r ? R.bk : n.len;
  if constexpr(MO) n.sum= M::op(M::op(L.sum, lsum(n)), R.sum);
  if constexpr(RS) n.rsum= M::op(M::op(R.rsum, lrsum(n)), L.rsum);
 }
 // 長さも並びも変えない操作のあとに、積だけを求め直す。
 static void pull_sum(int x) {
  Node& n= nd[x];
  const Node &L= nd[n.l], &R= nd[n.r];
  if constexpr(MO) n.sum= M::op(M::op(L.sum, lsum(n)), R.sum);
  if constexpr(RS) n.rsum= M::op(M::op(R.rsum, lrsum(n)), L.rsum);
 }
 static void aff(int x, const E& e) {
  Node& n= nd[x];
  if constexpr(MO) {
   apply_action<M>(n.sum, e, n.cnt), apply_action<M>(n.cf, e, n.len);
   if constexpr(RS) apply_action<M>(n.rsum, e, n.cnt), apply_action<M>(n.cb, e, n.len);
  }
  if constexpr(FA) M::cp(n.e, e), M::cp(n.ce, e);
  else {
   if(n.fl & LZ) M::cp(n.e, e);
   else n.e= e;
   if(n.fl & CLZ) M::cp(n.ce, e);
   else n.ce= e;
  }
  n.fl|= LZ | CLZ;
 }
 static void tog(int x) {
  Node& n= nd[x];
  std::swap(n.l, n.r), std::swap(n.fr, n.bk);
  if constexpr(RS) std::swap(n.sum, n.rsum);
  n.fl^= RV | CRV;
 }
 static void push(int x) {
  Node& n= nd[x];
  if constexpr(REV)
   if(n.fl & RV) {
    if(n.l) tog(n.l);
    if(n.r) tog(n.r);
    n.fl&= ~RV;
   }
  if constexpr(AC)
   if(n.fl & LZ) {
    const E e= n.e;
    if(n.l) aff(n.l, e);
    if(n.r) aff(n.r, e);
    n.fl&= ~LZ;
    if constexpr(FA) n.e= E{T(1), T(0)};
   }
 }
 // 塊の遅延の作用を配列に当てる (反転の印は残す)。
 static void materialize(int x) {
  if constexpr(AC) {
   Node& n= nd[x];
   if(!(n.fl & CLZ)) return;
   T* a= arr(x);
   if constexpr(FA) K::transform_all(raw(a), n.len, K::act(n.ce)), n.ce= E{T(1), T(0)};
   else
    for(int i= 0; i < n.len; ++i) apply_action<M>(a[i], n.ce, 1);
   n.fl&= ~CLZ;
  }
 }
 // 作用を当てて、配列を列の順に並べる。
 static void forward(int x) {
  materialize(x);
  if constexpr(REV) {
   Node& n= nd[x];
   if(n.fl & CRV) {
    std::reverse(arr(x), arr(x) + n.len), n.fl&= ~CRV;
    if constexpr(RS) std::swap(n.cf, n.cb);
   }
  }
 }
 static int phys(const Node& n, int o) { return REV && (n.fl & CRV) ? n.len - 1 - o : o; }
 // 塊の中の列の順の [cl, cr) の積。
 static T part_sum(int x, int cl, int cr) {
  const Node& n= nd[x];
  const bool rv= REV && (n.fl & CRV);
  const int pl= rv ? n.len - cr : cl, pr= rv ? n.len - cl : cr;
  if constexpr(FA) {
   // 部分が塊の半分より長ければ、残りの部分の和を塊の和から引く (和は引ける)。
   const int w= pr - pl;
   const auto* a= raw(arr(x));
   const bool lz= n.fl & CLZ;
   if(2 * w <= n.len) {
    const T s= T::raw(K::sum_range(a, pl, pr));
    return lz ? n.ce[0] * s + n.ce[1] * T(w) : s;
   }
   const T s= T::raw(K::sum_range(a, 0, pl)) + T::raw(K::sum_range(a, pr, n.len));
   return n.cf - (lz ? n.ce[0] * s + n.ce[1] * T(n.len - w) : s);
  }
  T s= fold(arr(x), pl, pr, rv);
  if constexpr(AC)
   if(n.fl & CLZ) apply_action<M>(s, n.ce, cr - cl);
  return s;
 }
 // 塊の中の列の順の [cl, cr) (塊の全体ではない) に e を当てる。
 static void part_apply(int x, int cl, int cr, const E& e) {
  if constexpr(FA) {
   Node& n= nd[x];
   const bool rv= REV && (n.fl & CRV);
   const int len= n.len, pl= rv ? len - cr : cl, pr= rv ? len - cl : cr;
   auto* a= raw(arr(x));
   if(n.fl & CLZ) {  // 残っている塊の遅延と合わせて 1 回で書く (区間の内は遅延のあとに e、外は遅延だけ)
    const E in{e[0] * n.ce[0], e[0] * n.ce[1] + e[1]};
    n.cf= T::raw(K::transform2(a, len, pl, pr, K::act(in), K::act(n.ce)));
    n.fl&= ~CLZ, n.ce= E{T(1), T(0)};
   } else {
    const T old= T::raw(K::transform_range(a, pl, pr, K::act(e)));
    n.cf+= (e[0] - T(1)) * old + e[1] * T(pr - pl);
   }
   return;
  }
  materialize(x);
  const Node& n= nd[x];
  const bool rv= REV && (n.fl & CRV);
  const int pl= rv ? n.len - cr : cl, pr= rv ? n.len - cl : cr;
  T* a= arr(x);
  for(int i= pl; i < pr; ++i) apply_action<M>(a[i], e, 1);
  recalc(x);
 }
 // 先頭の k 個を a に、残りを b に分ける。k が塊の中に落ちたら、塊を 2 つの節に割る。
 static void split(int x, int k, int& a, int& b) {
  if(!x) return void(a= b= 0);
  push(x);
  const int ls= nd[nd[x].l].cnt, len= nd[x].len;
  if(k <= ls) {
   int p, q;
   split(nd[x].l, k, p, q);
   nd[x].l= q, pull(x), a= p, b= x;
  } else if(k >= ls + len) {
   int p, q;
   split(nd[x].r, k - ls - len, p, q);
   nd[x].r= p, pull(x), a= x, b= q;
  } else {
   const int o= k - ls;
   forward(x);
   const int y= make(rnd());
   std::copy(arr(x) + o, arr(x) + len, arr(y));
   if constexpr(FA) {
    const T s= fa_prefix(x, o);
    nd[y].cf= nd[x].cf - s, nd[x].cf= s;
   }
   nd[y].len= len - o, nd[x].len= o;
   if constexpr(!FA) recalc(x), recalc(y);
   pull(y);
   const int r= nd[x].r;
   nd[x].r= 0, pull(x);
   a= x, b= merge_(y, r);
  }
 }
 static int merge_(int a, int b) {
  if(!a || !b) return a | b;
  if(nd[a].pri > nd[b].pri) {
   push(a);
   const int r= merge_(nd[a].r, b);
   nd[a].r= r, pull(a);
   return a;
  }
  push(b);
  const int l= merge_(a, nd[b].l);
  nd[b].l= l, pull(b);
  return b;
 }
 // b の先頭の塊の節を外して返す (塊は列の順に並べてある)。b には残りを入れる。
 static int take_first(int& b) {
  path.clear();
  int x= b;
  for(;;) {
   push(x);
   if(!nd[x].l) break;
   path.push_back(x), x= nd[x].l;
  }
  const int r= nd[x].r;
  if(path.empty()) b= r;
  else nd[path.back()].l= r;
  for(int k= (int)path.size(); k--;) pull(path[k]);
  forward(x);
  return x;
 }
 // a の末尾の塊に、節 f の塊 (列の順に並べてある) を足して、f を外す。塊の積は 2 つの塊の積から求める。
 static void absorb_last(int a, int f) {
  path.clear();
  int x= a;
  for(;;) {
   push(x), path.push_back(x);
   if(!nd[x].r) break;
   x= nd[x].r;
  }
  forward(x);
  std::copy(arr(f), arr(f) + nd[f].len, arr(x) + nd[x].len);
  nd[x].len+= nd[f].len;
  if constexpr(MO) nd[x].cf= M::op(nd[x].cf, nd[f].cf);
  if constexpr(RS) nd[x].cb= M::op(nd[f].cb, nd[x].cb);
  for(int k= (int)path.size(); k--;) pull(path[k]);
  release(f);
 }
 // a の末尾の塊と b の先頭の塊を、長さが半分ずつになるように移し合う (どちらかが MIN より短く、1 つに収まらないとき)。
 static void rebalance(int a, int b) {
  path.clear(), path2.clear();
  int x= a, y= b;
  for(;;) {
   push(x), path.push_back(x);
   if(!nd[x].r) break;
   x= nd[x].r;
  }
  for(;;) {
   push(y), path2.push_back(y);
   if(!nd[y].l) break;
   y= nd[y].l;
  }
  forward(x), forward(y);
  const int nx= nd[x].len, ny= nd[y].len, tg= (nx + ny) / 2;
  T *X= arr(x), *Y= arr(y);
  if(nx < tg) {  // y の先頭の m 個を x の末尾へ
   const int m= tg - nx;
   if constexpr(FA) {
    const T s= fa_prefix(y, m);
    nd[x].cf+= s, nd[y].cf-= s;
   }
   std::copy(Y, Y + m, X + nx), std::move(Y + m, Y + ny, Y);
  } else if(nx > tg) {  // x の末尾の m 個を y の先頭へ
   const int m= nx - tg;
   if constexpr(FA) {
    const T s= fa_suffix(x, tg);
    nd[x].cf-= s, nd[y].cf+= s;
   }
   std::move_backward(Y, Y + ny, Y + ny + m), std::copy(X + tg, X + nx, Y);
  }
  nd[x].len= tg, nd[y].len= nx + ny - tg;
  if constexpr(!FA) recalc(x), recalc(y);
  pull_path(path), pull_path(path2);
 }
 // 併合。境目の塊のどちらかが MIN より短いあいだ、1 つの塊に収まればまとめ、収まらなければ半分ずつに分け直してからつなぐ。
 static int merge(int a, int b) {
  while(a && b && (nd[a].bk < MIN || nd[b].fr < MIN)) {
   if(nd[a].bk + nd[b].fr <= CAP) {
    const int f= take_first(b);
    absorb_last(a, f);
   } else {
    rebalance(a, b);
    break;
   }
  }
  return merge_(a, b);
 }
 static T prod(int x, int l, int r) {
  if(!x || l >= r) return M::ti();
  if(l == 0 && r == nd[x].cnt) return nd[x].sum;
  push(x);
  const int ls= nd[nd[x].l].cnt, len= nd[x].len;
  T s= M::ti();
  if(l < ls) s= prod(nd[x].l, l, std::min(r, ls));
  const int cl= std::max(l - ls, 0), cr= std::min(r - ls, len);
  if(cl < cr) s= M::op(s, cl == 0 && cr == len ? lsum(nd[x]) : part_sum(x, cl, cr));
  if(r > ls + len) s= M::op(s, prod(nd[x].r, std::max(l - ls - len, 0), r - ls - len));
  return s;
 }
 static void apply(int x, int l, int r, const E& e) {
  if(!x || l >= r) return;
  if(l == 0 && r == nd[x].cnt) return aff(x, e);
  push(x);
  const int ls= nd[nd[x].l].cnt, len= nd[x].len;
  if(l < ls) apply(nd[x].l, l, std::min(r, ls), e);
  const int cl= std::max(l - ls, 0), cr= std::min(r - ls, len);
  if(cl < cr) {
   if(cl == 0 && cr == len) {
    Node& n= nd[x];
    if constexpr(MO) {
     apply_action<M>(n.cf, e, len);
     if constexpr(RS) apply_action<M>(n.cb, e, len);
    }
    if constexpr(FA) M::cp(n.ce, e);
    else if(n.fl & CLZ) M::cp(n.ce, e);
    else n.ce= e;
    n.fl|= CLZ;
   } else part_apply(x, cl, cr, e);
  }
  if(r > ls + len) apply(nd[x].r, std::max(l - ls - len, 0), r - ls - len, e);
  if constexpr(AC) pull_sum(x);
  else pull(x);
 }
 // 根 rt から位置 i を含む塊まで、遅延を配りながら下りる。end が真なら塊の後ろの端も含める。o に塊の中の位置を入れる。
 static int descend(int rt, int i, bool end, std::vector<int>& ps, int& o) {
  ps.clear();
  int x= rt;
  o= i;
  for(;;) {
   push(x), ps.push_back(x);
   const int ls= nd[nd[x].l].cnt;
   if(o < ls) x= nd[x].l;
   else if(o < ls + nd[x].len + (end ? 1 : 0)) {
    o-= ls;
    return x;
   } else o-= ls + nd[x].len, x= nd[x].r;
  }
 }
 // descend と同じで、下りた向き (左なら 1) を dl に記録する。
 static int descend_dir(int rt, int i, std::vector<int>& ps, std::vector<char>& dl, int& o) {
  ps.clear(), dl.clear();
  int x= rt;
  o= i;
  for(;;) {
   push(x), ps.push_back(x);
   const int ls= nd[nd[x].l].cnt;
   if(o < ls) dl.push_back(1), x= nd[x].l;
   else if(o < ls + nd[x].len) {
    o-= ls;
    return x;
   } else o-= ls + nd[x].len, dl.push_back(0), x= nd[x].r;
  }
 }
 static void pull_path(const std::vector<int>& ps) {
  for(int k= (int)ps.size(); k--;) pull(ps[k]);
 }
 // 根からの道 ps (遅延を配ってあること) を下からたどって木を割る。L と R には道の末尾の節で割った左と右の木を入れて呼ぶ。
 // dl[k] は ps[k + 1] が ps[k] の左の子かどうか。道の上の節は、左へ下りたなら R の根に、右へ下りたなら L の根になる。
 static void split_up(const std::vector<int>& ps, const std::vector<char>& dl, int& L, int& R) {
  for(int k= (int)ps.size() - 1; k--;) {
   const int p= ps[k];
   if(dl[k]) nd[p].l= R, pull(p), R= p;
   else nd[p].r= L, pull(p), L= p;
  }
 }
 // 塊の中の列の順の位置 o に v を入れる (空きがあること)。
 static void put(int x, int o, const T& v) {
  materialize(x);
  Node& n= nd[x];
  T* a= arr(x);
  const int p= REV && (n.fl & CRV) ? n.len - o : o;
  std::move_backward(a + p, a + n.len, a + n.len + 1);
  a[p]= v, ++n.len;
  if constexpr(MO) {
   if constexpr(CM) n.cf= M::op(n.cf, v);  // 可換なので順は問わない
   else recalc(x);
  }
 }
 static void collect(int x, std::vector<T>& out) {
  if(!x) return;
  push(x), forward(x);
  collect(nd[x].l, out);
  out.insert(out.end(), arr(x), arr(x) + nd[x].len);
  collect(nd[x].r, out);
 }
 template <class F> static int build(const F& at, int n, int lo, int hi, int depth) {  // 塊の番号の [lo, hi)
  if(lo >= hi) return 0;
  constexpr int H= FILL;
  const int m= (lo + hi) / 2;
  const int x= make(~0u - (unsigned(depth) << 24) - (rnd() & 0xffffffu));  // 浅いほど優先度が高い
  const int s= m * H, e= std::min(s + H, n);
  T* a= arr(x);
  for(int i= s; i < e; ++i) a[i - s]= at(i);
  nd[x].len= e - s, recalc(x);
  const int l= build(at, n, lo, m, depth + 1), r= build(at, n, m + 1, hi, depth + 1);
  nd[x].l= l, nd[x].r= r, pull(x);
  return x;
 }
 template <class F> static int build(const F& at, int n) {
  constexpr int H= FILL;
  return build(at, n, 0, (n + H - 1) / H, 0);
 }
 // 根 x の部分木の塊を、遅延を当てて列の順に並べてから、新しい節に写して順に ns に足す。写し元の列は変わらない。
 static void copy_blocks(int x, std::vector<int>& ns) {
  if(!x) return;
  push(x), forward(x);
  copy_blocks(nd[x].l, ns);
  const int y= make(0);
  const int len= nd[x].len;
  std::copy(arr(x), arr(x) + len, arr(y));
  nd[y].len= len;
  if constexpr(MO) nd[y].cf= nd[x].cf;
  if constexpr(RS) nd[y].cb= nd[x].cb;
  ns.push_back(y);
  copy_blocks(nd[x].r, ns);
 }
 // 節の列 ns[lo, hi) を、build と同じ決め方の優先度で釣り合った木にする。写し元の優先度を写すと、写しを何度もつないだとき
 // に同じ優先度が並んで木が偏る。
 static int link_blocks(const std::vector<int>& ns, int lo, int hi, int depth) {
  if(lo >= hi) return 0;
  const int m= (lo + hi) / 2, x= ns[m];
  nd[x].pri= ~0u - (unsigned(depth) << 24) - (rnd() & 0xffffffu);
  const int l= link_blocks(ns, lo, m, depth + 1), r= link_blocks(ns, m + 1, hi, depth + 1);
  nd[x].l= l, nd[x].r= r, pull(x);
  return x;
 }
 static int clone(int x) {
  if(!x) return 0;
  std::vector<int> ns;
  copy_blocks(x, ns);
  return link_blocks(ns, 0, (int)ns.size(), 0);
 }
 // 部分木の節を置き場に戻す。
 static void drop(int x) {
  if(!x) return;
  drop(nd[x].l), drop(nd[x].r), release(x);
 }
 // 中身を取り出して、s を空にする。const の左辺値は写す。ほかの型 (std::vector など) は木にしてから取り出す。
 template <class X> static int take(X&& s) {
  if constexpr(!std::is_same_v<std::remove_cvref_t<X>, SequenceTreap>) {
   SequenceTreap t(std::forward<X>(s));
   return std::exchange(t.root, 0);
  } else if constexpr(std::is_const_v<std::remove_reference_t<X>>) return clone(s.root);
  else return std::exchange(s.root, 0);
 }
 // a の中身のあとに b の中身をつないだ木の根。a と b が同じ木なら b の側は写す。
 template <class X, class Y> static int joined(X&& a, Y&& b) {
  bool same= false;
  if constexpr(std::is_same_v<std::remove_cvref_t<Y>, SequenceTreap>) same= std::addressof(a) == std::addressof(b);
  const int x= take(std::forward<X>(a));
  const int y= same ? clone(x) : take(std::forward<Y>(b));
  return merge(x, y);
 }
 int root= 0;
 static SequenceTreap of(int rt) {
  SequenceTreap s;
  s.root= rt;
  return s;
 }
public:
 SequenceTreap()= default;
 // 写すと中身ごと写し、移すと元は空になる。代入で上書きした中身の節は置き場に戻す。
 SequenceTreap(const SequenceTreap& o): root(clone(o.root)) {}
 SequenceTreap(SequenceTreap&& o) noexcept: root(std::exchange(o.root, 0)) {}
 SequenceTreap& operator=(const SequenceTreap& o) {
  if(this != &o) drop(root), root= clone(o.root);
  return *this;
 }
 SequenceTreap& operator=(SequenceTreap&& o) noexcept {
  if(this != &o) drop(root), root= std::exchange(o.root, 0);
  return *this;
 }
 explicit SequenceTreap(int n, const T& v= T()) { root= build([&](int) { return v; }, n); }
 SequenceTreap(const std::vector<T>& v) { root= build([&](int i) { return v[i]; }, (int)v.size()); }
 template <class It, std::enable_if_t<!std::is_integral_v<It>, int> = 0> SequenceTreap(It bg, It ed) {
  const std::vector<T> v(bg, ed);
  root= build([&](int i) { return v[i]; }, (int)v.size());
 }
 int size() const { return nd[root].cnt; }
 bool empty() const { return !root; }
 // 空の列にする。節は置き場に戻す。
 void clear() { drop(root), root= 0; }
 // この型の木を全部捨て、置き場を空にする。前に作った木は使えなくなる。
 static void reset() { nd.resize(1), freed.clear(); }
 // split、split3、+、+= は中身を移すので、この列 (+ と += は右の列も) は空になる。const の列は写してから使う。
 std::pair<SequenceTreap, SequenceTreap> split(int k) {
  int a, b;
  split(take(*this), k, a, b);
  return {of(a), of(b)};
 }
 std::tuple<SequenceTreap, SequenceTreap, SequenceTreap> split3(int l, int r) {
  int a, b, c;
  split(take(*this), r, b, c);
  split(b, l, a, b);
  return {of(a), of(b), of(c)};
 }
 template <class Y> requires std::is_convertible_v<Y&&, SequenceTreap>
 SequenceTreap& operator+=(Y&& rhs) { return root= joined(*this, std::forward<Y>(rhs)), *this; }
 template <class Y> requires std::is_convertible_v<Y&&, SequenceTreap>
 SequenceTreap operator+(Y&& rhs) & { return of(joined(*this, std::forward<Y>(rhs))); }
 template <class Y> requires std::is_convertible_v<Y&&, SequenceTreap>
 SequenceTreap operator+(Y&& rhs) && { return of(joined(*this, std::forward<Y>(rhs))); }
 template <class Y> requires std::is_convertible_v<Y&&, SequenceTreap>
 SequenceTreap operator+(Y&& rhs) const& { return of(joined(std::as_const(*this), std::forward<Y>(rhs))); }
 void insert(int k, const T& v) {
  if(!root) {
   root= make(rnd());
   arr(root)[0]= v, nd[root].len= 1, recalc(root), pull(root);
   return;
  }
  int o;
  const int x= descend(root, k, true, path2, o);
  if(nd[x].len < CAP) {
   put(x, o, v);
   pull_path(path2);
   return;
  }
  // 満杯なら、前半を x に残して後半を新しい節 y に移し、y を x のすぐ後ろへつなぐ。
  forward(x);
  constexpr int H= CAP / 2;
  const int y= make(rnd());
  std::copy(arr(x) + H, arr(x) + CAP, arr(y));
  if constexpr(FA) {
   const T s= fa_suffix(x, H);
   nd[y].cf= s, nd[x].cf-= s;
  }
  nd[y].len= CAP - H, nd[x].len= H;
  if constexpr(!FA) recalc(x), recalc(y);
  if(o <= H) put(x, o, v);
  else put(y, o - H, v);
  pull(y), pull_path(path2);
  int a, b;
  split(root, k - o + nd[x].len, a, b);
  root= merge_(merge_(a, y), b);
 }
 void push_back(const T& v) { insert(size(), v); }
 void push_front(const T& v) { insert(0, v); }
 T erase(int k) {
  int o;
  const int x= descend(root, k, false, path2, o);
  Node& n= nd[x];
  T* a= arr(x);
  const int p= phys(n, o);
  T v= a[p];
  if constexpr(AC)
   if(n.fl & CLZ) apply_action<M>(v, n.ce, 1);
  std::move(a + p + 1, a + n.len, a + p);
  --n.len;
  if(!n.len) {  // 空になった節を外す (x の遅延は descend で配ってある)
   const int m= merge_(n.l, n.r);
   path2.pop_back();
   if(path2.empty()) root= m;
   else {
    const int par= path2.back();
    (nd[par].l == x ? nd[par].l : nd[par].r)= m;
   }
   release(x);
  } else if constexpr(FA) n.cf-= v;
  else recalc(x);
  pull_path(path2);
  return v;
 }
 T pop_back() { return erase(size() - 1); }
 T pop_front() { return erase(0); }
 T get(int k) {
  int o;
  const int x= descend(root, k, false, path2, o);
  T v= arr(x)[phys(nd[x], o)];
  if constexpr(AC)
   if(nd[x].fl & CLZ) apply_action<M>(v, nd[x].ce, 1);
  return v;
 }
 T operator[](int k) { return get(k); }
 void set(int k, const T& v) {
  int o;
  const int x= descend(root, k, false, path2, o);
  materialize(x);
  T& w= arr(x)[phys(nd[x], o)];
  if constexpr(FA) nd[x].cf+= v - w, w= v;
  else w= v, recalc(x);
  pull_path(path2);
 }
 void mul(int k, const T& v) {
  static_assert(MO, "mul はモノイドがあるときだけ");
  int o;
  const int x= descend(root, k, false, path2, o);
  materialize(x);
  T& w= arr(x)[phys(nd[x], o)];
  w= M::op(w, v);
  if constexpr(CM) nd[x].cf= M::op(nd[x].cf, v);
  else recalc(x);
  pull_path(path2);
 }
 T prod(int l, int r) {
  static_assert(MO, "prod はモノイドがあるときだけ");
  return prod(root, l, r);
 }
 T all_prod() const {
  static_assert(MO, "all_prod はモノイドがあるときだけ");
  return nd[root].sum;
 }
 void apply(int l, int r, const E& e) {
  static_assert(AC, "apply は作用があるときだけ");
  apply(root, l, r, e);
 }
 void reverse() {
  static_assert(REV, "reverse は REV のときだけ");
  if(root) tog(root);
 }
 void reverse(int l, int r) {
  static_assert(REV, "reverse は REV のときだけ");
  if(r - l < 2) return;
  int i, jj;
  const int u= descend_dir(root, l, path, dl1, i);
  const int v= descend_dir(root, r - 1, path2, dl2, jj);
  const int j= jj + 1;
  if(u == v) {  // 塊の中だけの反転
   const Node& n= nd[u];
   const bool rv= n.fl & CRV;
   const int pl= rv ? n.len - j : i, pr= rv ? n.len - i : j;
   std::reverse(arr(u) + pl, arr(u) + pr);
   if constexpr(RS) recalc(u), pull_path(path);
   return;
  }
  const int nu= nd[u].len, nv= nd[v].len, tail= nv - j, newu= tail + nu - i, newv= j + i;
  if(newu > CAP || newv > CAP) {  // 入れ替えると塊に収まらないので、区間の端で塊を割る
   int a, b, c;
   split(root, l, a, b);
   split(b, r - l, b, c);
   tog(b);
   root= merge(merge(a, b), c);
   return;
  }
  if(i || tail) {
   // u の [0, i) と v の [j, nv) を逆順にして入れ替える: u = rev(v[j, nv)) + u[i, nu)、v = v[0, j) + rev(u[0, i))。
   // 塊の反転の印は残したまま、外の部分だけを書き換える (印の付いた塊の配列は列の逆順)。
   // 移す 2 つの部分のうち短い方を一時の配列に写し、長い方は写し先へ直接写す。
   materialize(u), materialize(v);
   const bool ru= nd[u].fl & CRV, rv= nd[v].fl & CRV;
   T *U= arr(u), *V= arr(v);
   const int up= ru ? nu - i : 0, vp= rv ? 0 : j;  // 外の部分の配列の上の位置
   if constexpr(FA) {
    const T su= fa_range(u, up, up + i), sv= fa_range(v, vp, vp + tail);
    nd[u].cf+= sv - su, nd[v].cf+= su - sv;
   }
   if((int)tmp.size() != CAP) tmp.resize(CAP);
   T *A= U + up, *Mv= V + vp, *Tp= tmp.data();
   const bool rev= ru == rv;
   if(i <= tail) {  // u の外の部分を一時に写し、v の外の部分を直接 u へ写す
    std::copy(A, A + i, Tp);
    if(ru) {  // u の配列は v[j, nv) + u[i, nu)
     if(rev) rev_copy(U + nu - i, Mv, tail);
     else std::copy(Mv, Mv + tail, U + nu - i);
    } else {  // u の配列は rev(v[j, nv)) + u[i, nu)
     if(tail > i) std::move_backward(U + i, U + nu, U + newu);
     if(rev) rev_copy(U, Mv, tail);
     else std::copy(Mv, Mv + tail, U);
    }
    if(rv) {  // v の配列は u[0, i) + rev(v[0, j))
     if(i < tail) std::move(V + tail, V + nv, V + i);
     if(rev) rev_copy(V, Tp, i);
     else std::copy(Tp, Tp + i, V);
    } else {  // v の配列は v[0, j) + rev(u[0, i))
     if(rev) rev_copy(V + j, Tp, i);
     else std::copy(Tp, Tp + i, V + j);
    }
   } else {  // v の外の部分を一時に写し、u の外の部分を直接 v へ写す
    std::copy(Mv, Mv + tail, Tp);
    if(rv) {  // v の配列は u[0, i) + rev(v[0, j))
     if(i > tail) std::move_backward(V + tail, V + nv, V + newv);
     if(rev) rev_copy(V, A, i);
     else std::copy(A, A + i, V);
    } else {  // v の配列は v[0, j) + rev(u[0, i))
     if(rev) rev_copy(V + j, A, i);
     else std::copy(A, A + i, V + j);
    }
    if(ru) {  // u の配列は v[j, nv) + u[i, nu)
     if(rev) rev_copy(U + nu - i, Tp, tail);
     else std::copy(Tp, Tp + tail, U + nu - i);
    } else {  // u の配列は rev(v[j, nv)) + u[i, nu)
     std::move(U + i, U + nu, U + tail);
     if(rev) rev_copy(U, Tp, tail);
     else std::copy(Tp, Tp + tail, U);
    }
   }
   nd[u].len= newu, nd[v].len= newv;
   if constexpr(!FA) recalc(u), recalc(v);
  }
  // 塊の境目 (u の先頭と v の末尾) で、下りた 2 本の道を下からたどって割る (根から下り直さない。道の節の積もここで求め直す)。
  // 1 本目で u の前で割ると、2 本目の道のうち u より前の節 (u の道が右へ下りた共通の節) は左の木へ移るので、2 本目は残りの節で割る。
  std::size_t m= 0;  // 共通の道の長さ (path[m - 1] が分かれ目の節)
  while(m < path.size() && m < path2.size() && path[m] == path2[m]) ++m;
  int a= nd[u].l, b= u;
  nd[u].l= 0, pull(u);
  split_up(path, dl1, a, b);
  path3.clear(), dl3.clear();
  for(std::size_t k= 0; k + 1 < m; ++k)
   if(dl1[k]) path3.push_back(path2[k]), dl3.push_back(1);
  for(std::size_t k= m - 1; k < path2.size(); ++k) path3.push_back(path2[k]), dl3.push_back(k + 1 < path2.size() ? dl2[k] : 0);
  int bm= v, c= nd[v].r;
  nd[v].r= 0, pull(v);
  split_up(path3, dl3, bm, c);
  tog(bm);
  root= merge(merge(a, bm), c);
 }
 std::vector<T> dump() {
  std::vector<T> out;
  out.reserve(size());
  collect(root, out);
  return out;
 }
};

// 高速な道 (monoid::AffineSum<ZMod<P>>) の木。葉が値の配列の範囲 (最大 CAP 個) を持ち、分割では範囲を分けるだけで値を写さない。
// 節は高さを持ち、左右の高さの差を許容 (始めは 1、反転が多いときは 8) 以下に保つ AVL 木。併合は高い方の背を下りて間の節をはさむ。
// 葉の範囲は同じ置き場の別の葉と共有でき、範囲を延ばすときだけ複製する。葉が増えて木が粗くなったら全体を平らにして作り直す。
// 区間の反転は 2 つの境界で木を 3 つに割り、真ん中に反転の印を付けてつなぎ直す (値を写さない)。
// 区間の和は印を配らずに根から下り、先祖の作用を和に当てながら求める。
template <class M, bool REV, int B> class SequenceAvl {
 using T= typename ValueOf<M>::type;
 using E= typename ActionOf<M>::type;
 static constexpr bool MO= Monoid<M>, AC= Action<M>;
 static_assert(MO && AC, "SequenceAvl はモノイドと作用があるときだけ");
 using K= Kern<M::T::mod()>;
 static constexpr u32 P= M::T::mod(), P2= 2 * P;
 static constexpr int CAP= B ? B : 512, PAD= 8, kShortReverse= 32;
 static_assert(CAP % 8 == 0, "AVX2 の核は塊の大きさが 8 の倍数であること");
 static_assert(0 < CAP && CAP < 65536, "塊の長さは 16 bit に収める");
 enum : unsigned char { FM= 1, FR= 2 };  // FM: 子へ配る作用が残っている、FR: 子の列が逆順
 struct Branch {
  int ch[2], cnt, lcnt;  // ch[0] が左 (FR のときは flip で入れ替え済み)、lcnt は左の要素数
  T sum;
  E pend;
  unsigned char h, fl;
 };
 struct Leaf {
  int storage, cnt;
  T sum;
  E pend;
  unsigned short off;
  unsigned char fl;
 };
 struct Storage {
  u32 v[CAP + PAD];  // PAD は 8 個ずつの読み書きが端を越えないための余白
  int owners;        // 使用中はこの貯蔵を指す葉の数、空きのときは次の空きの番号
  using no_init= void;
 };
 template <class U> using Vec= std::vector<U, alloc_internal::Alloc<U>>;
 template <class U> using VecN= std::vector<U, alloc_internal::AllocNoInit<U>>;
 static inline Vec<Branch> br= Vec<Branch>(1);
 static inline Vec<Leaf> lf= Vec<Leaf>(1);
 static inline VecN<Storage> st= VecN<Storage>();
 static inline std::vector<int> fbr, flf;
 static inline int fst= -1;
 static inline VecN<T> buf;
 // 高さの差の許容と、反転・挿入削除の回数 (同じ型の木で共有する。reset で戻る)。
 static inline int imb= 1;
 static inline unsigned revs= 0, pts= 0;
 [[gnu::always_inline]] static T sum_of(int r) { return r > 0 ? br[r].sum : lf[-r].sum; }
 [[gnu::always_inline]] static int sz(int r) { return r > 0 ? br[r].cnt : lf[-r].cnt; }
 [[gnu::always_inline]] static int ht(int r) { return r > 0 ? br[r].h : (r < 0 ? 1 : 0); }
 [[gnu::always_inline]] static u32* raw(T* a) { return reinterpret_cast<u32*>(a); }
 [[gnu::always_inline]] static const u32* raw(const T* a) { return reinterpret_cast<const u32*>(a); }
 [[gnu::always_inline]] static u32* data_of(const Leaf& l) { return st[l.storage].v + l.off; }
 [[gnu::always_inline]] static u32* data_of_slot(int slot) { return data_of(lf[slot]); }
 // 生の値の列の [lo, hi) の和。値は 2P 未満なので、64 bit で足してから P で割る。
 static u32 scalar_sum(const u32* a, int lo, int hi) {
  u64 s= 0;
  for(int i= lo; i < hi; ++i) s+= a[i];
  return u32(s % P);
 }
 // 和に作用を当てる (和は区間の長さとともに 1 次に変わる)。値は P 未満に直す。
 [[gnu::always_inline]] static T affine_sum(T s, const E& e, int len) {
  const u64 m= e[0].val(), c= e[1].val();
  return T::raw(u32((m * s.val() + c * u64(len)) % P));
 }
 // pre のあとに suf を当てる合成 (pre <- suf o pre)。
 [[gnu::always_inline]] static void compose(E& pre, const E& suf) {
  const u64 a= suf[0].val(), b= suf[1].val(), x= pre[0].val(), y= pre[1].val();
  pre[0]= T::raw(u32(a * x % P));
  pre[1]= T::raw(u32((a * y + b) % P));
 }
 template <class N> [[gnu::always_inline]] static void apply_body(N& n, const E& e) {
  n.sum= affine_sum(n.sum, e, n.cnt);
  if(n.fl & FM) compose(n.pend, e);
  else n.pend= e, n.fl|= FM;
 }
 [[gnu::always_inline]] static void apply_node(int r, const E& e) {
  if(r > 0) apply_body(br[r], e);
  else apply_body(lf[-r], e);
 }
 [[gnu::always_inline]] static void flip(int r) {
  if constexpr(REV) {
   if(r > 0) {
    Branch& b= br[r];
    const int c= b.ch[0];
    b.ch[0]= b.ch[1], b.ch[1]= c;
    b.lcnt= b.cnt - b.lcnt;
    b.fl^= FR;
   } else lf[-r].fl^= FR;
  }
 }
 [[gnu::always_inline]] static void push(int r) {
  const unsigned f= br[r].fl;
  if constexpr(REV) {
   if(f == FR) {
    flip(br[r].ch[0]), flip(br[r].ch[1]);
    br[r].fl= 0;
    return;
   }
  }
  if(f & (FM | (REV ? FR : 0))) push_slow(r, f);
 }
 [[gnu::noinline]] static void push_slow(int r, unsigned f) {
  Branch& b= br[r];
  unsigned nf= f;
  if(f & FM) {
   const E e= b.pend;
   apply_node(b.ch[0], e), apply_node(b.ch[1], e);
   nf&= ~unsigned(FM);
  }
  if constexpr(REV) if(f & FR) {
   flip(b.ch[0]), flip(b.ch[1]);
   nf&= ~unsigned(FR);
  }
  b.fl= (unsigned char)nf;
 }
 [[gnu::always_inline]] static void pull(int x) {
  Branch& b= br[x];
  const int l= b.ch[0], r= b.ch[1], cl= sz(l), cr= sz(r), hl= ht(l), hr= ht(r);
  b.lcnt= cl, b.cnt= cl + cr;
  b.h= (unsigned char)((hl > hr ? hl : hr) + 1);
  b.sum= sum_of(l) + sum_of(r);
 }
 [[gnu::always_inline]] static void pull_sum(int x) {
  Branch& b= br[x];
  b.sum= sum_of(b.ch[0]) + sum_of(b.ch[1]);
 }
 static int pivot(int root, int dir) {
  const int child= br[root].ch[dir];
  push(child);
  br[root].ch[dir]= br[child].ch[dir ^ 1];
  br[child].ch[dir ^ 1]= root;
  pull(root), pull(child);
  return child;
 }
 static int balance(int root) {
  const int l= br[root].ch[0], r= br[root].ch[1];
  const int d= ht(l) - ht(r);
  if(d > imb || d < -imb) {
   const int dir= d < 0;
   const int child= br[root].ch[dir];
   push(child);
   if(ht(br[child].ch[dir ^ 1]) > ht(br[child].ch[dir])) br[root].ch[dir]= pivot(child, dir ^ 1);
   return pivot(root, dir);
  }
  pull(root);
  return root;
 }
 static int join_rec(int l, int r, int mid) {
  const int d= ht(l) - ht(r);
  if(d > imb) {
   push(l);
   br[l].ch[1]= join_at(br[l].ch[1], r, mid);
   return balance(l);
  }
  if(d < -imb) {
   push(r);
   br[r].ch[0]= join_at(l, br[r].ch[0], mid);
   return balance(r);
  }
  br[mid].ch[0]= l, br[mid].ch[1]= r;
  pull(mid);
  return mid;
 }
 [[gnu::always_inline]] static int join_at(int l, int r, int mid) {
  const int d= ht(l) - ht(r);
  if(d > imb || d < -imb) return join_rec(l, r, mid);
  br[mid].ch[0]= l, br[mid].ch[1]= r;
  pull(mid);
  return mid;
 }
 static int new_branch() {
  int x;
  if(!fbr.empty()) x= fbr.back(), fbr.pop_back();
  else x= (int)br.size(), br.emplace_back();
  br[x].fl= 0;
  return x;
 }
 static int raw_join(int l, int r) {
  if(!l || !r) return l ? l : r;
  const int top= new_branch();
  return join_at(l, r, top);
 }
 static int new_storage() {
  int slot;
  if(fst < 0) slot= (int)st.size(), st.emplace_back();
  else slot= fst, fst= st[slot].owners;
  st[slot].owners= 1;
  return slot;
 }
 static void release_storage(int slot) {
  if(--st[slot].owners == 0) st[slot].owners= fst, fst= slot;
 }
 static int leaf_handle(const Leaf& x) {
  int slot;
  if(!flf.empty()) slot= flf.back(), flf.pop_back(), lf[slot]= x;
  else slot= (int)lf.size(), lf.push_back(x);
  return -slot;
 }
 static void release_leaf(int ref) {
  const int slot= -ref;
  release_storage(lf[slot].storage);
  flf.push_back(slot);
 }
 // dst[0, n) に src[0, n) を逆順に写す (dst と src は重ならない)。
 static void rev_copy(u32* dst, const u32* src, int n) {
#if defined(__x86_64__)
  const __m256i idx= _mm256_setr_epi32(7, 6, 5, 4, 3, 2, 1, 0);
  int i= 0;
  for(; i + 8 <= n; i+= 8) {
   const __m256i v= _mm256_loadu_si256((const __m256i*)(src + (n - i - 8)));
   _mm256_storeu_si256((__m256i*)(dst + i), _mm256_permutevar8x32_epi32(v, idx));
  }
  for(; i < n; ++i) dst[i]= src[n - 1 - i];
#else
  std::reverse_copy(src, src + n, dst);
#endif
 }
 // 葉の遅延 (作用と反転) を配列に当てて、配列を列の順に並べる。
 static void materialize(int slot) {
  Leaf& l= lf[slot];
  const unsigned f= l.fl;
  if(!(f & (FM | (REV ? FR : 0)))) return;
  u32* p= data_of(l);
  if(f & FM) K::transform_all(p, l.cnt, K::act(l.pend));
  unsigned nf= f & ~unsigned(FM);
  if constexpr(REV) if(f & FR) {
   std::reverse(p, p + l.cnt);
   nf&= ~unsigned(FR);
  }
  l.fl= (unsigned char)nf;
 }
 // 葉を割る: pos を境に 2 つの葉が同じ貯蔵の範囲を分ける。値を写さない。
 // 葉を pos を境に 2 つの葉に割る (0 < pos < cnt)。2 つの葉は同じ貯蔵の範囲を分け、値を写さない。
 static std::pair<int, int> split_leaf(int ref, int pos) {
  const int slot= -ref;
  Leaf& large= lf[slot];
  Leaf small= large;
  const int old= large.cnt;
  const bool rv= REV && (large.fl & FR);
  const bool first_is_small= pos <= old - pos;
  const bool small_at_start= first_is_small != rv;
  small.cnt= std::min(pos, old - pos);
  if(!small_at_start) small.off= (unsigned short)(small.off + old - small.cnt);
  T ss= T::raw(scalar_sum(data_of(small), 0, small.cnt));
  if(small.fl & FM) ss= affine_sum(ss, small.pend, small.cnt);
  small.sum= ss;
  if(small_at_start) large.off= (unsigned short)(large.off + small.cnt);
  large.cnt= old - small.cnt;
  large.sum= large.sum - ss;
  ++st[small.storage].owners;
  const int smaller= leaf_handle(small);
  return first_is_small ? std::pair{smaller, ref} : std::pair{ref, smaller};
 }
 static std::pair<int, int> raw_split(int ref, int pos) {
  if(pos == 0) return {0, ref};
  if(pos == sz(ref)) return {ref, 0};
  if(ref < 0) return split_leaf(ref, pos);
  push(ref);
  const int l= br[ref].ch[0], r= br[ref].ch[1], mid= br[ref].lcnt;
  if(pos < mid) {
   const auto [first, after]= raw_split(l, pos);
   return {first, join_at(after, r, ref)};
  }
  if(pos > mid) {
   const auto [before, last]= raw_split(r, pos - mid);
   return {join_at(l, before, ref), last};
  }
  fbr.push_back(ref);
  return {l, r};
 }
 struct Cut {
  int L, mid, R;
 };
 // 木を [0, from)、[from, to)、[to, n) に割る。境界が同じ子に入る間は 1 回の下りで済ませる。
 static Cut split_range(int ref, int from, int to) {
  if(from == 0) {
   const auto [inside, right]= raw_split(ref, to);
   return {0, inside, right};
  }
  if(to == sz(ref)) {
   const auto [left, inside]= raw_split(ref, from);
   return {left, inside, 0};
  }
  if(ref < 0) {
   const auto [left, rest]= raw_split(ref, from);
   const auto [inside, right]= raw_split(rest, to - from);
   return {left, inside, right};
  }
  push(ref);
  const int l= br[ref].ch[0], r= br[ref].ch[1], boundary= br[ref].lcnt;
  if(to <= boundary) {
   const Cut c= split_range(l, from, to);
   if(c.R == 0) {
    fbr.push_back(ref);
    return {c.L, c.mid, r};
   }
   return {c.L, c.mid, join_at(c.R, r, ref)};
  }
  if(from >= boundary) {
   const Cut c= split_range(r, from - boundary, to - boundary);
   if(c.L == 0) {
    fbr.push_back(ref);
    return {l, c.mid, c.R};
   }
   return {join_at(l, c.L, ref), c.mid, c.R};
  }
  const auto [before, li]= raw_split(l, from);
  const auto [ri, after]= raw_split(r, to - boundary);
  return {before, join_at(li, ri, ref), after};
 }
 // 葉の partial な作用: 遅延を配ってから配列の [lo, hi) に当てる。
 static void update(int ref, int ql, int qr, const E& e) {
  if(ref > 0) {
   if(ql == 0 && qr == br[ref].cnt) {
    apply_node(ref, e);
    return;
   }
   push(ref);
   const int split= br[ref].lcnt, c0= br[ref].ch[0], c1= br[ref].ch[1];
   if(ql < split) update(c0, ql, qr < split ? qr : split, e);
   if(qr > split) update(c1, ql > split ? ql - split : 0, qr - split, e);
   pull_sum(ref);
   return;
  }
  const int slot= -ref;
  Leaf& l= lf[slot];
  if(ql == 0 && qr == l.cnt) {
   apply_node(ref, e);
   return;
  }
  // 葉の遅延は配列の物理の順に当て、反転の印は残したまま添字を読み替える (配列を並べ替えない)。
  if(l.fl & FM) {
   K::transform_all(data_of(l), l.cnt, K::act(l.pend));
   l.fl&= ~unsigned(FM);
  }
  int pl= ql, pr= qr;
  if constexpr(REV) if(l.fl & FR) pl= l.cnt - qr, pr= l.cnt - ql;
  const u32 old= K::transform_range(data_of(l), pl, pr, K::act(e));
  l.sum= l.sum + (e[0] - T(1)) * T::raw(old) + e[1] * T(qr - ql);
 }
 // 葉の partial な和。印は配らない。
 static T leaf_sum(const Leaf& l, int ql, int qr) {
  int pl= ql, pr= qr;
  if constexpr(REV) if(l.fl & FR) pl= l.cnt - qr, pr= l.cnt - ql;
  T s= T::raw(scalar_sum(data_of(l), pl, pr));
  if(l.fl & FM) s= affine_sum(s, l.pend, qr - ql);
  return s;
 }
 [[gnu::always_inline]] static T query_side(int c, int l, int r, bool rv) {
  if constexpr(!REV) return query(c, l, r);
  else if(!rv) return query(c, l, r);
  else {
   const int n= sz(c);
   return query(c, n - r, n - l);
  }
 }
 static T query(int ref, int ql, int qr) {
  if(ref > 0) {
   const Branch& b= br[ref];
   if(ql == 0 && qr == b.cnt) return b.sum;
   const int split= b.lcnt, c0= b.ch[0], c1= b.ch[1];
   const bool rv= REV && (b.fl & FR);
   T res;
   if(qr <= split) res= query_side(c0, ql, qr, rv);
   else if(ql >= split) res= query_side(c1, ql - split, qr - split, rv);
   else res= query_side(c0, ql, split, rv) + query_side(c1, 0, qr - split, rv);
   if(b.fl & FM) res= affine_sum(res, b.pend, qr - ql);
   return res;
  }
  const Leaf& l= lf[-ref];
  if(ql == 0 && qr == l.cnt) return l.sum;
  return leaf_sum(l, ql, qr);
 }
 // 木を列の順の値の列 (u32 の生の値) に平らにする。枝の印は子へ配るが、葉の配列と印は変えない。
 static void flatten(int ref, u32* out) {
  if(ref < 0) {
   const Leaf& l= lf[-ref];
   const int c= l.cnt;
   const u32* src= data_of(l);
   if constexpr(REV) {
    if(l.fl & FR) rev_copy(out, src, c);
    else std::copy(src, src + c, out);
   } else std::copy(src, src + c, out);
   if(l.fl & FM) K::transform_all(out, c, K::act(l.pend));
   return;
  }
  push(ref);
  const int c0= br[ref].ch[0], c1= br[ref].ch[1];
  flatten(c0, out);
  flatten(c1, out + br[ref].lcnt);
 }
 // 新しい葉を作る。src は生の値の列。
 static int make_leaf(const u32* src, int c, bool align_right) {
  Leaf l{};
  l.storage= new_storage();
  l.cnt= c;
  l.off= align_right ? (unsigned short)(CAP - c) : 0;
  u32* p= st[l.storage].v + l.off;
  std::copy(src, src + c, p);
  l.sum= T::raw(scalar_sum(p, 0, c));
  return leaf_handle(l);
 }
 static int build_rec(const u32* a, int n, int lo, int hi) {
  if(hi - lo == 1) {
   const int s= lo * CAP;
   return make_leaf(a + s, std::min(CAP, n - s), false);
  }
  const int m= (lo + hi) / 2;
  const int l= build_rec(a, n, lo, m), r= build_rec(a, n, m, hi);
  const int x= new_branch();
  br[x].ch[0]= l, br[x].ch[1]= r;
  pull(x);
  return x;
 }
 static int build(const u32* a, int n) {
  if(!n) return 0;
  return build_rec(a, n, 0, n / CAP + (n % CAP != 0));
 }
 static void drop(int ref) {
  if(!ref) return;
  if(ref < 0) {
   release_leaf(ref);
   return;
  }
  const int c0= br[ref].ch[0], c1= br[ref].ch[1];
  drop(c0), drop(c1);
  fbr.push_back(ref);
 }
 static int clone(int ref) {
  if(!ref) return 0;
  const int n= sz(ref);
  buf.resize(n);
  flatten(ref, raw(buf.data()));
  return build(raw(buf.data()), n);
 }
 static void reserve_pools(std::size_t n) {
  br.reserve(n), lf.reserve(n), st.reserve(n), fbr.reserve(n), flf.reserve(n);
 }
 // 置き場に余裕を足し、葉が増えて木が粗くなっていたら全体を平らにして作り直す。
 static bool prepare_structure(int& root) {
  const std::size_t slots= std::max({br.size(), lf.size(), st.size()}) + 16;
  const std::size_t cap= std::min({br.capacity(), lf.capacity(), st.capacity(), fbr.capacity(), flf.capacity()});
  if(slots > cap) reserve_pools(slots + slots / 2);
  const int n= sz(root);
  const std::size_t live= lf.size() - 1 - flf.size();
  if(live <= std::size_t(imb == 1 ? 3 : 4) * std::size_t(n / CAP) + 16) return false;
  buf.resize(n);
  if(n) flatten(root, raw(buf.data()));
  drop(root), root= 0;
  if(n) root= build(raw(buf.data()), n);
  return true;
 }
 // 木の遅延を配ってから [l, r) の値を dst に写す (kShortReverse 以下の反転で使う)。
 static void copy_out(int ref, int ql, int qr, T* dst) {
  if(ref < 0) {
   const int slot= -ref;
   materialize(slot);
   const u32* p= data_of_slot(slot);
   for(int i= ql; i < qr; ++i) dst[i - ql]= T::raw(p[i]);
   return;
  }
  push(ref);
  const int split= br[ref].lcnt, c0= br[ref].ch[0], c1= br[ref].ch[1];
  if(ql < split) copy_out(c0, ql, qr < split ? qr : split, dst);
  if(qr > split) copy_out(c1, ql > split ? ql - split : 0, qr - split, dst + (ql < split ? split - ql : 0));
 }
 static void assign_range(int ref, int ql, int qr, const T* src) {
  if(ref < 0) {
   const int slot= -ref;
   materialize(slot);
   Leaf& l= lf[slot];
   u32* p= data_of(l);
   for(int i= ql; i < qr; ++i) p[i]= *raw(&src[i - ql]);
   l.sum= T::raw(scalar_sum(p, 0, l.cnt));
   return;
  }
  push(ref);
  const int split= br[ref].lcnt, c0= br[ref].ch[0], c1= br[ref].ch[1];
  if(ql < split) assign_range(c0, ql, qr < split ? qr : split, src);
  if(qr > split) assign_range(c1, ql > split ? ql - split : 0, qr - split, src + (ql < split ? split - ql : 0));
  pull_sum(ref);
 }
 template <class X> static int take(X&& s) {
  if constexpr(!std::is_same_v<std::remove_cvref_t<X>, SequenceAvl>) {
   SequenceAvl t(std::forward<X>(s));
   return std::exchange(t.root, 0);
  } else if constexpr(std::is_const_v<std::remove_reference_t<X>>) return clone(s.root);
  else return std::exchange(s.root, 0);
 }
 template <class X, class Y> static int joined(X&& a, Y&& b) {
  bool same= false;
  if constexpr(std::is_same_v<std::remove_cvref_t<Y>, SequenceAvl>) same= std::addressof(a) == std::addressof(b);
  const int x= take(std::forward<X>(a));
  const int y= same ? clone(x) : take(std::forward<Y>(b));
  return raw_join(x, y);
 }
 static SequenceAvl of(int rt) {
  SequenceAvl s;
  s.root= rt;
  return s;
 }
 int root= 0;
public:
 SequenceAvl()= default;
 SequenceAvl(const SequenceAvl& o): root(clone(o.root)) {}
 SequenceAvl(SequenceAvl&& o) noexcept: root(std::exchange(o.root, 0)) {}
 SequenceAvl& operator=(const SequenceAvl& o) {
  if(this != &o) drop(root), root= clone(o.root);
  return *this;
 }
 SequenceAvl& operator=(SequenceAvl&& o) noexcept {
  if(this != &o) drop(root), root= std::exchange(o.root, 0);
  return *this;
 }
 explicit SequenceAvl(int n, const T& v= T()) {
  if(n <= 0) return;
  buf.resize(n);
  u32* p= raw(buf.data());
  const u32 vv= *raw(&v);
  for(int i= 0; i < n; ++i) p[i]= vv;
  root= build(p, n);
 }
 SequenceAvl(const std::vector<T>& v) {
  if(!v.empty()) root= build(raw(v.data()), (int)v.size());
 }
 template <class It, std::enable_if_t<!std::is_integral_v<It>, int> = 0> SequenceAvl(It bg, It ed) {
  const std::vector<T> v(bg, ed);
  if(!v.empty()) root= build(raw(v.data()), (int)v.size());
 }
 int size() const { return sz(root); }
 bool empty() const { return !root; }
 void clear() { drop(root), root= 0; }
 static void reset() {
  br.resize(1), lf.resize(1), st.clear(), fbr.clear(), flf.clear(), fst= -1;
  imb= 1, revs= 0, pts= 0;
 }
 std::pair<SequenceAvl, SequenceAvl> split(int k) {
  const int rest= take(*this);
  const auto [a, b]= raw_split(rest, k);
  return {of(a), of(b)};
 }
 std::tuple<SequenceAvl, SequenceAvl, SequenceAvl> split3(int l, int r) {
  const int rest= take(*this);
  const auto [b0, c]= raw_split(rest, r);
  const auto [a, b]= raw_split(b0, l);
  return {of(a), of(b), of(c)};
 }
 template <class Y> requires std::is_convertible_v<Y&&, SequenceAvl>
 SequenceAvl& operator+=(Y&& rhs) {
  root= joined(*this, std::forward<Y>(rhs));
  return *this;
 }
 template <class Y> requires std::is_convertible_v<Y&&, SequenceAvl>
 SequenceAvl operator+(Y&& rhs) & {
  return of(joined(*this, std::forward<Y>(rhs)));
 }
 template <class Y> requires std::is_convertible_v<Y&&, SequenceAvl>
 SequenceAvl operator+(Y&& rhs) && {
  return of(joined(*this, std::forward<Y>(rhs)));
 }
 template <class Y> requires std::is_convertible_v<Y&&, SequenceAvl>
 SequenceAvl operator+(Y&& rhs) const& {
  return of(joined(std::as_const(*this), std::forward<Y>(rhs)));
 }
 static void leaf_insert(int x, int pos, const T& v) {
  const int slot= -x;
  materialize(slot);
  Leaf& l= lf[slot];
  const int c= l.cnt;
  const bool front= pos <= c - pos;  // 前寄りは左に、後ろ寄りは右に寄せて写す
  if(st[l.storage].owners != 1) {
   const int prev= l.storage, ns= new_storage();
   const int noff= front ? CAP - c : 0;
   const u32* src= st[prev].v + l.off;
   std::copy(src, src + c, st[ns].v + noff);
   --st[prev].owners;
   l.storage= ns, l.off= (unsigned short)noff;
  }
  if(l.off && (front || l.off + c >= CAP)) {
   if(l.off + c >= CAP && !front) {
    // 後ろ寄りで右に空きが無い: 前に寄せて右の空きを作る。
    u32* base= st[l.storage].v;
    std::memmove(base, base + l.off, std::size_t(c) * 4);
    l.off= 0;
   } else {
    // 左の空きを使い、挿す位置より前の要素だけを 1 つ左へ移す。
    u32* p= data_of_slot(slot);
    if(pos) std::memmove(p - 1, p, std::size_t(pos) * 4);
    --l.off;
    (p - 1)[pos]= *raw(&v);
    ++l.cnt, l.sum+= v;
    return;
   }
  }
  u32* p= data_of_slot(slot);
  std::copy_backward(p + pos, p + c, p + c + 1);
  p[pos]= *raw(&v);
  ++l.cnt, l.sum+= v;
 }
 // 満杯の葉を真ん中で 2 つに割り、値は増えた空間のある側の葉へ入れて、道を下からたどって釣り合いを直す。
 static void insert_full_leaf(int& root, int x, int pos, const T& v, const int* path, const unsigned char* dl, int d) {
  const auto [left, right]= split_leaf(x, CAP / 2);
  if(pos <= CAP / 2) leaf_insert(left, pos, v);
  else leaf_insert(right, pos - CAP / 2, v);
  const int m= new_branch();
  br[m].ch[0]= left, br[m].ch[1]= right;
  pull(m);
  int cur= m;
  for(int i= d; i--;) {
   const int p= path[i];
   br[p].ch[dl[i]]= cur;
   cur= balance(p);
  }
  root= cur;
 }
 void insert(int k, const T& v) {
  if(pts != ~0u) ++pts;
  if(!root) {
   root= make_leaf(raw(&v), 1, true);
   return;
  }
  int path[512];
  unsigned char dl[512];
  int x= root, pos= k, d= 0;
  while(x > 0) {
   push(x);
   const int lcnt= br[x].lcnt;
   path[d]= x;
   if(pos < lcnt) dl[d]= 0, x= br[x].ch[0];
   else dl[d]= 1, pos-= lcnt, x= br[x].ch[1];
   ++d;
  }
  if(lf[-x].cnt < CAP) {
   leaf_insert(x, pos, v);
   for(int i= d; i--;) {
    Branch& b= br[path[i]];
    if(!dl[i]) ++b.lcnt;
    ++b.cnt;
    b.sum+= v;
   }
   return;
  }
  if(prepare_structure(root)) {
   x= root, pos= k, d= 0;
   while(x > 0) {
    push(x);
    const int lcnt= br[x].lcnt;
    path[d]= x;
    if(pos < lcnt) dl[d]= 0, x= br[x].ch[0];
    else dl[d]= 1, pos-= lcnt, x= br[x].ch[1];
    ++d;
   }
   if(lf[-x].cnt < CAP) {
    leaf_insert(x, pos, v);
    for(int i= d; i--;) {
     Branch& b= br[path[i]];
     if(!dl[i]) ++b.lcnt;
     ++b.cnt;
     b.sum+= v;
    }
    return;
   }
  }
  insert_full_leaf(root, x, pos, v, path, dl, d);
 }
 static void make_room(int slot) {
  Leaf& l= lf[slot];
  if(st[l.storage].owners != 1) {
   const int prev= l.storage, ns= new_storage();
   u32* p= data_of_slot(slot);
   std::copy(p, p + l.cnt, st[ns].v);
   --st[prev].owners;
   l.storage= ns, l.off= 0;
  } else if(l.off + l.cnt == CAP) {
   u32* p= st[l.storage].v;
   std::memmove(p, p + l.off, std::size_t(l.cnt) * 4);
   l.off= 0;
  }
 }
 void push_back(const T& v) { insert(size(), v); }
 void push_front(const T& v) { insert(0, v); }
 T erase(int k) {
  if(pts != ~0u) ++pts;
  prepare_structure(root);
  int path[512];
  unsigned char dl[512];
  int x= root, pos= k, d= 0;
  while(x > 0) {
   push(x);
   const int lcnt= br[x].lcnt;
   path[d]= x;
   if(pos < lcnt) dl[d]= 0, x= br[x].ch[0];
   else dl[d]= 1, pos-= lcnt, x= br[x].ch[1];
   ++d;
  }
  const int slot= -x;
  if(lf[slot].cnt > 1) {
   materialize(slot);
   Leaf& l= lf[slot];
   u32* p= data_of_slot(slot);
   const T removed= T::raw(p[pos]);
   std::memmove(p + pos, p + pos + 1, std::size_t(l.cnt - pos - 1) * 4);
   --l.cnt, l.sum-= removed;
   for(int i= d; i--;) {
    Branch& b= br[path[i]];
    if(!dl[i]) --b.lcnt;
    --b.cnt;
    b.sum-= removed;
   }
   return removed;
  }
  const auto [left, tail]= raw_split(root, k);
  const auto [one, right]= raw_split(tail, 1);
  const T removed= lf[-one].sum;
  release_leaf(one);
  root= raw_join(left, right);
  return removed;
 }
 T pop_back() { return erase(size() - 1); }
 T pop_front() { return erase(0); }
 T get(int k) { return query(root, k, k + 1); }
 T operator[](int k) { return get(k); }
 void set(int k, const T& v) {
  int path[512];
  int x= root, pos= k, d= 0;
  while(x > 0) {
   push(x);
   const int lcnt= br[x].lcnt;
   path[d++]= x;
   if(pos < lcnt) x= br[x].ch[0];
   else pos-= lcnt, x= br[x].ch[1];
  }
  const int slot= -x;
  materialize(slot);
  Leaf& l= lf[slot];
  u32* p= data_of_slot(slot);
  const T delta= v - T::raw(p[pos]);
  p[pos]= *raw(&v);
  l.sum+= delta;
  for(int i= d; i--;) br[path[i]].sum+= delta;
 }
 void mul(int k, const T& v) {
  int path[512];
  int x= root, pos= k, d= 0;
  while(x > 0) {
   push(x);
   const int lcnt= br[x].lcnt;
   path[d++]= x;
   if(pos < lcnt) x= br[x].ch[0];
   else pos-= lcnt, x= br[x].ch[1];
  }
  const int slot= -x;
  materialize(slot);
  Leaf& l= lf[slot];
  u32* p= data_of_slot(slot);
  const T nv= T::raw(p[pos]) + v;
  p[pos]= *raw(&nv);
  l.sum+= v;
  for(int i= d; i--;) br[path[i]].sum+= v;
 }
 T prod(int l, int r) {
  static_assert(MO, "prod はモノイドがあるときだけ");
  if(l >= r) return M::ti();
  return query(root, l, r);
 }
 T all_prod() const { return sum_of(root); }
 void apply(int l, int r, const E& e) {
  static_assert(AC, "apply は作用があるときだけ");
  if(l < r) update(root, l, r, e);
 }
 void reverse() {
  static_assert(REV, "reverse は REV のときだけ");
  if constexpr(REV) if(root) flip(root);
 }
 void reverse(int l, int r) {
  static_assert(REV, "reverse は REV のときだけ");
  if constexpr(REV) {
   if(r - l < 2) return;
   if(r - l <= kShortReverse) {
    T tmpb[kShortReverse];
    copy_out(root, l, r, tmpb);
    std::reverse(tmpb, tmpb + (r - l));
    assign_range(root, l, r, tmpb);
    return;
   }
   if(imb == 1) {
    if(revs != ~0u) ++revs;
    if(revs >= 256 && revs >= pts / 2) imb= 8;
   }
   prepare_structure(root);
   const Cut c= split_range(root, l, r);
   flip(c.mid);
   root= raw_join(raw_join(c.L, c.mid), c.R);
  }
 }
 std::vector<T> dump() {
  const int n= sz(root);
  std::vector<T> out;
  out.reserve(n);
  if(!n) return out;
  buf.resize(n);
  flatten(root, raw(buf.data()));
  const u32* p= raw(buf.data());
  for(int i= 0; i < n; ++i) out.push_back(T::raw(p[i]));
  return out;
 }
};
}  // namespace sequence_internal
// 高速な道 (monoid::AffineSum<ZMod<P>>) は範囲を共有する AVL 木、ほかの型は treap を使う。
template <class M, bool REV= false, int B= 0> using Sequence= std::conditional_t<sequence_internal::fast_affine<M>::value, sequence_internal::SequenceAvl<M, REV, B>, sequence_internal::SequenceTreap<M, REV, B>>;
