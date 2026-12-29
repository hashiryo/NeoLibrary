#pragma once
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iterator>
#include <utility>
#include <vector>
#include "neo/base/core/util/simd.hpp"
// GF(2) 上の線形空間の基底 (xor 基底)。U は 128 bit までの符号なし整数で、U の値を W bit (W は U の bit 数) のベクトルとみる。
// 基底の元は入れた順に持ち、あとから入った元は前の元の最上位の bit (要) をどれも持たない (入れるときに消してある)。z を基底で
// 消すときは、入れた順に z = min(z, z ^ b) を当てる。b の要が z に立っているときだけ z ^ b < z なのでその bit が消え、あとの元は
// その bit を持たないので、消した bit がまた立つことはない。残るのは z + (張る空間) のうち要がどれも 0 の唯一の元で、それが
// z + (張る空間) の最小になる。z = max(z, z ^ b) なら要がどれも 1 の元、つまり最大が残る。どちらも分岐がなく、要の位置を clz で
// 探す形より速い。procon-judge の yosupo-intersection-of-f2-vector-spaces で書き比べた zassenhaus_min と同じ形。
namespace xor_basis_internal {
using u64= std::uint64_t;
// x の最上位の bit の位置。x > 0。
template <class U> constexpr int top(U x) {
 if constexpr(sizeof(U) > 8) {
  const u64 h= u64(x >> 64);
  return h ? 127 - std::countl_zero(h) : 63 - std::countl_zero(u64(x));
 } else return 63 - std::countl_zero(u64(x));
}
// x の最下位の bit の位置。x > 0。
template <class U> constexpr int low(U x) {
 if constexpr(sizeof(U) > 8) {
  const u64 l= u64(x);
  return l ? std::countr_zero(l) : 64 + std::countr_zero(u64(x >> 64));
 } else return std::countr_zero(u64(x));
}
// k の下から i 番目の bit を、m の下から i 番目に立っている bit の位置に置く (x86 は pdep、ほかはループ)。
inline u64 deposit64(u64 k, u64 m) {
#if defined(__x86_64__)
 return _pdep_u64(k, m);
#else
 u64 r= 0;
 for(; m; m&= m - 1, k>>= 1) r|= m & -m & -(k & 1);
 return r;
#endif
}
template <class U> U deposit(U k, U m) {
 if constexpr(sizeof(U) > 8) {
  const u64 lo= u64(m);
  return U(deposit64(u64(k), lo)) | U(deposit64(u64(k >> std::popcount(lo)), u64(m >> 64))) << 64;
 } else return U(deposit64(k, m));
}
}
template <class U= std::uint64_t> class XorBasis {
 static_assert(U(-1) > U(0), "U は符号なし整数");
public:
 static constexpr int W= int(sizeof(U)) * 8;
private:
 U v[W]{}, piv= 0;  // v[0..r) が基底の元 (入れた順)、piv は要の集合
 int r= 0;
 template <class V> friend XorBasis<V> intersection(const XorBasis<V>&, const XorBasis<V>&);
 template <class V, class Range> friend XorBasis<V> intersection(const XorBasis<V>&, const Range&);
 template <class V> friend class RangeXorBasis;
public:
 // 基底の元の数 (張る空間の次元)。
 int size() const { return r; }
 // i 番目に入った基底の元 (入れたときに前の元で消したもの)。
 U operator[](int i) const { return v[i]; }
 const U* begin() const { return v; }
 const U* end() const { return v + r; }
 // 張る空間の元の数 2^size()。W < 64 なら u64、W ≥ 64 なら unsigned __int128 で返す (W = 128 で size() = 128 なら 0)。
 auto count() const {
  if constexpr(W < 64) return std::uint64_t(1) << r;
  else {
   using u128= unsigned __int128;
   return r < 128 ? u128(1) << r : u128(0);
  }
 }
 // x を入れる。張る空間が大きくなったら true。
 bool insert(U x) {
  for(int i= 0; i < r; ++i) x= std::min<U>(x, x ^ v[i]);
  if(!x) return false;
  v[r++]= x, piv|= U(1) << xor_basis_internal::top(x);
  return true;
 }
 // o の張る空間を足す。
 void merge(const XorBasis& o) {
  for(int i= 0; i < o.r; ++i) insert(o.v[i]);
 }
 // x を基底で消した余り。x + (張る空間) の最小で、要の bit はどれも 0。
 U reduce(U x) const {
  for(int i= 0; i < r; ++i) x= std::min<U>(x, x ^ v[i]);
  return x;
 }
 // x が張る空間に入るか。
 bool contains(U x) const { return !reduce(x); }
 // x + (張る空間) の最大。
 U max_xor(U x= 0) const {
  for(int i= 0; i < r; ++i) x= std::max<U>(x, x ^ v[i]);
  return x;
 }
 // x + (張る空間) の元のうち、小さいほうから k 番目 (0 始まり)。0 <= k < 2^size()。
 // 2 つの元の大小は要の bit の並びの大小で決まるので、k の bit を要の位置に配った K について、要の bit が K になる元を返す。
 // K ^ reduce(K) は張る空間の元で要の bit が K のもの、reduce(x) は x + (張る空間) の元で要の bit が 0 のもの。
 U kth(U k, U x= 0) const {
  const U K= xor_basis_internal::deposit(k, piv);
  return reduce(x) ^ K ^ reduce(K);
 }
};
// 2 つの基底の張る空間の共通部分の基底。Zassenhaus の方法で、元の多いほうを A、少ないほうを B とし、2W bit の行 (x, t) を、
// A の元 a から (a, 0)、B の元 b から (b, b) として並べて x の側で消していく。x が 0 まで消えた B の行の t は共通部分に入る
// (t は B の元の和で、x - t はいつも A の元の和なので)。B の元は要の小さい順に流す。行の t は先に流した B の元の和なので、
// x が 0 まで消えた行の t の要は流した元の要と同じになり、得られる t は要の異なる階段の形になる (要の大きい順に並べれば
// そのまま基底の形)。A が [0, 2^ra) をすべて張り、B の元がどれも 2^ra 未満なら、B をそのまま返す (B の元は B に入れた順)。
// 消すのは 2 段に分ける。先に B の元をすべて A の元で消し (A の元の t は 0 なので x だけが変わる。1 行ずつの消去は xor と
// min の待ちが続くので、4 行ずつ独立に回す)、あとで先に足した行で残りを消す。2W ≤ 64 なら後の段の行を 1 語 (x << W) | t に
// 詰めて min の形で消す。
template <class U> XorBasis<U> intersection(const XorBasis<U>& a, const XorBasis<U>& b) {
 using namespace xor_basis_internal;
 constexpr int W= XorBasis<U>::W;
 const bool sw= a.r < b.r;
 const XorBasis<U>&A= sw ? b : a, &B= sw ? a : b;
 const int ra= A.r, rb= B.r;
 if(!rb) return XorBasis<U>();
 // A が [0, 2^ra) をすべて張り、B の元がどれも 2^ra 未満なら、B は A に含まれる。
 if(ra == W || (A.piv == U((U(1) << ra) - 1) && !(B.piv >> ra))) return B;
 U ys[W], out[W];
 {
  std::uint8_t at[W];
  for(int i= 0; i < rb; ++i) at[top(B.v[i])]= std::uint8_t(i);
  int k= 0;
  for(U m= B.piv; m; m&= m - 1) ys[k++]= B.v[at[low(m)]];
 }
 U xs[W];
 {
  int i= 0;
  for(; i + 4 <= rb; i+= 4) {
   U x0= ys[i], x1= ys[i + 1], x2= ys[i + 2], x3= ys[i + 3];
   for(int j= 0; j < ra; ++j) {
    const U v= A.v[j];
    x0= std::min<U>(x0, x0 ^ v), x1= std::min<U>(x1, x1 ^ v), x2= std::min<U>(x2, x2 ^ v), x3= std::min<U>(x3, x3 ^ v);
   }
   xs[i]= x0, xs[i + 1]= x1, xs[i + 2]= x2, xs[i + 3]= x3;
  }
  for(; i < rb; ++i) {
   U x= ys[i];
   for(int j= 0; j < ra; ++j) x= std::min<U>(x, x ^ A.v[j]);
   xs[i]= x;
  }
 }
 int k= 0;
 if constexpr(2 * W <= 64) {
  using P= std::uint64_t;
  P h[W];
  int nh= 0;
  for(int i= 0; i < rb; ++i) {
   P z= P(xs[i]) << W | ys[i];
   for(int j= 0; j < nh; ++j) z= std::min(z, z ^ h[j]);
   if(z >> W) h[nh++]= z;
   else out[k++]= U(z);
  }
 } else {
  U hx[W], ht[W];
  int nh= 0;
  for(int i= 0; i < rb; ++i) {
   U x= xs[i], t= ys[i];
   for(int j= 0; j < nh; ++j) {
    const U y= x ^ hx[j], m= U(0) - U(y < x);
    x= std::min(x, y), t^= ht[j] & m;
   }
   if(x) hx[nh]= x, ht[nh++]= t;
   else out[k++]= t;
  }
 }
 XorBasis<U> res;
 for(int i= 0; i < k; ++i) res.v[i]= out[k - 1 - i], res.piv|= U(1) << top(out[i]);
 res.r= k;
 return res;
}
// 1 つの基底 a と、U の値の並び vs (range-for で回せるもの) が張る空間の共通部分の基底。
// vs は線形独立とは限らない (0、重複、a の元、互いに従属する元が混ざってよい)。返す基底は XorBasis の不変条件 (あとの元は
// 前の元の要を持たず、要は異なる) を満たすが、intersection(a, b) と違って要の並びは保証しない。
// a の元で vs の元を消す段 (x だけを消す) は、チャンクの本数 q が 4 本以下なら 4 本、8 本以下なら 8 本、16 本以下なら 16 本、
// それより多ければ 32 本ずつまとめて独立に回す。先に足した行で残りを消す段は 2 本ずつまとめて回し、x が 0 になった行の t は 4 本ためてから、
// 返す基底に順に消して入れる。2W ≤ 64 なら後の段の行を 1 語 (x << W) | t に詰める。
// U が 32 bit のとき、ためた t を返す基底で消す部分と 4 本を基底に入れる部分は 4 本を 1 本の 128 bit ベクタに載せて回す。
// a が [0, 2^ra) をすべて張り、vs の元がどれも 2^ra 未満なら、返すのは vs の張る空間の基底になる。
// vs は複数回 range-for できる範囲 (std::vector、std::array、std::span など) を渡す。
template <class U, class Range> XorBasis<U> intersection(const XorBasis<U>& a, const Range& vs) {
 using namespace xor_basis_internal;
 constexpr int W= XorBasis<U>::W, CH= 32, G= 2, BUF= 4;
 const int ra= a.r;
 if(!ra) return XorBasis<U>();
 // a が [0, 2^ra) をすべて張り、vs の元がどれも 2^ra 未満なら、vs は a に含まれる。
 if(ra == W || a.piv == U((U(1) << ra) - 1)) {
  bool in= true;
  if(ra < W)
   for(const U x: vs)
    if(x >> ra) {
     in= false;
     break;
    }
  if(in) {
   XorBasis<U> res;
   for(const U x: vs) {
    res.insert(x);
    if(res.r == W) break;
   }
   return res;
  }
 }
 XorBasis<U> res;
 U buf[BUF]{};
 int nb= 0;
 std::uint64_t h[W];
 U hx[W], ht[W];
 int nh= 0;
 auto flush= [&]() {
  if(!nb) return;
  if constexpr(sizeof(U) == 4 && BUF == 4) {
   __m128i bv= _mm_setr_epi32((int)(nb > 0 ? buf[0] : U(0)), (int)(nb > 1 ? buf[1] : U(0)), (int)(nb > 2 ? buf[2] : U(0)), (int)(nb > 3 ? buf[3] : U(0)));
   for(int j= 0; j < res.r; ++j) {
    const __m128i v= _mm_set1_epi32((int)res.v[j]);
    bv= _mm_min_epu32(bv, _mm_xor_si128(bv, v));
   }
   U b0= U(unsigned(_mm_extract_epi32(bv, 0))), b1= U(unsigned(_mm_extract_epi32(bv, 1))), b2= U(unsigned(_mm_extract_epi32(bv, 2))), b3= U(unsigned(_mm_extract_epi32(bv, 3)));
   int rr= res.r;
   U pv= res.piv;
   if(rr <= W - 4) {
    if(b0) {
     res.v[rr]= b0, pv|= U(1) << top(b0), ++rr;
     b1= std::min<U>(b1, b1 ^ b0), b2= std::min<U>(b2, b2 ^ b0), b3= std::min<U>(b3, b3 ^ b0);
    }
    if(b1) {
     res.v[rr]= b1, pv|= U(1) << top(b1), ++rr;
     b2= std::min<U>(b2, b2 ^ b1), b3= std::min<U>(b3, b3 ^ b1);
    }
    if(b2) {
     res.v[rr]= b2, pv|= U(1) << top(b2), ++rr;
     b3= std::min<U>(b3, b3 ^ b2);
    }
    if(b3) res.v[rr]= b3, pv|= U(1) << top(b3), ++rr;
   } else {
    if(b0) {
     res.v[rr]= b0, pv|= U(1) << top(b0), ++rr;
     if(rr < W) b1= std::min<U>(b1, b1 ^ b0), b2= std::min<U>(b2, b2 ^ b0), b3= std::min<U>(b3, b3 ^ b0);
    }
    if(rr < W && b1) {
     res.v[rr]= b1, pv|= U(1) << top(b1), ++rr;
     if(rr < W) b2= std::min<U>(b2, b2 ^ b1), b3= std::min<U>(b3, b3 ^ b1);
    }
    if(rr < W && b2) {
     res.v[rr]= b2, pv|= U(1) << top(b2), ++rr;
     if(rr < W) b3= std::min<U>(b3, b3 ^ b2);
    }
    if(rr < W && b3) res.v[rr]= b3, pv|= U(1) << top(b3), ++rr;
   }
   res.r= rr, res.piv= pv, nb= 0;
  } else {
   U bs[BUF];
   for(int i= 0; i < BUF; ++i) bs[i]= i < nb ? buf[i] : U(0);
   for(int j= 0; j < res.r; ++j) {
    const U v= res.v[j];
    for(int k= 0; k < BUF; ++k) bs[k]= std::min<U>(bs[k], bs[k] ^ v);
   }
   int rr= res.r;
   U pv= res.piv;
   for(int i= 0; i < BUF; ++i) {
    const U b= bs[i];
    if(!b) continue;
    res.v[rr]= b, pv|= U(1) << top(b), ++rr;
    if(rr == W) break;
    for(int k= 0; k < BUF; ++k) bs[k]= std::min<U>(bs[k], bs[k] ^ b);
   }
   res.r= rr, res.piv= pv, nb= 0;
  }
 };
 U xs[CH]{}, ts[CH]{};
 using std::begin;
 using std::end;
 auto it= begin(vs), en= end(vs);
 for(; it != en;) {
  int q= 0;
  for(; q < CH && it != en; ++q, ++it) xs[q]= ts[q]= U(*it);
  if(q <= 4) {
   for(int j= 0; j < ra; ++j) {
    const U v= a.v[j];
    for(int k= 0; k < 4; ++k) xs[k]= std::min<U>(xs[k], xs[k] ^ v);
   }
  } else if(q <= 8) {
   for(int j= 0; j < ra; ++j) {
    const U v= a.v[j];
    for(int k= 0; k < 8; ++k) xs[k]= std::min<U>(xs[k], xs[k] ^ v);
   }
  } else if(q <= 16) {
   for(int j= 0; j < ra; ++j) {
    const U v= a.v[j];
    for(int k= 0; k < 16; ++k) xs[k]= std::min<U>(xs[k], xs[k] ^ v);
   }
  } else {
   for(int j= 0; j < ra; ++j) {
    const U v= a.v[j];
    for(int k= 0; k < CH; ++k) xs[k]= std::min<U>(xs[k], xs[k] ^ v);
   }
  }
  for(int base= 0; base < q; base+= G) {
   const int cnt= std::min(G, q - base), oldnh= nh;
   if constexpr(2 * W <= 64) {
    std::uint64_t z[G];
    for(int k= 0; k < G; ++k)
     if(k < cnt) z[k]= std::uint64_t(xs[base + k]) << W | std::uint64_t(ts[base + k]);
     else z[k]= 0;
    for(int j= 0; j < oldnh; ++j) {
     const std::uint64_t v= h[j];
     for(int k= 0; k < G; ++k) z[k]= std::min(z[k], z[k] ^ v);
    }
    for(int r= 0; r < cnt; ++r) {
     const std::uint64_t zr= z[r];
     if((zr >> W) != 0) {
      h[nh++]= zr;
      for(int k= r + 1; k < cnt; ++k) z[k]= std::min(z[k], z[k] ^ zr);
     } else {
      buf[nb++]= U(zr);
      if(nb == BUF) {
       flush();
       if(res.r == W) return res;
      }
     }
    }
   } else {
    U x[G], t[G];
    for(int k= 0; k < G; ++k)
     if(k < cnt) x[k]= xs[base + k], t[k]= ts[base + k];
     else x[k]= t[k]= 0;
    for(int j= 0; j < oldnh; ++j) {
     const U hxj= hx[j], htj= ht[j];
     for(int k= 0; k < G; ++k) {
      const U y= x[k] ^ hxj, m= U(0) - U(y < x[k]);
      x[k]= std::min(x[k], y), t[k]^= htj & m;
     }
    }
    for(int r= 0; r < cnt; ++r) {
     if(x[r]) {
      const U xr= x[r], tr= t[r];
      hx[nh]= xr, ht[nh++]= tr;
      for(int k= r + 1; k < cnt; ++k) {
       const U y= x[k] ^ xr, m= U(0) - U(y < x[k]);
       x[k]= std::min(x[k], y), t[k]^= tr & m;
      }
     } else {
      buf[nb++]= t[r];
      if(nb == BUF) {
       flush();
       if(res.r == W) return res;
      }
     }
    }
   }
  }
 }
 flush();
 return res;
}
// 列 a の区間 [l, r) の元の張る空間を問う。接頭辞 a[0..r) ごとに、要 h ごとに最も右の元を残す基底 (欄 h の元 b[h] と、それを
// 作った元の位置 p[h]) を考える。新しい元を入れるときは、上の bit から見て、その欄の元より新しいほうを欄に残し、2 つの xor を
// 古いほうの位置で下へ流す。こうすると、位置が l 以上の欄の元が a[l..r) の張る空間の基底になる。
// 写しは B 個おき (U が 64 bit なら 16、ほかは 8) にだけ持つ。問い合わせでは r を B の倍数 kB に切り下げた写しの、位置が
// l 以上の欄 (a[l..kB) の基底) で、x と残りの元 a[max(kB, l)..r) (B - 1 個以下) を上の bit から min の形で消す。消したあとの
// x と残りの元は写しの要をどれも持たないので、残りの元を入れた順に互いに消してから x に当てれば、x が区間の元の和で書けるかが
// 分かる。残りの元は、64 bit なら AVX2 の 4 本、32 bit なら 1 本に持って欄ごとに消す。写しは欄が L = (a の元の最上位の bit の
// 位置の最大) + 1 個で、(N / B + 1) L 個の (U, int) と a の写しを持つ (U = u64、N = 4 × 10^5、L = 60 で 21 MB ほど)。
// procon-judge の atcoder-abc223-h (64 bit) と cf-1100-f (32 bit) の書き比べで選んだ形。
template <class U= std::uint64_t> class RangeXorBasis {
 static constexpr int W= int(sizeof(U)) * 8, B= sizeof(U) == 8 ? 16 : 8;
 int n= 0, L= 0;
 std::vector<U> a, sb;  // sb[k L + h] は a[0..kB) の基底の欄 h の元 (無ければ 0)
 std::vector<int> sp;   // sp[k L + h] はその位置 (無ければ -1)
 // 接頭辞の基底 (欄 h の元 b[h] と、それを作った元の位置 p[h]。空の欄は 0 と -1) に、位置 i の元 x を入れる。空の欄に入れると
 // 流す位置が -1 になり、以後どの欄も変えない。
 static void push(U* b, int* p, U x, int i) {
  int pos= i;
  // x の最上位の bit から下へ見て、x が 0 になるか空の欄に入ったら止める。選びはマスクの算術で書く (三項演算子だと gcc が
  // 分岐にする)。欄 h の元は最上位の bit が h なので、x の更新は min の形。
  for(int h= x ? xor_basis_internal::top(x) : 0; x && pos >= 0; --h) {
   const U bh= b[h];
   const int ph= p[h], hm= -int(x >> h & 1), sm= hm & -int(pos > ph);
   b[h]= bh ^ ((x ^ bh) & (U(0) - U(sm & 1))), p[h]= ph ^ ((pos ^ ph) & sm);
   pos= std::min(pos, ph ^ ((ph ^ 0x7fffffff) & ~hm)), x= std::min<U>(x, x ^ bh);
  }
 }
 // e[0..B) に a[max(kB, l)..r) を置き、f(m) を写し k の位置が l 以上の欄の元 m (上の bit から順、ほかの欄は 0) で呼び
 // ながら e を消し、e を入れた順に互いに消す。e の数を返す。U が 64 bit か 32 bit なら、e を AVX2 の 4 本か 1 本に持って欄ごとに
 // 消す。欄 h の元は最上位の bit が h なので、e の bit h を符号の位置へずらし、それが立っている lane だけ m との xor に取り替える。
 template <class F> int run(int l, int r, U* e, F&& f) const {
  const int k= r / B, s= std::max(k * B, l), ne= std::max(r - s, 0);
  for(int t= 0; t < ne; ++t) e[t]= a[s + t];
  if(l < k * B) {
   const U* b= sb.data() + std::size_t(k) * L;
   const int* p= sp.data() + std::size_t(k) * L;
   bool done= false;
   if constexpr(sizeof(U) == 8)
    if(ne) {
     done= true;
     for(int t= ne; t < B; ++t) e[t]= 0;
     const int nv= (ne + 3) >> 2;
     __m256i E0= _mm256_loadu_si256((const __m256i*)e), E1= _mm256_loadu_si256((const __m256i*)(e + 4)), E2= _mm256_loadu_si256((const __m256i*)(e + 8)), E3= _mm256_loadu_si256((const __m256i*)(e + 12));
     __m256i C= _mm256_set1_epi64x(63 - L);
     const __m256i one= _mm256_set1_epi64x(1);
     auto step= [&](__m256i& E, __m256i M) { E= _mm256_castpd_si256(_mm256_blendv_pd(_mm256_castsi256_pd(E), _mm256_castsi256_pd(_mm256_xor_si256(E, M)), _mm256_castsi256_pd(_mm256_sllv_epi64(E, C)))); };
     for(int h= L; h--;) {
      const U m= b[h] & (U(0) - U(p[h] >= l));
      f(m);
      const __m256i M= _mm256_set1_epi64x((long long)m);
      C= _mm256_add_epi64(C, one);
      switch(nv) {
       case 4: step(E3, M); [[fallthrough]];
       case 3: step(E2, M); [[fallthrough]];
       case 2: step(E1, M); [[fallthrough]];
       case 1: step(E0, M); [[fallthrough]];
       default: break;
      }
     }
     _mm256_storeu_si256((__m256i*)e, E0), _mm256_storeu_si256((__m256i*)(e + 4), E1), _mm256_storeu_si256((__m256i*)(e + 8), E2), _mm256_storeu_si256((__m256i*)(e + 12), E3);
    }
   if constexpr(sizeof(U) == 4)
    if(ne) {
     done= true;
     for(int t= ne; t < B; ++t) e[t]= 0;
     __m256i E= _mm256_loadu_si256((const __m256i*)e);
     __m256i C= _mm256_set1_epi32(31 - L);
     const __m256i one= _mm256_set1_epi32(1);
     for(int h= L; h--;) {
      const U m= b[h] & (U(0) - U(p[h] >= l));
      f(m);
      const __m256i M= _mm256_set1_epi32(int(m));
      C= _mm256_add_epi32(C, one);
      E= _mm256_castps_si256(_mm256_blendv_ps(_mm256_castsi256_ps(E), _mm256_castsi256_ps(_mm256_xor_si256(E, M)), _mm256_castsi256_ps(_mm256_sllv_epi32(E, C))));
     }
     _mm256_storeu_si256((__m256i*)e, E);
    }
   if(!done) {
    for(int h= L; h--;) {
     const U m= b[h] & (U(0) - U(p[h] >= l));
     f(m);
     for(int t= 0; t < ne; ++t) e[t]= std::min<U>(e[t], e[t] ^ m);
    }
   }
  }
  for(int t= 1; t < ne; ++t) {
   U y= e[t];
   for(int q= 0; q < t; ++q) y= std::min<U>(y, y ^ e[q]);
   e[t]= y;
  }
  return ne;
 }
public:
 RangeXorBasis()= default;
 explicit RangeXorBasis(const std::vector<U>& a_): n(a_.size()), a(a_) {
  U all= 0;
  for(U x: a) all|= x;
  L= all ? xor_basis_internal::top(all) + 1 : 0;
  const std::size_t ns= n / B + 1;
  sb.assign(ns * L, 0), sp.assign(ns * L, -1);
  U b[W]{};
  int p[W];
  std::fill(p, p + W, -1);
  for(int i= 0; i < n; ++i) {
   push(b, p, a[i], i);
   if((i + 1) % B == 0) {
    const std::size_t o= std::size_t(i + 1) / B * L;
    std::copy(b, b + L, sb.begin() + o), std::copy(p, p + L, sp.begin() + o);
   }
  }
 }
 // 問いを全部先に受け取れるときの版。queries[i] = (l, r) (0 <= l <= r <= a.size()) ごとに、a[l..r) の元が張る空間の基底を
 // f(i, basis) で渡す。呼ぶ順は r の小さい順 (同じ r なら i の小さい順) で、basis は呼び出しのあいだだけ使える。同じ接頭辞の
 // 基底を左から 1 本だけ育て、r を通るたびに位置が l 以上の欄を集めるので、写しを持たない。
 template <class Queries, class F> static void offline(const std::vector<U>& a, const Queries& queries, F&& f) {
  const int n= a.size(), q= std::size(queries);
  // 問いを右端の順に並べる (数え上げ)。左端と番号は並べた順に読むので、組にして持つ。
  std::vector<int> st(n + 1, 0);
  for(int i= 0; i < q; ++i) {
   const auto& [l, r]= queries[i];
   ++st[r];
  }
  for(int i= 1; i <= n; ++i) st[i]+= st[i - 1];
  std::vector<std::pair<int, int>> order(q);
  for(int i= q; i--;) {
   const auto& [l, r]= queries[i];
   order[--st[r]]= {int(l), i};
  }
  U all= 0;
  for(U x: a) all|= x;
  const int L= all ? xor_basis_internal::top(all) + 1 : 0;
  U b[W]{};
  int p[W];
  std::fill(p, p + W, -1);
  XorBasis<U> res;
  // ここでは st[r] は、右端が r の問いの並びの先頭。
  for(int r= 0, k= 0; r <= n; ++r) {
   const int e= r < n ? st[r + 1] : q;
   for(; k < e; ++k) {
    const auto [l, i]= order[k];
    // 空でない欄は位置が 0 以上なので、位置が l 以上の欄だけを詰める (分岐なし)。
    int c= 0;
    U piv= 0;
    for(int h= L; h--;) {
     const bool in= p[h] >= l;
     res.v[c]= b[h], c+= in, piv|= U(in) << h;
    }
    res.r= c, res.piv= piv;
    f(i, static_cast<const XorBasis<U>&>(res));
   }
   if(r < n) push(b, p, a[r], r);
  }
 }
 int size() const { return n; }
 // x が a[l..r) の元の和で書けるか (空の和 0 も含む)。0 <= l <= r <= size()。
 bool contains(int l, int r, U x) const {
  U e[B];
  const int ne= run(l, r, e, [&](U m) { x= std::min<U>(x, x ^ m); });
  for(int t= 0; t < ne; ++t) x= std::min<U>(x, x ^ e[t]);
  return !x;
 }
 // x ^ (a[l..r) の元の和) の最大。
 U max_xor(int l, int r, U x= 0) const {
  U e[B];
  const int ne= run(l, r, e, [&](U m) { x= std::max<U>(x, x ^ m); });
  for(int t= 0; t < ne; ++t) x= std::max<U>(x, x ^ e[t]);
  return x;
 }
 // a[l..r) の元の張る空間の次元。
 int rank(int l, int r) const {
  U e[B];
  int c= 0;
  const int ne= run(l, r, e, [&](U m) { c+= m != 0; });
  for(int t= 0; t < ne; ++t) c+= e[t] != 0;
  return c;
 }
 // a[l..r) の元の張る空間の基底。写しの欄の元 (上の bit から順) と、消したあとの残りの元を並べたもので、XorBasis の形になる。
 XorBasis<U> basis(int l, int r) const {
  U e[B];
  XorBasis<U> res;
  const int ne= run(l, r, e, [&](U m) {
   if(m) res.v[res.r++]= m, res.piv|= U(1) << xor_basis_internal::top(m);
  });
  for(int t= 0; t < ne; ++t)
   if(e[t]) res.v[res.r++]= e[t], res.piv|= U(1) << xor_basis_internal::top(e[t]);
  return res;
 }
};
