#pragma once
// 合成の段の計算 (ntt_compose.hpp) の AVX2 の実装。Impl は核の中身で、長さは葉 (8 語のベクトル) の数で受ける。
#include <algorithm>
#include "neo/base/core/convolve/ntt_avx2_graeffe.hpp"

// 段をまたいで変換を引き継ぐ計算。合成とその転置の段では、1 段の積を係数に戻し、x の幅を半分に切り詰めて、また変換する。この 3 つをまとめて、変換の計算の一部を省く。
// 長さ 8 N の変換の前半 (葉 0, ..., N / 2 - 1) を、B 本ずつの区画 J = N / (2 B) 個とみる。区画は、y の評価点を 1 つ決めたときの、x の多項式 (次数 8 B 未満) の変換になっている。
// 切り詰めは x だけの話なので、区画ごとに係数へ戻し、後ろ半分を捨てて進めれば、y については何もしなくてよい。y^J = 1 の点と y^J = -1 の点を行き来する分だけ、y の段を回す。
// そのための係数は、区画の前半だけを詰めて c に持つ (N / 4 本)。
template <class Impl, unsigned P> struct NttLevels {
 using V= neo_ntt_avx2_internal::V;
 using u32= unsigned;
 using factor= neo_ntt_avx2_internal::factor;
 using Pair= NttGraeffeAvx2<Impl>;
 using Stages= typename Impl::Stages;
 static constexpr int PIECE= 64;  // 小さい区画の段を 1 度に回す本数
 // down では、k = 0 が分母、k = 1 が分子 (無ければ null)。v は積の葉 (N / 2 本)、c は詰めた係数、s は区画を広げる作業場 (N / 8 本)。keep は、分母の変換を残す場所 (N 本。残さないなら null)。
 // up では、v[0] が積の葉 (N 本)、keep が次の段の分母の変換。
 u32 *v[2], *c[2], *s[2], *keep;
 int N, B, J;

 static V load(const u32* p) { return neo_ntt_avx2_internal::vload<P>(p); }
 static void store(u32* p, V x) { neo_ntt_avx2_internal::vstore<P>(p, x); }
 static V low(V x) { return neo_ntt_avx2_internal::vlow<P>(x); }
 static V plus(V x, V y) { return neo_ntt_avx2_internal::vplus<P>(x, y); }
 static V diff(V x, V y) { return neo_ntt_avx2_internal::vdiff<P>(x, y); }
 static V times(V x, const factor& f) { return neo_ntt_avx2_internal::vscale<P>(x, f); }
 static factor constant(u32 w) { return neo_ntt_avx2_internal::splat<P>(w); }
 static factor quarter(bool inv) { return constant(Impl::template unity_root<P>(4, inv)); }
 static const u32* table(int L, bool inv) { return Impl::template stage_table<P>(L, inv); }
 // 段のひねりの表 t (4 分の 1 が h 本) の、k 番目 (1, 2, 3) の i 個目。
 static factor twist(const u32* t, int h, int k, int i) { return neo_ntt_avx2_internal::splat<P>(t[(k - 1) * h + i], t[(k + 2) * h + i]); }

 // d の nv 本の、長さ h 以下の段。
 template <bool inv> static void inner(u32* d, int nv, int h) {
  if (h == 1) return;
  if (h > PIECE) {
   for (int b= 0; b < nv; b+= h) Stages::template walk<P, !inv, inv, true>(d + 8 * b, nullptr, h);
   return;
  }
  for (int b= 0; b < nv; b+= PIECE)
   [&]<int... e>(std::integer_sequence<int, e...>) { ((h == 2 << e ? Stages::template stages<P, inv, true, PIECE, (2 << e)>(d + 8 * b) : void()), ...); }(std::make_integer_sequence<int, 6>());
 }
 // 区画の nv 本分の計算。IN なら、src を係数の前半へ戻す。OUT なら、係数の前半を進めて dst に置く (両方なら、間で J 倍する)。
 // MODE は c の使い方。0 は c から係数を読み、1 は戻した係数を c に写し、2 は戻した係数 (J 倍したもの) から c を引く。
 template <bool IN, bool OUT, int MODE> void blocks(u32* dst, u32* src, u32* e, int nv) const {
  const int h= B / 4;
  const u32 *ti= h > 1 ? table(B, true) : nullptr, *tf= h > 1 ? table(B, false) : nullptr;
  const factor ii= quarter(true), im= quarter(false), k= constant(u32(J));
  if constexpr (IN) inner<true>(src, nv, h);
  for (int b= 0; b < nv; b+= B, e+= 4 * B)
   for (int j= 0; j < h; ++j) {
    const auto tw= [&](V x, const u32* t, int q) { return h > 1 ? times(x, twist(t, h, q, j)) : low(x); };
    u32 *x0= e + 8 * j, *z0= x0 + 8 * h;
    V x, z;
    if constexpr (IN) {
     const u32 *p0= src + 8 * (b + j), *p1= p0 + 8 * h, *p2= p1 + 8 * h, *p3= p2 + 8 * h;
     const V y0= low(load(p0)), y1= tw(load(p1), ti, 1), y2= tw(load(p2), ti, 2), y3= tw(load(p3), ti, 3);
     x= low(plus(low(plus(y0, y1)), low(plus(y2, y3)))), z= low(plus(low(diff(y0, y1)), times(diff(y2, y3), ii)));
    } else x= load(x0), z= load(z0);
    if constexpr (MODE == 1) store(x0, x), store(z0, z);
    if constexpr (IN && OUT) x= times(x, k), z= times(z, k);
    if constexpr (MODE == 2) x= low(diff(x, load(x0))), z= low(diff(z, load(z0)));
    if constexpr (OUT) {
     u32 *p0= dst + 8 * (b + j), *p1= p0 + 8 * h, *p2= p1 + 8 * h, *p3= p2 + 8 * h;
     const V f= times(z, im);
     store(p0, low(plus(x, z))), store(p1, tw(diff(x, z), tf, 1)), store(p2, tw(plus(x, f), tf, 2)), store(p3, tw(diff(x, f), tf, 3));
    }
   }
  if constexpr (OUT) inner<false>(dst, nv, h);
 }
 // e の行 rows 本 (B / 2 本ずつ) の節の、y の段 (基数 4 か 2)。ひねりは、詰める前の添字 r B + j で引く。
 template <bool inv> void rows4(u32* e, int rows) const {
  const int R= rows / 4, w= B / 2, h= R * B, d= 8 * R * w;
  const u32* t= table(4 * h, inv);
  const factor im= quarter(inv);
  for (int r= 0; r < R; ++r)
   for (int j= 0; j < w; ++j) {
    u32 *p0= e + 8 * (r * w + j), *p1= p0 + d, *p2= p1 + d, *p3= p2 + d;
    const int i= r * B + j;
    const V u0= load(p0), u1= load(p1), u2= load(p2), u3= load(p3);
    if constexpr (inv) {
     const V y1= times(u1, twist(t, h, 1, i)), y2= times(u2, twist(t, h, 2, i)), y3= times(u3, twist(t, h, 3, i));
     const V a= low(plus(u0, y1)), b= low(diff(u0, y1)), g= low(plus(y2, y3)), f= times(diff(y2, y3), im);
     store(p0, low(plus(a, g))), store(p1, low(plus(b, f))), store(p2, low(diff(a, g))), store(p3, low(diff(b, f)));
    } else {
     const V a= low(plus(u0, u2)), b= low(diff(u0, u2)), g= low(plus(u1, u3)), f= times(diff(u1, u3), im);
     store(p0, low(plus(a, g))), store(p1, times(diff(a, g), twist(t, h, 1, i))), store(p2, times(plus(b, f), twist(t, h, 2, i))), store(p3, times(diff(b, f), twist(t, h, 3, i)));
    }
   }
 }
 template <bool inv> void rows2(u32* e) const {
  const int w= B / 2;
  const u32* t= table(4 * B, inv);  // 先頭の B 個が、1 の原始 2 B 乗根の冪
  for (int j= 0; j < w; ++j) {
   u32 *p0= e + 8 * j, *p1= p0 + 8 * w;
   const factor f= twist(t, B, 1, j);
   const V u= load(p0), x= load(p1), y= inv ? times(x, f) : x;
   store(p0, low(plus(u, y))), store(p1, inv ? low(diff(u, y)) : times(diff(u, y), f));
  }
 }
 // 行 total 本の中の、行 rows 本以下の y の段を全部回す。
 template <bool inv> void rows_all(u32* e, int total, int rows) const {
  if (rows == 1) return;
  if constexpr (inv) rows_all<inv>(e, total, rows == 2 ? 1 : rows / 4);
  for (int r= 0; r < total; r+= rows) rows == 2 ? rows2<inv>(e + 4 * B * r) : rows4<inv>(e + 4 * B * r, rows);
  if constexpr (!inv) rows_all<inv>(e, total, rows == 2 ? 1 : rows / 4);
 }
 // y^J = 1 と y^J = -1 の間を移る、いちばん上の段。back なら、y^J = -1 の点の側 (葉 N / 2, ..., N - 1) の節から y^J = 1 の側へ、そうでなければその逆へ移る。
 // fix は分母の印。行 J の係数が行 0 に巻き付いていて、行 0 のもとの値は 1 と分かっているので、行 0 を 2 - 行 0 に替えると、y^J = -1 の側の巻き付き方になる。
 // ひねりの表は、どちらの段も、大きさが 2 の冪の間隔で何本も並べて読む。1 つのループで両方を読むと、キャッシュの同じ組に集まって追い出し合うので、短く区切って 2 つのループに分ける。
 template <bool back> void top(u32* e, bool fix= false) const {
  const int R= J / 4, w= B / 2, d= 8 * R * w, h= N / 8;
  const u32 *t1= table(N / 2, !back), *t2= table(N, back);
  const factor im= quarter(back), ii= quarter(!back);
  for (int r= 0; r < R; ++r)
   for (int s= 0; s < w; s+= 32) {
    const int end= std::min(w, s + 32);
    u32* const a0= e + 8 * r * w;
    const auto near= [&] {  // 長さ N / 2 の段
     for (int j= s; j < end; ++j) {
      u32 *p0= a0 + 8 * j, *p1= p0 + d, *p2= p1 + d, *p3= p2 + d;
      const int i= r * B + j;
      const V u0= load(p0), u1= load(p1), u2= load(p2), u3= load(p3);
      if constexpr (!back) {
       const V y1= times(u1, twist(t1, h, 1, i)), y2= times(u2, twist(t1, h, 2, i)), y3= times(u3, twist(t1, h, 3, i));
       const V a= low(plus(u0, y1)), b= low(diff(u0, y1)), g= low(plus(y2, y3)), f= times(diff(y2, y3), ii);
       store(p0, low(plus(a, g))), store(p1, low(plus(b, f))), store(p2, low(diff(a, g))), store(p3, low(diff(b, f)));
      } else {
       const V a= low(plus(u0, u2)), b= low(diff(u0, u2)), g= low(plus(u1, u3)), f= times(diff(u1, u3), ii);
       store(p0, low(plus(a, g))), store(p1, times(diff(a, g), twist(t1, h, 1, i))), store(p2, times(plus(b, f), twist(t1, h, 2, i))), store(p3, times(diff(b, f), twist(t1, h, 3, i)));
      }
     }
    };
    const auto far= [&] {  // 長さ N の段の、葉 N / 2 から先の節につながる半分
     for (int j= s; j < end; ++j)
      for (int q= 0; q < 2; ++q) {
       u32 *p0= a0 + 8 * j + q * d, *p2= p0 + 2 * d;
       const int i= r * B + j + q * h;
       const factor f2= twist(t2, 2 * h, 2, i), f3= twist(t2, 2 * h, 3, i);
       if constexpr (!back) {
        const V x= load(p0), z= times(load(p2), im);
        store(p0, times(plus(x, z), f2)), store(p2, times(diff(x, z), f3));
       } else {
        const V x= times(load(p0), f2), z= times(load(p2), f3);
        store(p0, low(plus(x, z))), store(p2, times(diff(x, z), im));
       }
      }
    };
    if constexpr (back) far();
    near();
    if (fix && r == 0)
     for (int j= s; j < end; ++j) store(a0 + 8 * j, low(diff(j ? _mm256_setzero_si256() : _mm256_setr_epi32(2, 0, 0, 0, 0, 0, 0, 0), load(a0 + 8 * j))));
    if constexpr (!back) far();
   }
 }
 // 節を、それ以上分けずに片付けるか。
 bool small(int nv) const { return nv / 4 < std::max(B, PIECE); }

 // down：積の葉 v を、x の幅を半分にした次の段の、積の葉に替える。
 // 次の段の分母 q と分子 p の変換の、葉 first, ..., first + nv - 1 から、次の積の葉を作る。q と p の先頭は葉 base。
 void products(const u32* q, const u32* p, int first, int nv, int base) const {
  if (v[1]) Pair::template graeffe<P, 1, false>(v[1], p, q, N, first / 2, nv / 2, base);
  Pair::template graeffe<P, 0, true>(v[0], q, q, N, first / 2, nv / 2, base);
 }
 void down_lower(int first, int nv) const {
  if (small(nv)) {
   u32* const q= (keep ? keep : v[0]) + 8 * first;
   for (int k : {1, 0})
    if (v[k]) blocks<true, true, 1>(k ? v[1] + 8 * first : q, v[k] + 8 * first, c[k] + 4 * first, nv), rows_all<true>(c[k] + 4 * first, nv / B, nv / B);
   return products(q, v[1] ? v[1] + 8 * first : nullptr, first, nv, first);
  }
  for (int t= 0; t < 4; ++t) down_lower(first + t * nv / 4, nv / 4);
  for (int k : {1, 0})
   if (v[k]) rows4<true>(c[k] + 4 * first, nv / B);
 }
 void down_upper(int first, int nv) const {
  if (small(nv)) {
   u32* const q= keep ? keep + 8 * (N / 2 + first) : s[0];
   for (int k : {1, 0})
    if (v[k]) rows_all<false>(c[k] + 4 * first, nv / B, nv / B), blocks<false, true, 0>(k ? s[1] : q, nullptr, c[k] + 4 * first, nv);
   return products(q, s[1], N / 2 + first, nv, N / 2 + first);
  }
  for (int k : {1, 0})
   if (v[k]) rows4<false>(c[k] + 4 * first, nv / B);
  for (int t= 0; t < 4; ++t) down_upper(first + t * nv / 4, nv / 4);
 }
 void down() const {
  for (int t= 0; t < 4; ++t) down_lower(t * N / 8, N / 8);
  for (int k : {1, 0})
   if (v[k]) top<false>(c[k], k == 0);
  for (int t= 0; t < 2; ++t) down_upper(t * N / 4, N / 4);
 }

 // up：down の転置。a(x, y) = v の積のうち、y の次数が J 以上の行で、x の幅が 4 B までの所を取り出し、次の段の変換と、分母 keep との積にする。
 // y^J 以上の行は、y^J = 1 での余りと y^J = -1 での余りの差の半分。
 void up_upper(int first, int nv) const {
  if (small(nv)) return blocks<true, false, 1>(nullptr, v[0] + 8 * (N / 2 + first), c[0] + 4 * first, nv), rows_all<true>(c[0] + 4 * first, nv / B, nv / B);
  for (int t= 0; t < 4; ++t) up_upper(first + t * nv / 4, nv / 4);
  rows4<true>(c[0] + 4 * first, nv / B);
 }
 // 積は葉 2 first から先に置くので、後ろの節から順に回せば、まだ読んでいない葉を壊さない。
 void up_lower(int first, int nv) const {
  if (small(nv)) {
   rows_all<false>(c[0] + 4 * first, nv / B, nv / B), blocks<true, true, 2>(s[0], v[0] + 8 * first, c[0] + 4 * first, nv);
   return Pair::template graeffe_up<P>(v[0], s[0], keep, N, first, nv, first);
  }
  rows4<false>(c[0] + 4 * first, nv / B);
  for (int t= 4; t--;) up_lower(first + t * nv / 4, nv / 4);
 }
 void up() const {
  for (int t= 0; t < 2; ++t) up_upper(t * N / 4, N / 4);
  top<true>(c[0]);
  for (int t= 4; t--;) up_lower(t * N / 8, N / 8);
 }
};
