#pragma once
#include <cassert>
#include <cmath>
#include <vector>
// n 以下の約数の和の総和 Σσ(n) = Σ_{i=1}^{n} σ(i) = Σ_{x=1}^{n} x⌊n/x⌋。0 ≤ n < 2^63。
//   unsigned __int128 sigma_sum(unsigned long long n);
//
// Σσ(n) は xy ≤ n の格子点を重み x で数えたもの。x ≤ x1 = ⌊√n⌋ と x > x1 に分け、後者を
// x と y の入れ替えで前者の形に直すと、
//   Σσ(n) = x1·T(x1) + Σ_{x≤x1, y>x1, xy≤n} (x + y)
// になる (T は三角数)。x ≤ x0 = ⌊(2n)^{1/3}⌋ の部分は ⌊n/x⌋ を 1 つずつ足し、
// x0 < x ≤ x1 の部分は格子点の凸包の辺ごとの台形でまとめて足す (Min_25「格子点の数え上げの
// 高速化」2018 の S_1(n) の形)。凸包を Stern–Brocot 木の中央値でたどる部分は
// divisor_count_sum.hpp と分けて持つ (数を数える側は多くの問題が読むので簡素に保つ)。
// 手間は O(n^{1/3} log n)。
//
// 台形 (x, y) -> (x + dx, y - dy) の列 x + i (i = 1..dx) の高さは h_i = y - ⌊i·dy/dx⌋ で、
//   F0 = Σ⌊i·dy/dx⌋、F1 = Σ i·⌊i·dy/dx⌋、F2 = Σ⌊i·dy/dx⌋²   (i = 1..dx)
// として、台形ごとに次を足す。Hx は x の重みの和、Hy は Σ h_i(h_i-1)/2。
//   Hx = Σ_i (x+i)·h_i    = y·(dx·x + dx(dx+1)/2) - x·F0 - F1
//   Hy = Σ_i h_i(h_i-1)/2 = (dx·y² - 2y·F0 + F2 - dx·y + F0) / 2
// 最後に正方形の部分 x0 < x ≤ x1、y ≤ x1 を引く。
//
// F0、F1、F2 は、中央値 m = u + v を作るときに、隣どうしの方向 (u = (a,c) が浅い方、
// v = (b,d) が深い方、ad - bc = 1) から O(1) に出す。
//   F0(m) = F0(u) + F0(v) + b·c
//   F1(m) = F1(u) + F1(v) + a·F0(v) + c·(b(b+1)/2 + a·b)
//   F2(m) = F2(u) + F2(v) + 2c·F0(v) + c²·b
// v = (0,1) のときは u = (1,c) に限るので、m = (1,c+1) の値を直に置く。台形 1 つあたりの
// 手間は O(1)。台形ごとに FloorSumPower を呼ぶ形は 1 台形あたり 3.8 µs かかり、この形の
// 300 倍遅い (n = 10^18 で 57 秒)。
//
// (1, c) の方向はスタックに積まない。x = x0 では曲線の傾きが n^{1/3} ほどなので、中央値の
// 探索が (1,1)、(1,2)、…と 1 つずつ狭まり、そのまま積むと n = 2^63-1 で 132 万個
// (1 つ 64 byte) になる。スタックには族 (1,1)、(1,2)、…、(1,family) を 1 つの数 family で
// 表し、(0,1) と組む中央値では歩が外側である限り c を上げ、族の所まで降りたときは前回の
// 先頭から歩が外側でなくなるまで c を下ろす。c は族の歩 (x+1, y-c) の判定だけで進み、
// 上げ下げの合計は族の長さほどになる。
//
// - 座標 y と傾きの差 dy は符号付きで持つ。y - dy が負になる場面があり、その点は曲線の内側として
//   扱う。u64 で持つと回り込んで、内側のループが止まらない。
// - x·y、dx·y、dx·dy の比較と積は 128 bit で取る。Σσ は 2^63-1 で 6.99×10^37 になり、u128 に収まる。
namespace sigma_sum_internal {
using u64= unsigned long long;
using i64= long long;
using i128= __int128;
using u128= unsigned __int128;
[[gnu::always_inline]] inline u64 isqrt(u64 n) {
 u64 r= (u64)std::sqrt((double)n);
 while((u128)r * r > n) --r;
 while((u128)(r + 1) * (r + 1) <= n) ++r;
 return r;
}
[[gnu::always_inline]] inline u64 icbrt(u64 n) {
 u64 r= (u64)std::cbrt((double)n);
 while((u128)r * r * r > n) --r;
 while((u128)(r + 1) * (r + 1) * (r + 1) <= n) ++r;
 return r;
}
[[gnu::always_inline]] inline u128 tri(u64 a) { return (u128)a * (a + 1) / 2; }
struct Dir {
 u64 dx, dy;
 u128 f0, f1, f2;  // Σ⌊i·dy/dx⌋, Σ i·⌊i·dy/dx⌋, Σ⌊i·dy/dx⌋² (i = 1..dx)
};
// (1, c) の方向。dx = 1 なので F0 = F1 = c、F2 = c²。
[[gnu::always_inline]] inline Dir ladder(u64 c) { return {1, c, c, c, (u128)c * c}; }
// u が浅い方 (a·d - b·c = 1)、v が深い方。v = (0,1) なら u = (1,c)。
[[gnu::always_inline]] inline Dir mediant(const Dir& u, const Dir& v) {
 Dir m{u.dx + v.dx, u.dy + v.dy, 0, 0, 0};
 if(v.dx == 0) {
  const u64 c= u.dy + 1;
  m.f0= m.f1= c;
  m.f2= (u128)c * c;
  return m;
 }
 m.f0= u.f0 + v.f0 + (u128)v.dx * u.dy;
 m.f1= u.f1 + v.f1 + (u128)u.dx * v.f0 + (u128)u.dy * (tri(v.dx) + (u128)u.dx * v.dx);
 m.f2= u.f2 + v.f2 + 2 * (u128)u.dy * v.f0 + (u128)u.dy * u.dy * v.dx;
 return m;
}
}
// Σ_{i=1}^{n} σ(i)。0 ≤ n < 2^63。O(n^{1/3} log n) 時間、O(n^{1/3}) の場所 (2^63-1 で 32768 個)。
inline unsigned __int128 sigma_sum(unsigned long long n) {
 using namespace sigma_sum_internal;
 assert(n < (1ull << 63));
 if(n == 0) return 0;
 const u64 x1= isqrt(n), x0= icbrt(2 * n);
 u128 direct= 0;
 for(u64 x= 1; x <= x0; ++x) {
  const u64 q= n / x;
  if(q > x1) direct+= (u128)(q - x1) * x + tri(q) - tri(x1);
 }
 u128 hx= 0, hy= 0;
 if(x0 < x1) {
  std::vector<Dir> st;
  st.push_back({1, 0, 0, 0, 0});
  u64 family= 0;  // スタックに積まない族 (1,1)、(1,2)、…、(1,family) の最大の c。0 なら族は無い。
  u64 x= x0;
  i64 y= (i64)(n / x0) + 1;
  Dir cur= {0, 1, 0, 0, 0};  // (0,1) から始める。これはスタックに積まない。
  bool cur_family= false;  // cur が族の先頭 (スタックに無い) か
  while(true) {
   const Dir d1= cur;
   while(x + d1.dx <= x1 && !(y - (i64)d1.dy < 0 || (u128)(x + d1.dx) * (u64)(y - (i64)d1.dy) <= n)) {
    assert(d1.dx >= 1);
    hx+= (u128)y * ((u128)d1.dx * x + (u128)d1.dx * (d1.dx + 1) / 2) - (u128)x * d1.f0 - d1.f1;
    hy+= ((u128)d1.dx * y * y - 2 * (u128)y * d1.f0 + d1.f2 - (u128)d1.dx * y + d1.f0) / 2;
    x+= d1.dx;
    y-= (i64)d1.dy;
   }
   if(y == 0) break;
   Dir d2= d1;
   // スタックを降りて、次に使う方向を探す。
   while(true) {
    if(st.empty()) break;
    if(family && st.back().dx == 1 && st.back().dy == 0) {
     // 族の所まで降りた。前回の先頭から、歩が外側でなくなるまで c を下ろす。
     u64 c= (x < x1) ? family : 0;
     while(c && (y < (i64)c || (u128)(x + 1) * (u64)(y - (i64)c) <= n)) --c;
     if(c != 0) {
      if(c < family) d2= ladder(c + 1);
      family= c;
      cur= ladder(c);
      cur_family= true;
      break;
     }
     family= 0;
     d2= ladder(1);
     continue;
    }
    cur= st.back();
    if(x + cur.dx <= x1 && !(y - (i64)cur.dy < 0 || (u128)(x + cur.dx) * (u64)(y - (i64)cur.dy) <= n)) {
     cur_family= false;
     break;
    }
    st.pop_back();
    d2= cur;
   }
   if(st.empty()) break;
   // 中央値で狭めて、この点での方向を決める。(0,1) と組むのは最初の 1 回だけなので、
   // そこで (1,c) を 1 つずつ作らずに c を上げ、先に済ませる。
   bool skip= false;
   if(d2.dx == 0) {
    u64 c= cur.dy;
    while(x + 1 <= x1 && !(y - (i64)(c + 1) < 0 || (u128)(x + 1) * (u64)(y - (i64)(c + 1)) <= n)) ++c;
    if(c > cur.dy) {
     assert(family == 0);
     family= c;
     cur= ladder(c);
     cur_family= true;
    }
    const Dir m= mediant(cur, d2);  // (1, cur.dy + 1)
    const i64 yy= y - (i64)m.dy;
    if(x + m.dx > x1 || (yy >= 0 && (i128)cur.dx * yy <= (i128)cur.dy * (x + m.dx))) skip= true;
    else d2= m;
   }
   if(!skip)
    while(true) {
     const Dir m= mediant(cur, d2);
     const i64 yy= y - (i64)m.dy;
     if(x + m.dx <= x1 && !(yy < 0 || (u128)(x + m.dx) * (u64)yy <= n)) {
      cur= m;
      cur_family= false;
      st.push_back(m);
     } else {
      if(x + m.dx > x1 || (yy >= 0 && (i128)cur.dx * yy <= (i128)cur.dy * (x + m.dx))) break;
      d2= m;
     }
    }
   // 次の回で使う方向を、スタックから外しておく。
   if(cur_family) family= cur.dy - 1;
   else st.pop_back();
  }
 }
 const u128 hull= hx + hy - (u128)(x1 + 1) * (tri(x1) - tri(x0)) - (u128)(x1 - x0) * tri(x1);
 return (u128)x1 * tri(x1) + direct + hull;
}
