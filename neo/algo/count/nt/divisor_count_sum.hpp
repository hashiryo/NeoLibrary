#pragma once
#include <cassert>
#include <cmath>
#include <vector>
// n 以下の約数関数の和 D(n) = Σ_{k=1}^{n} d(k) = Σ_{k=1}^{n} ⌊n/k⌋。0 ≤ n < 2^63。
//   unsigned __int128 divisor_count_sum(unsigned long long n);
//
// D(n) は双曲線 xy ≤ n の下の格子点の数。x ≤ ⌊√n⌋ の部分を数えて 2L - ⌊√n⌋² で出す (双曲線の対称性)。
// L のうち x ≤ x0 = ⌊(2n)^{1/3}⌋ の部分は ⌊n/x⌋ を 1 つずつ足し、x0 < x ≤ ⌊√n⌋ の部分は格子点の凸包を
// たどって辺の下の台形をまとめて数える (gbroxey の "Convex Hulls for Fast Sums"、2025)。凸包は傾きの
// 区間を Stern–Brocot 木の中央値 (dx1 + dx2, dy1 + dy2) で狭めて求める。手間は O(n^{1/3} log n)。
// - 座標 y と傾きの差 dy は符号付きで持つ。y - dy が負になる場面があり、その点は曲線の内側として扱う。
//   u64 で持つと回り込んで、内側のループが止まらない。
// - x·y と dx·y の比較は 128 bit で取る。x ≤ √n、y ≤ 2n^{2/3} で、積は 2n に近づく。
// - ⌊√n⌋ と ⌊(2n)^{1/3}⌋ は、double で見積もった値を整数の 2 乗と 3 乗で直して出す (kth_root.hpp の
//   kth_root と同じ形)。この 2 つだけのために kth_root.hpp を読むと閉包が 3.6 KB 増えるので、
//   ここに小さく持つ。整数の根は 5 か所に写しがあり、1 か所に寄せる整理は別に行う。
// - (1, c) の方向はスタックに積まない。x = x0 では曲線の傾きが n^{1/3} ほどなので、中央値の
//   探索が (1,1)、(1,2)、…と 1 つずつ狭まり、そのまま積むと n = 2^63-1 で 132 万個になる。
//   スタックには族を 1 つの数 family で表し、(0,1) と組む中央値では歩が内側でない限り c を
//   上げ、族の所まで降りたときは前回の先頭から内側になるまで c を下ろす。c は族の歩
//   (x+1, y-c) の判定だけで進み、上げ下げの合計は族の長さほどになる。
namespace divisor_count_sum_internal {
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
// (x0, y0), (x0 + dx, y0 - dy), (x0 + dx, 0), (x0, 0) の台形のうち、x0 < x の格子点の数。
[[gnu::always_inline]] inline u128 trapezoid(i64 y0, u64 dx, u64 dy) {
 u128 r= (u128)(dx + 1) * (u64)(y0 - (i64)dy);
 r+= (u128)(dx + 1) * (dy + 1) / 2 + 1;
 r-= (u64)y0 + 1;
 return r;
}
// (x0, y0) を左上として、x ≤ x1 で曲線の内側の格子点を、凸包の辺ごとの台形で数える。
// inside(x, y) は点が内側か、prune(x, y, dx, dy) は傾き -dy/dx がその点で曲線より上か。
template <class Inside, class Prune>
inline u128 convex_lattice_count(u64 x0, i64 y0, u64 x1, const Inside& inside, const Prune& prune) {
 struct Dir {
  u64 dx, dy;
 };
 std::vector<Dir> st;
 st.push_back({1, 0});
 u64 x= x0;
 i64 y= y0;
 u128 res= 0;
 u64 family= 0;  // スタックに積まない族 (1,1)、(1,2)、…、(1,family) の最大の c。0 なら族は無い。
 Dir cur= {0, 1};  // (0,1) から始める。これはスタックに積まない。
 bool cur_family= false;  // cur が族の先頭 (スタックに無い) か
 while(true) {
  const Dir d1= cur;
  while(x + d1.dx <= x1 && !inside(x + d1.dx, y - (i64)d1.dy)) {
   res+= trapezoid(y, d1.dx, d1.dy) - 1;
   x+= d1.dx;
   y-= (i64)d1.dy;
  }
  if(y == 0) break;
  Dir d2= d1;
  // スタックを降りて、次に使う方向を探す。
  while(true) {
   if(st.empty()) break;
   if(family && st.back().dx == 1 && st.back().dy == 0) {
    // 族の所まで降りた。前回の先頭から、歩が内側になるまで c を下ろす。
    u64 c= (x < x1) ? family : 0;
    while(c && inside(x + 1, y - (i64)c)) --c;
    if(c != 0) {
     if(c < family) d2= {1, c + 1};
     family= c;
     cur= {1, c};
     cur_family= true;
     break;
    }
    family= 0;
    d2= {1, 1};
    continue;
   }
   cur= st.back();
   if(x + cur.dx <= x1 && !inside(x + cur.dx, y - (i64)cur.dy)) {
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
   while(x + 1 <= x1 && !inside(x + 1, y - (i64)(c + 1))) ++c;
   if(c > cur.dy) {
    assert(family == 0);
    family= c;
    cur= {1, c};
    cur_family= true;
   }
   const Dir m{cur.dx, cur.dy + 1};  // (0,1) との組
   if(x + m.dx > x1 || prune(x + m.dx, y - (i64)m.dy, cur.dx, cur.dy)) skip= true;
   else d2= m;
  }
  if(!skip)
   while(true) {
    const Dir m{cur.dx + d2.dx, cur.dy + d2.dy};
    if(x + m.dx <= x1 && !inside(x + m.dx, y - (i64)m.dy)) {
     cur= m;
     cur_family= false;
     st.push_back(m);
    } else {
     if(x + m.dx > x1 || prune(x + m.dx, y - (i64)m.dy, cur.dx, cur.dy)) break;
     d2= m;
    }
   }
  // 次の回で使う方向を、スタックから外しておく。
  if(cur_family) family= cur.dy - 1;
  else st.pop_back();
 }
 return res;
}
}
// n 以下の約数関数の和 D(n) = Σ_{k=1}^{n} d(k)。0 ≤ n < 2^63。O(n^{1/3} log n) 時間、O(n^{1/3}) の場所 (2^63-1 で 32768 個)。
inline unsigned __int128 divisor_count_sum(unsigned long long n) {
 using namespace divisor_count_sum_internal;
 assert(n < (1ull << 63));
 if(n == 0) return 0;
 const u64 x1= isqrt(n), x0= icbrt(2 * n), y0= n / x0;
 const auto inside= [n](u64 x, i64 y) { return y < 0 || (u128)x * (u64)y <= n; };
 const auto prune= [](u64 x, i64 y, u64 dx, u64 dy) { return (i128)dx * y <= (i128)dy * x; };
 u128 c= convex_lattice_count(x0, (i64)y0 + 1, x1, inside, prune);
 for(u64 i= 1; i <= x0; ++i) c+= (u128)(n / i) + 1;
 c-= x1;
 return 2 * c - (u128)x1 * x1;
}
