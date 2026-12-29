#pragma once
#include <array>
#include <cassert>
#include <cstdint>
// Σ_{i=0}^{n-1} ⌊(a i + b) / m⌋ を AtCoder Library の floor_sum と同じ約束で求める (0 ≤ n < 2^32、1 ≤ m < 2^32、a と b は
// 任意。和は mod 2^64)。負の a、b と、m 以上の a、b は先に m の剰余に直し、残りは互除法で
//   a n + b < m なら終わり。Q = ⌊(a n + b) / m⌋、r = (a n + b) mod m として、n (n-1) / 2 ⌊a/m⌋ + n ⌊b/m⌋ を足し、
//   (n, m, a, b) を (Q - ⌊a/m⌋ n - ⌊b/m⌋, a mod m, m, r) にして繰り返す。
// Q は a と b を割る前の a n + b から求めるので、1 段の割り算 3 回は互いに待たない (AtCoder Library の形は a mod m と
// b mod m を作ってから割るので、割り算 2 回ぶんが 1 段の依存になる)。段の始めの n、m、a、b はどれも 32 bit に収まり、
// a n + b < 2^64。procon-judge の yosupo-sum-of-floor-of-linear の 3 回目の fs3_v0 を写したもの。
namespace floor_sum_internal {
using u32= unsigned;
using u64= unsigned long long;
// a, b < m
inline u64 floor_sum_lt(u32 n, u32 m, u32 a, u32 b) {
 u64 ans= 0;
 while(true) {
  const u64 y= (u64)a * n + b;
  if(y < m) break;
  const u64 Q= y / m;
  const u32 r= (u32)(y % m), qa= a / m, qb= b / m;
  ans+= (u64)n * (n - 1) / 2 * qa + (u64)n * qb;
  const u32 am= a - qa * m;
  const u64 nn= Q - (u64)qa * n - qb;
  if(nn == 0) break;
  n= (u32)nn, b= r, a= m, m= am;
 }
 return ans;
}
}
inline long long floor_sum(long long n, long long m, long long a, long long b) {
 using namespace floor_sum_internal;
 using floor_sum_internal::u32, floor_sum_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 assert(0 <= n && n < (1ll << 32));
 assert(1 <= m && m < (1ll << 32));
 u64 ans= 0;
 const u64 N= (u64)n, M= (u64)m;
 // a、b を [0, m) に直す (負なら下へ、m 以上なら上へずらした分を足し引きする)
 u64 A, B;
 if(a < 0) {
  A= (u64)(a % m + m) % M;
  ans-= N * (N - 1) / 2 * ((A - (u64)a) / M);
 } else {
  A= (u64)a % M;
  ans+= N * (N - 1) / 2 * ((u64)a / M);
 }
 if(b < 0) {
  B= (u64)(b % m + m) % M;
  ans-= N * ((B - (u64)b) / M);
 } else {
  B= (u64)b % M;
  ans+= N * ((u64)b / M);
 }
 return (long long)(ans + floor_sum_lt((u32)N, (u32)M, (u32)A, (u32)B));
}
// ==== 万能欧幾里得 (All-Purpose Euclid) ====
// モノイドの元 U と R の列の積 U^{b/c} rec(n, a, b mod c, c) を求める。rec は
//   rec(n, a, b, c) = R^{…} U R^{…} ... (n 個の U の間に、a i + b が c を超えるたびに R を挟んだ列)
// で、R は「x を a x + b に写す」、U は「x を 1 増やす」と思うと、i = 0 から n までの floor((a i + b) / c) の列が
// この列の R の位置になる。a >= c のときは、floor の商の分の U を先にまとめ、商の余りで再帰する。a < c のときは、
// x の範囲を入れ替えて (双曲線の方法) 同じ形の再帰にする。段の数は Euclid と同じく O(log(a + b + c))。
namespace floor_sum_internal {
using u128= unsigned __int128;
// モノイド (Node、op、ti) を受けて、上の列の積を返す。op は Node を返す関数、ti は単位元。
template <class Node, class Op> struct Euclid {
 const Op& op;
 Node ti;
 Node power(Node x, u64 e) const {
  Node r= ti;
  for(; e; e>>= 1, x= op(x, x))
   if(e & 1) r= op(r, x);
  return r;
 }
 Node rec(u64 n, u64 a, u64 b, u64 c, const Node& su, const Node& sr) const {
  if(!n) return ti;
  if(a >= c) return rec(n, a % c, b, c, su, op(power(su, a / c), sr));
  const u64 m= (u64)(((u128)a * n + b) / c);
  if(!m) return power(sr, n);
  const u64 cnt= n - (u64)(((u128)c * m - b - 1) / a);
  return op(op(power(sr, (c - b - 1) / a), su), op(rec(m - 1, c, (c - b - 1) % a, a, sr, su), power(sr, cnt)));
 }
 Node solve(u64 n, u64 a, u64 b, u64 c, const Node& su, const Node& sr) const { return op(power(su, b / c), rec(n, a, b % c, c, su, sr)); }
};
}
// Σ_{i=0}^{n-1} i^{k1} floor((a i + b)/c)^{k2} を、(k1, k2) の表で返す。0 <= k1 <= K1、0 <= k2 <= K2、1 <= c。
// n、a、b は 0 以上で、a (n - 1) + b < 2^64。Z は環 (+, *、0、1) で、ZMod か、あふれない大きさの整数の型。
// 和は i = 0 から n - 1 まで (既にある floor_sum と同じ数え方)。万能欧幾里得で、R 1 つぶんの
// (x^0, ..., x^{k1}) と (floor^0, ..., floor^{k2}) の積のモーメントを溜める。ノードは
// U と R の個数 (cnt_u、cnt_r) と、積のモーメント v[i][j] を持つ。2 つをつなぐときは、
// 右のモーメントの x と floor を左の個数だけずらすので、二項定理 (x + c)^i = Σ C(i,k) x^k c^{i-k} で配り直す。
// 手間は O(K1^2 K2^2 log(a + b + c))。
template <class Z, int K1, int K2> struct FloorSumPower {
 using u64= unsigned long long;
 using Table= std::array<std::array<Z, K2 + 1>, K1 + 1>;
 static constexpr int MAXK= K1 > K2 ? K1 : K2;
 // C[i][k] (0 <= k <= i <= MAXK)
 inline static constexpr auto BINOM= [] {
  std::array<std::array<int, MAXK + 1>, MAXK + 1> t{};
  for(int i= 0; i <= MAXK; ++i) {
   t[i][0]= 1;
   for(int j= 1; j <= i; ++j) t[i][j]= t[i - 1][j] + t[i - 1][j - 1];
  }
  return t;
 }();
 static Table solve(u64 n, u64 a, u64 b, u64 c, int k1, int k2) {
  assert(0 <= k1 && k1 <= K1), assert(0 <= k2 && k2 <= K2);
  assert(1 <= c);
  Table ret{};
  if(n == 0) return ret;
  struct Node {
   Z cnt_u= 0, cnt_r= 0;  // U と R を何回通ったか。a n + b が 2^31 を超えるので Z で持つ
   Z v[K1 + 1][K2 + 1]= {};
  };
  Node su, sr;
  su.cnt_u= Z(1);
  sr.cnt_r= Z(1);
  for(int i= 0; i <= k1; ++i) sr.v[i][0]= Z(1);
  const auto op= [k1, k2](const Node& l, const Node& r) {
   Node ret= l;
   Z pw_r[K1 + 1], pw_u[K2 + 1];
   pw_r[0]= Z(1), pw_u[0]= Z(1);
   for(int i= 0; i < k1; ++i) pw_r[i + 1]= pw_r[i] * l.cnt_r;
   for(int j= 0; j < k2; ++j) pw_u[j + 1]= pw_u[j] * l.cnt_u;
   ret.cnt_u+= r.cnt_u, ret.cnt_r+= r.cnt_r;
   for(int i= 0; i <= k1; ++i)
    for(int j= 0; j <= k2; ++j)
     for(int k= 0; k <= i; ++k)
      for(int m= 0; m <= j; ++m) ret.v[i][j]+= pw_r[k] * pw_u[m] * Z(BINOM[i][k]) * Z(BINOM[j][m]) * r.v[i - k][j - m];
   return ret;
  };
  Node ti;
  const floor_sum_internal::Euclid<Node, decltype(op)> euclid{op, ti};
  Node res= euclid.solve(n - 1, a, b, c, su, sr);
  // i = 0 の項を足す (万能欧幾里得の列は i = 1 からの寄与だけを持つ)
  const Z base= Z(b / c);
  Z pw= Z(1);
  for(int j= 0; j <= k2; ++j, pw*= base) res.v[0][j]+= pw;
  for(int i= 0; i <= k1; ++i)
   for(int j= 0; j <= k2; ++j) ret[i][j]= res.v[i][j];
  return ret;
 }
};
// Σ_{i=0}^{n-1} A^i B^{floor((a i + b)/c)}。Z は環 (+, *、0、1) で、ZMod か、あふれない大きさの整数の型。
// 0 <= a、0 <= b、1 <= c。万能欧幾里得で、列の積を (A の累乗、B の累乗、和) の 3 つ組で持つ。
// 手間は O(log(a + b + c))。
template <class Z> struct GeometricFloorSum {
 using u64= unsigned long long;
 static Z solve(u64 n, u64 a, u64 b, u64 c, const Z& A, const Z& B) {
  assert(1 <= c);
  if(!n) return Z();
  struct Node {
   Z u, r, v;
  };
  const auto op= [](const Node& l, const Node& r) {
   Node ret= l;
   ret.v= l.v + l.r * r.v * l.u, ret.u= l.u * r.u, ret.r= l.r * r.r;
   return ret;
  };
  // R 1 つが位置 1 つぶん (A の 1 乗を掛ける)、U 1 つが床 1 つぶん (B の 1 乗を掛ける)。
  const floor_sum_internal::Euclid<Node, decltype(op)> euclid{op, Node{Z(1), Z(1), Z()}};
  Z ret= euclid.solve(n - 1, a, b, c, Node{B, Z(1), Z()}, Node{Z(1), A, A}).v;
  // i = 0 の項 (A^0 B^{b/c}) を足す (列は i = 1 からの寄与だけを持つ)
  Z bp= Z(1), bb= B;
  for(u64 e= b / c; e; e>>= 1, bb*= bb)
   if(e & 1) bp*= bb;
  return ret+= bp;
 }
};
// min{ (a x + b) mod m | 0 <= x < n } を Euclid の再帰で求める。0 <= a, b < m、1 <= n、1 <= m < 2^32。
//
// a x + b が m を初めて超える x を、商 y = floor((a x + b) / m) ごとに選ぶと、余りは
//   a - 1 - ((m y + a - 1 - b) mod a)
// になる。y は 1 <= y <= floor((a (n - 1) + b) / m) を動く。最大も同じ形で、m y を初めて超える直前の x を
// 選ぶと余りは m - 1 - ((m y - b - 1) mod a) になる。どちらも法が m から a に下がるので、Euclid と同じ段数で終わる。
// 最小は x = 0 のときの b と、n - 1 のときの (a (n - 1) + b) mod m と比べる。
namespace floor_sum_internal {
// floor(u / m)。m < 2^32。m > 1024 なら double の商の誤差は、u < 2^53 で 1 未満、u < 2^64 でも数個なので、余りを見て直す。
// 商が大きく出ると q m が 2^64 を超えて巻き戻ることがあるので、余りは符号つきで見る (大きさは 2^35 ほどまで)。
inline u64 div_floor(u64 u, u64 m) {
 if(m > 1024) {
  u64 q= (u64)((double)u / (double)m);
  long long r= (long long)(u - q * m);
  while(r < 0) --q, r+= (long long)m;
  while(r >= (long long)m) ++q, r-= (long long)m;
  return q;
 }
 return u / m;
}
u64 min_mod_impl(u64 n, u64 m, u64 a, u64 b);
// max{ (a x + b) mod m | 0 <= x < n }。0 <= a, b < m。
inline u64 max_mod(u64 n, u64 m, u64 a, u64 b) {
 if(a == 0) return b;
 const u64 u= a * (n - 1) + b, ymax= div_floor(u, m), last= u - ymax * m;  // x = n-1 の余り
 if(ymax == 0) return last;
 const u32 mm= (u32)m, aa= (u32)a, bb= (u32)b, ma= mm % aa;
 const u64 lo= min_mod_impl(ymax, a, ma, (u32)((ma + aa - 1 - bb % aa) % aa));
 const u64 across= m - 1 - lo;
 return across > last ? across : last;
}
// min{ (a x + b) mod m | 0 <= x < n }。0 <= a, b < m。
inline u64 min_mod_impl(u64 n, u64 m, u64 a, u64 b) {
 if(a == 0) return b;
 const u64 u= a * (n - 1) + b, ymax= div_floor(u, m);
 if(ymax == 0) return b;
 const u32 mm= (u32)m, aa= (u32)a, bb= (u32)b, ma= mm % aa;
 const u64 hi= max_mod(ymax, a, ma, (u32)((ma + aa - 1 - bb % aa) % aa));
 const u64 across= a - 1 - hi;
 return across < b ? across : b;
}
}
inline unsigned long long min_of_mod_of_linear(unsigned long long n, unsigned long long m, unsigned long long a, unsigned long long b) {
 using namespace floor_sum_internal;
 assert(1 <= n), assert(1 <= m && m < (1ull << 32));
 if(a >= m) a%= m;
 if(b >= m) b%= m;  // 直したあとの a (n - 1) + b が 2^64 未満であること
 return min_mod_impl(n, m, a, b);
}
inline unsigned long long max_of_mod_of_linear(unsigned long long n, unsigned long long m, unsigned long long a, unsigned long long b) {
 using namespace floor_sum_internal;
 assert(1 <= n), assert(1 <= m && m < (1ull << 32));
 if(a >= m) a%= m;
 if(b >= m) b%= m;  // 直したあとの a (n - 1) + b が 2^64 未満であること
 return max_mod(n, m, a, b);
}
