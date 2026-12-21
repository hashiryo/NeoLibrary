#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/util/splitmix64.hpp"
// 無向グラフ (n 頂点、辺の並び es) の最大カットの大きさ (辺の数) を返す。頂点を 2 つの集合に分けたとき、両方にまたがる辺の数の
// 最大を求める。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)。自己ループは無視し、多重辺は 1 本として扱う。
// 端点が 0 <= v < n の外なら assert で止まる。n = 0 なら 0 を返す。返すのは値だけで、分け方 (頂点の集合) は返さない。
// 算法は厳密な分枝限定。次の還元と上界を使う。
// - 次数 0 の頂点を除く。次数 1 の頂点 v (隣 u) は、v を u と反対側に置く最適解があるので、辺 (u, v) を切り離して答えに 1 を足す。
// - 残りを連結成分に分け、成分ごとに解いて足す。二部グラフの成分はすべての辺をまたがせられるので辺の数をそのまま足す。
//   局所探索の下界が floor(n^2 / 4) 以上なら、Turán の上界と一致するのでそのまま返す。
// - 分枝は、各成分の頂点を次数の大きい順 (64 頂点以下の成分では同じ次数なら番号の大きい順、65 頂点以上の成分では番号の
//   小さい順) に並べた固定の順で行う。頂点 v を側 0 と側 1 の両方に置いた子に分かれ、根では対称性から最初の頂点を側 0 に
//   固定して枝を半分にする。
// - 上界は、割り当てた頂点の間のカット cur、未割り当ての頂点 u ごとの「割り当てた側への辺で得られる最大 max(cnt0, cnt1)」の和 S、
//   未割り当てどうしの辺の数 EU から、cur + S + EU を取る。前処理で辺素なクリークの詰め合わせを作り、クリーク K_k の残りの
//   頂点数を r とすると、K_k の中の残りの辺 C(r, 2) 本のうちまたげるのは floor(r^2 / 4) 本以下なので、差 g(r) = floor((r - 1)^2 / 4)
//   を詰め合わせ全体で EU から引く。詰め合わせは K_5 以上を次数の小さい頂点から貪欲に見つけ、残った辺からは辺素な三角形を貪欲に
//   加える。頂点数が 20 以上 64 以下で辺が密な成分 (5 m >= n (n - 1)) では、頂点の並びの 2 箇所の入れ替えで詰め合わせを
//   作り直し、深い深さに重みを置いた節約の和 (d が n / 2 - 3 以上 n - 8 以下の g(r_d) の和) が増える入れ替えを
//   受け入れる。入れ替えを試す回数は、さらに密な成分 (3 m >= n (n - 1)) では 300 回、それ以外は 10 回とする。
//   また、どんな n 頂点のグラフのカットも floor(n^2 / 4) 本以下である (Turán の定理) ので、これでも抑える。
// - 未割り当ての集合 U は、64 頂点以下の成分ではビット列で持ち、64 頂点を超える成分でもビット列で持つ。クリークごとの残りの
//   頂点数 cr と節約の和 sav は、頂点を割り当てるたびにその頂点を含むクリークだけ更新する。残り頂点数が r のクリークを
//   1 頂点減らすと節約は g(r) - g(r - 1) = floor((r - 1) / 2) 減る。
// - 上界を優先度つきクリーク上界で強める。未割り当ての頂点 u の選び好み d_u = cnt0[u] - cnt1[u] を上界に取り込む。
//   残り頂点数が 2、3、4 の詰め合わせ (64 頂点以下の成分では 4 も含める) のうち、残っている頂点がすべて同じ側を
//   厳密に好むもの (A とする) だけを使う。好みが揃わない詰め合わせは寄与が 0 なので A から外し、各頂点の損 |d_u| を
//   u を含む A の詰め合わせの数 k_u で等分して分け合う (k_u 個の和が |d_u|)。これで足し合わせた上界は最大カットを
//   超えない。残り頂点数が 2 の詰め合わせでは、端点 x, y が同じ側を好むとき min(1, |d_x| / k_x, |d_y| / k_y) が
//   上界を強める分になる。残り頂点数が 3 では、3 頂点が同じ側を好むとき min(2, |d_x| / k_x, |d_y| / k_y, |d_z| / k_z) に
//   なる。残り頂点数が 4 では、4 頂点が同じ側を好むとき min(4, 1 + w_1, w_1 + w_2) (w_1 <= w_2 は |d| / k の
//   小さい 2 つ) になる。整数で扱うため L = lcm(1, ..., max k_u) を掛け、L で割って切り上げる (64 頂点以下の
//   成分で L が 2^20 を超えるときは L = 2^20 にし、重み floor(L / k_u) で代用する)。各詰め合わせを 1 度走査して A と
//   k_u を求め、残り 2 頂点と残り 3 頂点の寄与の和が足切りに届いていなければ残り 4 頂点の寄与を足す。
//   64 頂点以下の成分では、詰め合わせが 1 個以上 256 個以下で、頂点ごとの詰め合わせの数 kmax が 5 以下のときは
//   残り 3 頂点と残り 4 頂点の詰め合わせを使わない。Turán の上界と min を取る前の上界と best の差がしきい値以下の
//   ときだけ評価する。しきい値は、kmax > 5 では min(32, (詰め合わせの数 * kmax + 10) / 21)、kmax <= 5 では
//   max(1, 詰め合わせの数 / 8) とする。残り頂点数は、詰め合わせの数を 64 個ごとに区切ったビット列 m2、m3、m4 で持ち、
//   残り頂点数が変わるときにそのビットを更新する。詰め合わせが 256 個を超える成分ではこの上界を使わない。
//   65 頂点以上の成分では、詰め合わせが 1 個以上 64 個以下で L <= 2^20 のとき、残り頂点数が 2 か 3 の詰め合わせに
//   同じ A の絞り込みと 2 回の走査を使う。評価するのは、差が max(1, min(詰め合わせの数 / 4,
//   (詰め合わせの数 * kmax + 22) / 45)) 以下のときだけとする。
// - 支配の規則で枝を減らす。未割り当ての頂点 u について cnt0[u] - cnt1[u] >= deg_U(u) (deg_U は u の U 内の次数) なら、
//   u を側 1 に置く最適解がある。側 0 に置いた割り当てを反転すると、割り当てた頂点との辺で cnt0 - cnt1 得をし、U 内の辺で
//   高々 deg_U 損をするため。逆に cnt1[u] - cnt0[u] >= deg_U(u) なら u を側 0 に置く最適解がある。固定した頂点の隣だけを
//   次の候補にし、固定できる頂点が無くなるまで繰り返す (64 頂点以下の成分でも 65 頂点以上の成分でも行う)。
// - 最初の下界は、固定の種の乱数 (splitmix64) で作った割り当てから、1 頂点の反転でカットが増える限り反転し、少し乱して繰り返す
//   局所探索で求める。同じ入力なら答えも探索の順も同じになる。
// 最悪は 2^n の手数。木や二部グラフ (次数 1 の還元と二部性の判定で解ける形) は n が大きくても O(n + m) で解ける。密な一般のグラフの
// 目安は n <= 40 ほど。作業領域は、64 頂点以下の成分では隣接のビット列 n 語、U のビット列、クリークごとの残り頂点数と頂点ごとの
// クリークの一覧、頂点ごとの数の列。64 頂点を超える成分では、隣接のビット列が n * ceil(n / 64) 語、頂点ごとの数の列と候補の
// ビット列、クリークの詰め合わせ (頂点数が 512 以下の成分のときだけ作る) と頂点ごとのクリークの一覧、固定した頂点の列。
namespace max_cut_internal {
using u64= unsigned long long;
// 固定の種で 1 頂点反転の局所探索を行い、得られたカットの大きさの最大を返す。下界に使う。
inline int local_search(int n, const std::vector<std::vector<int>>& nbr) {
 constexpr int kRestarts= 8, kPerturb= 8;
 splitmix64_internal::SplitMix64 rng(0x243f6a8885a308d3ull);
 std::vector<char> side(n);
 int best= 0;
 for(int it= 0; it < kRestarts; ++it) {
  for(int i= 0; i < n; ++i) side[i]= char(rng.next() & 1);
  int cut= 0;
  for(int u= 0; u < n; ++u)
   if(side[u])
    for(int v: nbr[u])
     if(!side[v]) ++cut;
  auto optimize= [&]() {
   bool improved= true;
   while(improved) {
    improved= false;
    for(int v= 0; v < n; ++v) {
     int same= 0, diff= 0;
     for(int u: nbr[v]) (side[u] == side[v] ? same : diff)++;
     if(same > diff) side[v]^= 1, cut+= same - diff, improved= true;
    }
   }
  };
  optimize();
  if(cut > best) best= cut;
  for(int k= 0; k < kPerturb; ++k) {
   const int f= 1 + int(rng.next() % 3);
   for(int t= 0; t < f; ++t) {
    const int v= int(rng.next() % u64(n));
    int same= 0, diff= 0;
    for(int u: nbr[v]) (side[u] == side[v] ? same : diff)++;
    side[v]^= 1, cut+= same - diff;
   }
   optimize();
   if(cut > best) best= cut;
  }
 }
 return best;
}
// クリーク K_r の残りの辺 C(r, 2) 本のうち、またげる本数の上界 floor(r^2 / 4) との差。
inline int clique_saving(int r) { return r <= 1 ? 0 : ((r - 1) * (r - 1)) / 4; }
inline int saving_diff(int r) { return r <= 2 ? 0 : (r - 1) / 2; }
// 1 つの連結成分 (頂点 0..n-1、辺の隣接リスト nbr) の最大カットを求める。W は 1 行の語数で、1 なら 1 語の経路にし、0 なら実行時に決める。
template <int W>
class ComponentSolver {
 static constexpr int kClqLimit= 512;
 static constexpr int kClqMin= 5;
 const int n, w, m;
 std::vector<u64> adj;      // n 行 × w 語の隣接のビット列
 std::vector<int> order;    // 分枝の順 (次数の大きい順、同じなら番号の小さい順)
 std::vector<int> cnt0, cnt1, degU;
 std::vector<int> clq_off, clq_ids, cr;
 int sav0= 0;
 std::vector<u64> pmask;
 mutable std::vector<unsigned char> kc;
 u64 m2= 0, m3= 0;
 int invtab[65]= {};
 long long Lscale= 0;
 unsigned long long invL= 0;
 int prio_need= 0;
 std::vector<u64> ubits, candbuf;
 std::vector<int> fv, fs;
 int best;
 [[gnu::always_inline]] int nwords() const { return W == 1 ? 1 : w; }
 [[gnu::always_inline]] int turan_bound(int a0, int a1) const {
  const int lo= a0, hi= n - a1, mid= n >> 1;
  const int s= mid < lo ? lo : (mid > hi ? hi : mid);
  return s * (n - s);
 }
 // 辺素なクリークの詰め合わせを作る。頂点を次数の小さい順に見て、辺 (u, v) から残りの辺の上で次数が最小の頂点を選びながら
 // 極大クリークに広げ、K_5 以上のものだけを取る。残った辺からは辺素な三角形を貪欲に加える。
 void build_cliques(const std::vector<std::vector<int>>& nbr) {
  clq_off.assign(n + 1, 0);
  clq_ids.clear();
  cr.clear();
  sav0= 0;
  if(n > kClqLimit) return;
  std::vector<std::vector<int>> clq_of(n);
  std::vector<int> vorder, clq_size;
  vorder.resize(n);
  for(int i= 0; i < n; ++i) vorder[i]= i;
  std::sort(vorder.begin(), vorder.end(), [&](int a, int b) {
   const std::size_t da= nbr[a].size(), db= nbr[b].size();
   return da != db ? da < db : a < b;
  });
  std::vector<u64> avail= adj;
  auto avail_edge= [&](int a, int b) {
   return (avail[std::size_t(a) * w + (b >> 6)] >> (b & 63)) & 1;
  };
  auto remove_edge= [&](int a, int b) {
   avail[std::size_t(a) * w + (b >> 6)]&= ~(u64(1) << (b & 63));
   avail[std::size_t(b) * w + (a >> 6)]&= ~(u64(1) << (a & 63));
  };
  auto add_clique= [&](const std::vector<int>& members) {
   const int id= int(clq_size.size());
   clq_size.push_back(int(members.size()));
   for(int x: members) clq_of[x].push_back(id);
   for(std::size_t a= 0; a < members.size(); ++a)
    for(std::size_t b= a + 1; b < members.size(); ++b) remove_edge(members[a], members[b]);
  };
  std::vector<u64> cand(w);
  std::vector<int> members;
  for(int u: vorder)
   for(int v: vorder) {
    if(v <= u || !avail_edge(u, v)) continue;
    members.assign({u, v});
    for(int k= 0; k < nwords(); ++k) cand[k]= avail[std::size_t(u) * w + k] & avail[std::size_t(v) * w + k];
    for(int k= nwords(); k < w; ++k) cand[k]= 0;
    while(true) {
     int x= -1, bscore= 1 << 30;
     for(int k= 0; k < nwords(); ++k)
      for(u64 z= cand[k]; z; z&= z - 1) {
       const int c= (k << 6) + __builtin_ctzll(z);
       int deg= 0;
       for(int q= 0; q < nwords(); ++q) deg+= __builtin_popcountll(avail[std::size_t(c) * w + q]);
       if(deg < bscore || (deg == bscore && (x < 0 || c < x))) bscore= deg, x= c;
      }
     if(x < 0) break;
     members.push_back(x);
     for(int k= 0; k < nwords(); ++k) cand[k]&= avail[std::size_t(x) * w + k];
    }
    if(int(members.size()) >= kClqMin) add_clique(members);
   }
  // 残った辺から辺素な三角形を作り、K_3 のクリークとして加える。
  for(int u= 0; u < n; ++u)
   for(int v= u + 1; v < n; ++v) {
    if(!avail_edge(u, v)) continue;
    int x= -1;
    for(int k= 0; k < nwords(); ++k)
     if(u64 c= avail[std::size_t(u) * w + k] & avail[std::size_t(v) * w + k]) {
      x= (k << 6) + __builtin_ctzll(c);
      break;
     }
    if(x < 0) continue;
    members.assign({u, v, x});
    add_clique(members);
   }
  cr= clq_size;
  clq_off.assign(n + 1, 0);
  for(int i= 0; i < n; ++i) clq_off[i + 1]= clq_off[i] + int(clq_of[i].size());
  clq_ids.resize(clq_off[n]);
  for(int i= 0; i < n; ++i)
   for(int j= 0; j < int(clq_of[i].size()); ++j) clq_ids[clq_off[i] + j]= clq_of[i][j];
  for(const int sz: cr) sav0+= clique_saving(sz);
  m2= 0, m3= 0;
  Lscale= 0;
  kc.assign(n, 0);
  if(!cr.empty() && cr.size() <= 64) {
   pmask.assign(cr.size() * std::size_t(w), 0);
   for(int i= 0; i < n; ++i)
    for(int j= clq_off[i]; j < clq_off[i + 1]; ++j) {
     const int id= clq_ids[j];
     pmask[std::size_t(id) * w + (i >> 6)]|= u64(1) << (i & 63);
    }
   int kmax= 0;
   for(int i= 0; i < n; ++i) {
    const int k= clq_off[i + 1] - clq_off[i];
    if(k > kmax) kmax= k;
   }
   long long L= 1;
   for(int k= 1; k <= kmax; ++k) {
    long long a= L, b= k;
    while(b) { const long long t= a % b; a= b; b= t; }
    L= L / a * k;
    if(L > (1ll << 20)) { L= 0; break; }
   }
   if(L > 0 && kmax > 0) {
    Lscale= L;
    prio_need= (int(cr.size()) * kmax + 22) / 45;
    if(prio_need < 1) prio_need= 1;
    const int cap= int(cr.size()) / 4;
    if(cap > 0 && prio_need > cap) prio_need= cap;
    for(int k= 1; k <= kmax; ++k) invtab[k]= int(Lscale / k);
    invL= (1ull << 40) / (unsigned long long)Lscale;
   }
  }
 }
 [[gnu::always_inline]] int remove_clique(int x) {
  int ds= 0;
  if(Lscale) {
   for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
    const int id= clq_ids[j];
    const int r= cr[id];
    ds+= saving_diff(r);
    cr[id]= r - 1;
    const u64 bit= u64(1) << (id & 63);
    m2= (m2 & ~bit) | ((u64)(r == 3) << (id & 63));
    m3= (m3 & ~bit) | ((u64)(r == 4) << (id & 63));
   }
  } else {
   for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
    const int id= clq_ids[j];
    const int r= cr[id];
    ds+= saving_diff(r);
    cr[id]= r - 1;
   }
  }
  return ds;
 }
 [[gnu::always_inline]] void restore_clique(int x) {
  if(Lscale) {
   for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
    const int id= clq_ids[j];
    const int r= cr[id];
    cr[id]= r + 1;
    const u64 bit= u64(1) << (id & 63);
    m2= (m2 & ~bit) | ((u64)(r == 1) << (id & 63));
    m3= (m3 & ~bit) | ((u64)(r == 2) << (id & 63));
   }
  } else {
   for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) ++cr[clq_ids[j]];
  }
 }
 // 残り頂点数が 2 か 3 の詰め合わせのうち、残っている頂点がすべて同じ側を厳密に好むもの (A) だけを使い、
 // 各頂点の損 |d_u| を u を含む A の詰め合わせの数 k_u で等分して足す。A と k_u を求める走査と寄与を足す走査の 2 回に分ける。
 [[gnu::always_inline]] int refined_extra(int need) const {
  if(Lscale == 0) return 0;
  const int L= int(Lscale);
  const int* c0= cnt0.data();
  const int* c1= cnt1.data();
  unsigned char* kcv= kc.data();
  const u64* pm= pmask.data();
  unsigned short vx[64], vy[64], vz[64];
  unsigned short sa1[64], sa2[64], sa3[64];
  int acc= 0;
  if(w == 2) {
   const u64 u0= ubits[0], u1= ubits[1];
   u64 q2= 0, q3= 0;
   for(u64 z= m2; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    const u64 r0= pm[std::size_t(id) * 2] & u0;
    const u64 r1= pm[std::size_t(id) * 2 + 1] & u1;
    const int x= r0 ? __builtin_ctzll(r0) : 64 + __builtin_ctzll(r1);
    const u64 r0b= r0 & (r0 - 1);
    const int y= r0b ? __builtin_ctzll(r0b) : 64 + __builtin_ctzll(r0 ? r1 : (r1 & (r1 - 1)));
    const int d1= c0[x] - c1[x], d2= c0[y] - c1[y];
    const int ok= (d1 != 0) & (d2 != 0) & ((d1 ^ d2) >= 0);
    kcv[x]+= ok;
    kcv[y]+= ok;
    q2|= (u64)ok << id;
    vx[id]= (unsigned short)x;
    vy[id]= (unsigned short)y;
    sa1[id]= (unsigned short)(d1 < 0 ? -d1 : d1);
    sa2[id]= (unsigned short)(d2 < 0 ? -d2 : d2);
   }
   for(u64 z= m3; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    const u64 r0= pm[std::size_t(id) * 2] & u0;
    const u64 r1= pm[std::size_t(id) * 2 + 1] & u1;
    int vs[3], vc= 0;
    for(u64 q= r0; q; q&= q - 1) vs[vc++]= __builtin_ctzll(q);
    for(u64 q= r1; q; q&= q - 1) vs[vc++]= 64 + __builtin_ctzll(q);
    const int x= vs[0], y= vs[1], wv= vs[2];
    const int d1= c0[x] - c1[x], d2= c0[y] - c1[y], d3= c0[wv] - c1[wv];
    const int ok= (d1 != 0) & (d2 != 0) & (d3 != 0) & ((d1 ^ d2) >= 0) & ((d1 ^ d3) >= 0);
    kcv[x]+= ok;
    kcv[y]+= ok;
    kcv[wv]+= ok;
    q3|= (u64)ok << id;
    vx[id]= (unsigned short)x;
    vy[id]= (unsigned short)y;
    vz[id]= (unsigned short)wv;
    sa1[id]= (unsigned short)(d1 < 0 ? -d1 : d1);
    sa2[id]= (unsigned short)(d2 < 0 ? -d2 : d2);
    sa3[id]= (unsigned short)(d3 < 0 ? -d3 : d3);
   }
   for(u64 z= q2; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    int e= sa1[id] * invtab[kcv[vx[id]]];
    const int e2= sa2[id] * invtab[kcv[vy[id]]];
    if(e2 < e) e= e2;
    if(e > L) e= L;
    acc+= e;
   }
   if(acc <= (need - 1) * L) {
    const int cap3= 2 * L;
    for(u64 z= q3; z; z&= z - 1) {
     const int id= __builtin_ctzll(z);
     int e= sa1[id] * invtab[kcv[vx[id]]];
     const int ex2= sa2[id] * invtab[kcv[vy[id]]];
     if(ex2 < e) e= ex2;
     const int ex3= sa3[id] * invtab[kcv[vz[id]]];
     if(ex3 < e) e= ex3;
     if(e > cap3) e= cap3;
     acc+= e;
    }
    for(u64 z= q2; z; z&= z - 1) {
     const int id= __builtin_ctzll(z);
     kcv[vx[id]]= 0;
     kcv[vy[id]]= 0;
    }
    for(u64 z= q3; z; z&= z - 1) {
     const int id= __builtin_ctzll(z);
     kcv[vx[id]]= 0;
     kcv[vy[id]]= 0;
     kcv[vz[id]]= 0;
    }
    if(acc <= 0) return 0;
    return int(((unsigned long long)(acc + L - 1) * invL) >> 40);
   }
   for(u64 z= q2; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    kcv[vx[id]]= 0;
    kcv[vy[id]]= 0;
   }
   for(u64 z= q3; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    kcv[vx[id]]= 0;
    kcv[vy[id]]= 0;
    kcv[vz[id]]= 0;
   }
   return need;
  }
  {
   u64 q2= 0, q3= 0;
   for(u64 z= m2; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    int vs[2], vc= 0;
    for(int k= 0; k < w; ++k)
     for(u64 q= pm[std::size_t(id) * w + k] & ubits[k]; q; q&= q - 1) vs[vc++]= (k << 6) + __builtin_ctzll(q);
    const int x= vs[0], y= vs[1];
    const int d1= c0[x] - c1[x], d2= c0[y] - c1[y];
    const int ok= (d1 != 0) & (d2 != 0) & ((d1 ^ d2) >= 0);
    kcv[x]+= ok;
    kcv[y]+= ok;
    q2|= (u64)ok << id;
    vx[id]= (unsigned short)x;
    vy[id]= (unsigned short)y;
    sa1[id]= (unsigned short)(d1 < 0 ? -d1 : d1);
    sa2[id]= (unsigned short)(d2 < 0 ? -d2 : d2);
   }
   for(u64 z= m3; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    int vs[3], vc= 0;
    for(int k= 0; k < w; ++k)
     for(u64 q= pm[std::size_t(id) * w + k] & ubits[k]; q; q&= q - 1) vs[vc++]= (k << 6) + __builtin_ctzll(q);
    const int x= vs[0], y= vs[1], wv= vs[2];
    const int d1= c0[x] - c1[x], d2= c0[y] - c1[y], d3= c0[wv] - c1[wv];
    const int ok= (d1 != 0) & (d2 != 0) & (d3 != 0) & ((d1 ^ d2) >= 0) & ((d1 ^ d3) >= 0);
    kcv[x]+= ok;
    kcv[y]+= ok;
    kcv[wv]+= ok;
    q3|= (u64)ok << id;
    vx[id]= (unsigned short)x;
    vy[id]= (unsigned short)y;
    vz[id]= (unsigned short)wv;
    sa1[id]= (unsigned short)(d1 < 0 ? -d1 : d1);
    sa2[id]= (unsigned short)(d2 < 0 ? -d2 : d2);
    sa3[id]= (unsigned short)(d3 < 0 ? -d3 : d3);
   }
   for(u64 z= q2; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    int e= sa1[id] * invtab[kcv[vx[id]]];
    const int e2= sa2[id] * invtab[kcv[vy[id]]];
    if(e2 < e) e= e2;
    if(e > L) e= L;
    acc+= e;
   }
   if(acc > (need - 1) * L) {
    for(u64 z= q2; z; z&= z - 1) {
     const int id= __builtin_ctzll(z);
     kcv[vx[id]]= 0;
     kcv[vy[id]]= 0;
    }
    for(u64 z= q3; z; z&= z - 1) {
     const int id= __builtin_ctzll(z);
     kcv[vx[id]]= 0;
     kcv[vy[id]]= 0;
     kcv[vz[id]]= 0;
    }
    return need;
   }
   const int cap3= 2 * L;
   for(u64 z= q3; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    int e= sa1[id] * invtab[kcv[vx[id]]];
    const int ex2= sa2[id] * invtab[kcv[vy[id]]];
    if(ex2 < e) e= ex2;
    const int ex3= sa3[id] * invtab[kcv[vz[id]]];
    if(ex3 < e) e= ex3;
    if(e > cap3) e= cap3;
    acc+= e;
   }
   for(u64 z= q2; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    kcv[vx[id]]= 0;
    kcv[vy[id]]= 0;
   }
   for(u64 z= q3; z; z&= z - 1) {
    const int id= __builtin_ctzll(z);
    kcv[vx[id]]= 0;
    kcv[vy[id]]= 0;
    kcv[vz[id]]= 0;
   }
   if(acc <= 0) return 0;
   return int(((unsigned long long)(acc + L - 1) * invL) >> 40);
  }
 }
 // 深さ d の節。cur は割り当てた頂点の間のカット、S は未割り当ての頂点ごとの max(cnt0, cnt1) の和、
 // EU は未割り当てどうしの辺の数。支配の規則で固定できる頂点をまとめて割り当てる。
 void dfs_impl(int d, int cur, int S, int EU, int a0, int a1, int sav) {
  int ub= cur + S + EU - sav;
  const int tb= turan_bound(a0, a1);
  if(tb < ub) ub= tb;
  if(ub <= best) return;
  {
   const int need= cur + S + EU - sav - best;
   if(Lscale && need <= prio_need) {
    if(refined_extra(need) >= need) return;
   }
  }
  if(EU == 0) {
   if(cur + S > best) best= cur + S;
   return;
  }
  const int ww= nwords();
  const std::size_t sp0= fv.size();
  for(;;) {
   int xi= -1;
   for(int k= 0; k < ww; ++k)
    if(candbuf[k]) {
     xi= (k << 6) + __builtin_ctzll(candbuf[k]);
     candbuf[k]&= candbuf[k] - 1;
     break;
    }
   if(xi < 0) break;
   const int x= xi;
   const int diff= cnt0[x] - cnt1[x];
   int s;
   if(diff >= degU[x]) s= 1;
   else if(-diff >= degU[x]) s= 0;
   else continue;
   const u64* av= adj.data() + std::size_t(x) * w;
   const int du= degU[x];
   cur+= s == 0 ? cnt1[x] : cnt0[x];
   S-= cnt0[x] > cnt1[x] ? cnt0[x] : cnt1[x];
   EU-= du;
   if(s == 0) ++a0;
   else ++a1;
   ubits[x >> 6]&= ~(u64(1) << (x & 63));
   int* cs= s == 0 ? cnt0.data() : cnt1.data();
   const int* other= s == 0 ? cnt1.data() : cnt0.data();
   int deltaS= 0;
   for(int k= 0; k < ww; ++k)
    for(u64 z= av[k] & ubits[k]; z; z&= z - 1) {
     const int u= (k << 6) + __builtin_ctzll(z);
     deltaS+= cs[u] >= other[u];
     ++cs[u];
     --degU[u];
     const int dd= cs[u] - other[u];
     const int duu= degU[u];
     if(dd >= duu || -dd >= duu) candbuf[u >> 6]|= u64(1) << (u & 63);
    }
   S+= deltaS;
   sav-= remove_clique(x);
   fv.push_back(x), fs.push_back(s);
   int u2= cur + S + EU - sav;
   const int t2= turan_bound(a0, a1);
   if(t2 < u2) u2= t2;
   if(u2 <= best) goto cleanup;
   {
    const int need= cur + S + EU - sav - best;
    if(Lscale && need <= prio_need) {
     if(refined_extra(need) >= need) goto cleanup;
    }
   }
   if(EU == 0) {
    if(cur + S > best) best= cur + S;
    goto cleanup;
   }
  }
  {
   int dd= d;
   while(dd < n && !((ubits[order[dd] >> 6] >> (order[dd] & 63)) & 1)) ++dd;
   if(dd < n) {
    const int v= order[dd];
    ubits[v >> 6]&= ~(u64(1) << (v & 63));
    const u64* av= adj.data() + std::size_t(v) * w;
    const int bd= degU[v];
    const int mx= cnt0[v] > cnt1[v] ? cnt0[v] : cnt1[v];
    const int baseS= S - mx;
    const int baseEU= EU - bd;
    const int first= cnt1[v] >= cnt0[v] ? 0 : 1;
    const int dsav= remove_clique(v);
    for(int it= 0; it < 2; ++it) {
     const int s= it == 0 ? first : 1 - first;
     int* cs= s == 0 ? cnt0.data() : cnt1.data();
     const int* other= s == 0 ? cnt1.data() : cnt0.data();
     int deltaS= 0;
     for(int k= 0; k < ww; ++k)
      for(u64 z= av[k] & ubits[k]; z; z&= z - 1) {
       const int u= (k << 6) + __builtin_ctzll(z);
       deltaS+= cs[u] >= other[u];
       ++cs[u];
       --degU[u];
       const int dd2= cs[u] - other[u];
       const int duu= degU[u];
       if(dd2 >= duu || -dd2 >= duu) candbuf[u >> 6]|= u64(1) << (u & 63);
      }
     dfs(dd + 1, cur + (s == 0 ? cnt1[v] : cnt0[v]), baseS + deltaS, baseEU, a0 + (s == 0), a1 + (s == 1), sav - dsav);
     for(int k= 0; k < ww; ++k)
      for(u64 z= av[k] & ubits[k]; z; z&= z - 1) {
       const int u= (k << 6) + __builtin_ctzll(z);
       --cs[u];
       ++degU[u];
      }
    }
    ubits[v >> 6]|= u64(1) << (v & 63);
    restore_clique(v);
   }
  }
cleanup:
  for(int k= 0; k < ww; ++k) candbuf[k]= 0;
  while(fv.size() > sp0) {
   const int x= fv.back();
   fv.pop_back();
   const int s= fs.back();
   fs.pop_back();
   restore_clique(x);
   const u64* av= adj.data() + std::size_t(x) * w;
   int* cs= s == 0 ? cnt0.data() : cnt1.data();
   for(int k= 0; k < ww; ++k)
    for(u64 z= av[k] & ubits[k]; z; z&= z - 1) {
     const int u= (k << 6) + __builtin_ctzll(z);
     --cs[u];
     ++degU[u];
    }
   ubits[x >> 6]|= u64(1) << (x & 63);
  }
 }
 void dfs(int d, int cur, int S, int EU, int a0, int a1, int sav) {
  dfs_impl(d, cur, S, EU, a0, a1, sav);
  const int ww= nwords();
  for(int k= 0; k < ww; ++k) candbuf[k]= 0;
 }
public:
 ComponentSolver(int n_, const std::vector<std::vector<int>>& nbr)
     : n(n_), w(W == 1 ? 1 : (n_ + 63) >> 6), m([&] {
        int s= 0;
        for(auto& a: nbr) s+= int(a.size());
        return s / 2;
       }()),
       adj(std::size_t(n_) * w), order(n), cnt0(n), cnt1(n), degU(n) {
  for(int u= 0; u < n; ++u) {
   for(int v: nbr[u]) adj[std::size_t(u) * w + (v >> 6)]|= u64(1) << (v & 63);
   degU[u]= int(nbr[u].size());
  }
  for(int i= 0; i < n; ++i) order[i]= i;
  std::sort(order.begin(), order.end(), [&](int a, int b) {
   const std::size_t da= nbr[a].size(), db= nbr[b].size();
   return da != db ? da > db : a < b;
  });
  ubits.assign(w, 0);
  candbuf.assign(w, 0);
  build_cliques(nbr);
 }
 int run(int lb) {
  best= lb;
  const int ww= nwords();
  for(int i= 0; i < n; ++i) ubits[i >> 6]|= u64(1) << (i & 63);
  const int v0= order[0];
  ubits[v0 >> 6]&= ~(u64(1) << (v0 & 63));
  const u64* av= adj.data() + std::size_t(v0) * w;
  int deg0= 0;
  for(int k= 0; k < ww; ++k)
   for(u64 z= av[k] & ubits[k]; z; z&= z - 1) {
    const int u= (k << 6) + __builtin_ctzll(z);
    ++deg0;
    ++cnt0[u];
    --degU[u];
    const int dd= cnt0[u] - cnt1[u];
    const int duu= degU[u];
    if(dd >= duu || -dd >= duu) candbuf[u >> 6]|= u64(1) << (u & 63);
   }
  const int sav= sav0 - remove_clique(v0);
  dfs(1, 0, deg0, m - deg0, 1, 0, sav);
  return best;
 }
};
// 64 頂点以下の連結成分の最大カットを求める。U をビット列で持ち、支配の規則で固定できる頂点をまとめて割り当てる。
class FastSolver {
 static constexpr int kClqLimit= 512;
 static constexpr int kClqMin= 5;
 const int n, m;
 std::vector<u64> adj;
 std::vector<int> order;
 std::vector<int> clq_off, clq_ids;
 std::vector<int> cr;
 std::vector<u64> pmask;
 static constexpr int kClqWords= 4;
 int cw= 1;
 int invtab[257]= {};
 u64 m2= 0, m3= 0, m4= 0;
 u64 m2x[kClqWords - 1]= {}, m3x[kClqWords - 1]= {}, m4x[kClqWords - 1]= {};
 bool use_m3= true;
 int prio_need= 0;
 long long Lscale= 0;
 unsigned long long invL= 0;
 std::vector<int> degU;
 std::vector<signed char> dv;
 std::vector<int> deg0;
 int best;
 [[gnu::always_inline]] int turan_bound(int a0, int a1) const {
  const int lo= a0, hi= n - a1, mid= n >> 1;
  const int s= mid < lo ? lo : (mid > hi ? hi : mid);
  return s * (n - s);
 }
 // 辺素なクリークの詰め合わせを、深さに重みを置いた節約の和が増えるよう作り直す。
 void build_cliques(const std::vector<std::vector<int>>& nbr) {
  std::vector<std::vector<int>> clq_of(n);
  if(n > kClqLimit) {
   cr.clear();
   prio_need= 0;
   clq_off.assign(n + 1, 0);
   clq_ids.clear();
   return;
  }
  std::vector<int> pos(n);
  for(int i= 0; i < n; ++i) pos[order[i]]= i;
  int wgt[70]= {};
  int wpre[72]= {};
  for(int d= 0; d <= n; ++d) wgt[d]= (d >= n / 2 - 3 && d <= n - 8) ? 1 : 0;
  for(int d= 0; d <= n; ++d) wpre[d + 1]= wpre[d] + wgt[d];
  std::vector<u64> avail(n);
  std::vector<std::vector<int>> best_pieces;
  auto piece_value= [&](const int* vs, int k) -> long long {
   int ps[64];
   for(int i= 0; i < k; ++i) ps[i]= pos[vs[i]];
   for(int i= 1; i < k; ++i) {
    const int v= ps[i];
    int j= i;
    while(j > 0 && ps[j - 1] > v) { ps[j]= ps[j - 1]; --j; }
    ps[j]= v;
   }
   long long val= 0;
   int prev= -1;
   for(int j= 0; j < k; ++j) {
    const int r= k - j;
    val+= (long long)clique_saving(r) * (wpre[ps[j] + 1] - wpre[prev + 1]);
    prev= ps[j];
   }
   return val;
  };
  auto run_pack= [&](const std::vector<int>& vorder, bool record) -> long long {
   int deg[64];
   for(int i= 0; i < n; ++i) {
    avail[i]= adj[i];
    deg[i]= __builtin_popcountll(adj[i]);
   }
   if(record) best_pieces.clear();
   long long F= 0;
   auto remove_edge= [&](int a, int b) {
    avail[a]&= ~(u64(1) << b);
    avail[b]&= ~(u64(1) << a);
    --deg[a];
    --deg[b];
   };
   int members[64];
   auto add_piece= [&](int k) {
    F+= piece_value(members, k);
    if(record) best_pieces.emplace_back(members, members + k);
    for(int a= 0; a < k; ++a)
     for(int b= a + 1; b < k; ++b) remove_edge(members[a], members[b]);
   };
   for(int u: vorder)
    for(int v: vorder) {
     if(v <= u || !((avail[u] >> v) & 1)) continue;
     int k= 2;
     members[0]= u, members[1]= v;
     u64 cand= avail[u] & avail[v];
     while(cand) {
      int x= -1, bscore= 1 << 30;
      for(u64 z= cand; z; z&= z - 1) {
       const int c= __builtin_ctzll(z);
       const int dc= deg[c];
       if(dc < bscore) bscore= dc, x= c;
      }
      members[k++]= x;
      cand&= avail[x];
     }
     if(k >= kClqMin) add_piece(k);
    }
   for(int u= 0; u < n; ++u)
    for(int v= u + 1; v < n; ++v) {
     if(!((avail[u] >> v) & 1)) continue;
     const u64 c= avail[u] & avail[v];
     if(!c) continue;
     members[0]= u, members[1]= v, members[2]= __builtin_ctzll(c);
     add_piece(3);
    }
   return F;
  };
  std::vector<int> vorder(n);
  for(int i= 0; i < n; ++i) vorder[i]= i;
  std::sort(vorder.begin(), vorder.end(), [&](int a, int b) {
   const std::size_t da= nbr[a].size(), db= nbr[b].size();
   return da != db ? da < db : a < b;
  });
  long long bestF= run_pack(vorder, true);
  const bool do_ls= n >= 20 && n <= 64 && (long long)m * 5 >= (long long)n * (n - 1);
  if(do_ls) {
   splitmix64_internal::SplitMix64 rng(0x9e3779b97f4a7c15ull);
   const int kRounds= (long long)m * 3 >= (long long)n * (n - 1) ? 300 : 10;
   for(int it= 0; it < kRounds; ++it) {
    const int i= int(rng.next() % u64(n)), j= int(rng.next() % u64(n));
    if(i == j) continue;
    std::swap(vorder[i], vorder[j]);
    const long long f= run_pack(vorder, false);
    if(f > bestF) { bestF= f; run_pack(vorder, true); }
    else std::swap(vorder[i], vorder[j]);
   }
  }
  std::vector<int> clq_size;
  for(const auto& members: best_pieces) {
   const int id= int(clq_size.size());
   clq_size.push_back(int(members.size()));
   for(int x: members) clq_of[x].push_back(id);
  }
  cr= clq_size;
  clq_off.assign(n + 1, 0);
  for(int i= 0; i < n; ++i) clq_off[i + 1]= clq_off[i] + int(clq_of[i].size());
  clq_ids.resize(clq_off[n]);
  for(int i= 0; i < n; ++i)
   for(int j= 0; j < int(clq_of[i].size()); ++j) clq_ids[clq_off[i] + j]= clq_of[i][j];
  pmask.assign(cr.size(), 0);
  for(int i= 0; i < n; ++i)
   for(int j= clq_off[i]; j < clq_off[i + 1]; ++j) pmask[clq_ids[j]]|= u64(1) << i;
  m2= 0, m3= 0, m4= 0;
  for(int w= 0; w < kClqWords - 1; ++w) m2x[w]= 0, m3x[w]= 0, m4x[w]= 0;
  cw= std::max(1, (int(cr.size()) + 63) >> 6);
  Lscale= 0;
  if(!cr.empty() && cw <= kClqWords) {
   int kmax= 0;
   for(int i= 0; i < n; ++i) {
    const int k= clq_off[i + 1] - clq_off[i];
    if(k > kmax) kmax= k;
   }
   long long L= 1;
   for(int k= 1; k <= kmax; ++k) {
    long long a= L, b= k;
    while(b) { const long long t= a % b; a= b; b= t; }
    L= L / a * k;
    if(L > (1ll << 20)) { L= 0; break; }
   }
   if(L == 0) L= 1 << 20;
   Lscale= L;
   use_m3= kmax > 5;
   if(use_m3) {
    prio_need= (int(cr.size()) * kmax + 10) / 21;
    if(prio_need > 32) prio_need= 32;
   } else prio_need= std::max(1, int(cr.size()) / 8);
   if(kmax > 0) {
    for(int k= 1; k <= kmax; ++k) invtab[k]= int(Lscale / k);
    invL= (1ull << 40) / (unsigned long long)Lscale;
   } else Lscale= 0;
  }
 }
 [[gnu::always_inline]] int refined_scalar(u64 U, int need) const {
  if(Lscale == 0) return 0;
  const int L= int(Lscale);
  unsigned char kc[64]= {};
  unsigned char vx[64], vy[64], vz[64];
  unsigned char sa1[64], sa2[64], sa3[64];
  u64 q2= 0, q3= 0, q4= 0;
  for(u64 z= m2; z; z&= z - 1) {
   const int id= __builtin_ctzll(z);
   u64 rem= pmask[id] & U;
   const int x= __builtin_ctzll(rem);
   rem&= rem - 1;
   const int y= __builtin_ctzll(rem);
   const int d1= dv[x], d2= dv[y];
   const int ok= (d1 != 0) & (d2 != 0) & ((d1 ^ d2) >= 0);
   kc[x]+= ok;
   kc[y]+= ok;
   q2|= (u64)ok << id;
   vx[id]= (unsigned char)x;
   vy[id]= (unsigned char)y;
   sa1[id]= d1 < 0 ? -d1 : d1;
   sa2[id]= d2 < 0 ? -d2 : d2;
  }
  for(u64 z= use_m3 ? m3 : u64(0); z; z&= z - 1) {
   const int id= __builtin_ctzll(z);
   u64 rem= pmask[id] & U;
   const int x= __builtin_ctzll(rem);
   rem&= rem - 1;
   const int y= __builtin_ctzll(rem);
   rem&= rem - 1;
   const int w= __builtin_ctzll(rem);
   const int d1= dv[x], d2= dv[y], d3= dv[w];
   const int ok= (d1 != 0) & (d2 != 0) & (d3 != 0) & ((d1 ^ d2) >= 0) & ((d1 ^ d3) >= 0);
   kc[x]+= ok;
   kc[y]+= ok;
   kc[w]+= ok;
   q3|= (u64)ok << id;
   vx[id]= (unsigned char)x;
   vy[id]= (unsigned char)y;
   vz[id]= (unsigned char)w;
   sa1[id]= d1 < 0 ? -d1 : d1;
   sa2[id]= d2 < 0 ? -d2 : d2;
   sa3[id]= d3 < 0 ? -d3 : d3;
  }
  for(u64 z= use_m3 ? m4 : u64(0); z; z&= z - 1) {
   const int id= __builtin_ctzll(z);
   u64 rem= pmask[id] & U;
   const int x= __builtin_ctzll(rem); rem&= rem - 1;
   const int y= __builtin_ctzll(rem); rem&= rem - 1;
   const int z2= __builtin_ctzll(rem); rem&= rem - 1;
   const int w4= __builtin_ctzll(rem);
   const int d1= dv[x], d2= dv[y], d3= dv[z2], d4= dv[w4];
   const int ok= (d1 != 0) & (d2 != 0) & (d3 != 0) & (d4 != 0) & ((d1 ^ d2) >= 0) & ((d1 ^ d3) >= 0) & ((d1 ^ d4) >= 0);
   kc[x]+= ok;
   kc[y]+= ok;
   kc[z2]+= ok;
   kc[w4]+= ok;
   q4|= (u64)ok << id;
  }
  int acc= 0;
  for(u64 z= q2; z; z&= z - 1) {
   const int id= __builtin_ctzll(z);
   int e= sa1[id] * invtab[kc[vx[id]]];
   const int e2= sa2[id] * invtab[kc[vy[id]]];
   if(e2 < e) e= e2;
   if(e > L) e= L;
   acc+= e;
  }
  if(acc > (need - 1) * L) return need;
  const int cap3= 2 * L;
  for(u64 z= q3; z; z&= z - 1) {
   const int id= __builtin_ctzll(z);
   int e= sa1[id] * invtab[kc[vx[id]]];
   const int ex2= sa2[id] * invtab[kc[vy[id]]];
   if(ex2 < e) e= ex2;
   const int ex3= sa3[id] * invtab[kc[vz[id]]];
   if(ex3 < e) e= ex3;
   if(e > cap3) e= cap3;
   acc+= e;
  }
  if(acc > (need - 1) * L) return need;
  const int cap4= 4 * L;
  for(u64 z= q4; z; z&= z - 1) {
   const int id= __builtin_ctzll(z);
   u64 rem= pmask[id] & U;
   const int x= __builtin_ctzll(rem); rem&= rem - 1;
   const int y= __builtin_ctzll(rem); rem&= rem - 1;
   const int z2= __builtin_ctzll(rem); rem&= rem - 1;
   const int w4= __builtin_ctzll(rem);
   const int d1= dv[x], d2= dv[y], d3= dv[z2], d4= dv[w4];
   int w0= (d1 < 0 ? -d1 : d1) * invtab[kc[x]];
   int w1= (d2 < 0 ? -d2 : d2) * invtab[kc[y]];
   int w2= (d3 < 0 ? -d3 : d3) * invtab[kc[z2]];
   int w3= (d4 < 0 ? -d4 : d4) * invtab[kc[w4]];
   if(w0 > w1) { const int t= w0; w0= w1; w1= t; }
   if(w2 > w3) { const int t= w2; w2= w3; w3= t; }
   if(w0 > w2) { const int t= w0; w0= w2; w2= t; }
   if(w1 > w3) { const int t= w1; w1= w3; w3= t; }
   if(w1 > w2) { const int t= w1; w1= w2; w2= t; }
   int e= L + w0;
   const int e2= w0 + w1;
   if(e2 < e) e= e2;
   if(e > cap4) e= cap4;
   acc+= e;
  }
  if(acc <= 0) return 0;
  return int(((unsigned long long)(acc + L - 1) * invL) >> 40);
 }
 template <int CW>
 [[gnu::noinline]] int refined_multi_t(u64 U, int need) const {
  if(Lscale == 0) return 0;
  const int L= int(Lscale);
  u64 m2a[CW], m3a[CW], m4a[CW];
  m2a[0]= m2, m3a[0]= m3, m4a[0]= m4;
  for(int j= 1; j < CW; ++j) m2a[j]= m2x[j - 1], m3a[j]= m3x[j - 1], m4a[j]= m4x[j - 1];
  unsigned char kc[64]= {};
  unsigned char vx[64 * CW], vy[64 * CW], vz[64 * CW];
  unsigned char sa1[64 * CW], sa2[64 * CW], sa3[64 * CW];
  u64 q2[CW]= {}, q3[CW]= {}, q4[CW]= {};
  for(int wd= 0; wd < CW; ++wd)
   for(u64 z= m2a[wd]; z; z&= z - 1) {
    const int id= (wd << 6) + __builtin_ctzll(z);
    u64 rem= pmask[id] & U;
    const int x= __builtin_ctzll(rem);
    rem&= rem - 1;
    const int y= __builtin_ctzll(rem);
    const int d1= dv[x], d2= dv[y];
    const int ok= (d1 != 0) & (d2 != 0) & ((d1 ^ d2) >= 0);
    kc[x]+= ok;
    kc[y]+= ok;
    q2[wd]|= (u64)ok << (id & 63);
    vx[id]= (unsigned char)x;
    vy[id]= (unsigned char)y;
    sa1[id]= d1 < 0 ? -d1 : d1;
    sa2[id]= d2 < 0 ? -d2 : d2;
   }
  for(int wd= 0; wd < CW; ++wd)
   for(u64 z= use_m3 ? m3a[wd] : u64(0); z; z&= z - 1) {
    const int id= (wd << 6) + __builtin_ctzll(z);
    u64 rem= pmask[id] & U;
    const int x= __builtin_ctzll(rem);
    rem&= rem - 1;
    const int y= __builtin_ctzll(rem);
    rem&= rem - 1;
    const int w= __builtin_ctzll(rem);
    const int d1= dv[x], d2= dv[y], d3= dv[w];
    const int ok= (d1 != 0) & (d2 != 0) & (d3 != 0) & ((d1 ^ d2) >= 0) & ((d1 ^ d3) >= 0);
    kc[x]+= ok;
    kc[y]+= ok;
    kc[w]+= ok;
    q3[wd]|= (u64)ok << (id & 63);
    vx[id]= (unsigned char)x;
    vy[id]= (unsigned char)y;
    vz[id]= (unsigned char)w;
    sa1[id]= d1 < 0 ? -d1 : d1;
    sa2[id]= d2 < 0 ? -d2 : d2;
    sa3[id]= d3 < 0 ? -d3 : d3;
   }
  for(int wd= 0; wd < CW; ++wd)
   for(u64 z= use_m3 ? m4a[wd] : u64(0); z; z&= z - 1) {
    const int id= (wd << 6) + __builtin_ctzll(z);
    u64 rem= pmask[id] & U;
    const int x= __builtin_ctzll(rem); rem&= rem - 1;
    const int y= __builtin_ctzll(rem); rem&= rem - 1;
    const int z2= __builtin_ctzll(rem); rem&= rem - 1;
    const int w4= __builtin_ctzll(rem);
    const int d1= dv[x], d2= dv[y], d3= dv[z2], d4= dv[w4];
    const int ok= (d1 != 0) & (d2 != 0) & (d3 != 0) & (d4 != 0) & ((d1 ^ d2) >= 0) & ((d1 ^ d3) >= 0) & ((d1 ^ d4) >= 0);
    kc[x]+= ok;
    kc[y]+= ok;
    kc[z2]+= ok;
    kc[w4]+= ok;
    q4[wd]|= (u64)ok << (id & 63);
   }
  int acc= 0;
  for(int wd= 0; wd < CW; ++wd)
   for(u64 z= q2[wd]; z; z&= z - 1) {
    const int id= (wd << 6) + __builtin_ctzll(z);
    int e= sa1[id] * invtab[kc[vx[id]]];
    const int e2= sa2[id] * invtab[kc[vy[id]]];
    if(e2 < e) e= e2;
    if(e > L) e= L;
    acc+= e;
   }
  if(acc > (need - 1) * L) return need;
  const int cap3= 2 * L;
  for(int wd= 0; wd < CW; ++wd)
   for(u64 z= q3[wd]; z; z&= z - 1) {
    const int id= (wd << 6) + __builtin_ctzll(z);
    int e= sa1[id] * invtab[kc[vx[id]]];
    const int ex2= sa2[id] * invtab[kc[vy[id]]];
    if(ex2 < e) e= ex2;
    const int ex3= sa3[id] * invtab[kc[vz[id]]];
    if(ex3 < e) e= ex3;
    if(e > cap3) e= cap3;
    acc+= e;
   }
  if(acc > (need - 1) * L) return need;
  const int cap4= 4 * L;
  for(int wd= 0; wd < CW; ++wd)
   for(u64 z= q4[wd]; z; z&= z - 1) {
    const int id= (wd << 6) + __builtin_ctzll(z);
    u64 rem= pmask[id] & U;
    const int x= __builtin_ctzll(rem); rem&= rem - 1;
    const int y= __builtin_ctzll(rem); rem&= rem - 1;
    const int z2= __builtin_ctzll(rem); rem&= rem - 1;
    const int w4= __builtin_ctzll(rem);
    const int d1= dv[x], d2= dv[y], d3= dv[z2], d4= dv[w4];
    int w0= (d1 < 0 ? -d1 : d1) * invtab[kc[x]];
    int w1= (d2 < 0 ? -d2 : d2) * invtab[kc[y]];
    int w2= (d3 < 0 ? -d3 : d3) * invtab[kc[z2]];
    int w3= (d4 < 0 ? -d4 : d4) * invtab[kc[w4]];
    if(w0 > w1) { const int t= w0; w0= w1; w1= t; }
    if(w2 > w3) { const int t= w2; w2= w3; w3= t; }
    if(w0 > w2) { const int t= w0; w0= w2; w2= t; }
    if(w1 > w3) { const int t= w1; w1= w3; w3= t; }
    if(w1 > w2) { const int t= w1; w1= w2; w2= t; }
    int e= L + w0;
    const int e2= w0 + w1;
    if(e2 < e) e= e2;
    if(e > cap4) e= cap4;
    acc+= e;
   }
  if(acc <= 0) return 0;
  return int(((unsigned long long)(acc + L - 1) * invL) >> 40);
 }
 [[gnu::noinline]] int refined_multi(u64 U, int need) const {
  if(cw == 2) return refined_multi_t<2>(U, need);
  if(cw == 3) return refined_multi_t<3>(U, need);
  return refined_multi_t<4>(U, need);
 }
 template <bool Multi>
 [[gnu::always_inline]] int refined_extra_t(u64 U, int need) const {
  if constexpr(Multi) return refined_multi(U, need);
  else return refined_scalar(U, need);
 }
 template <bool Multi>
 [[gnu::always_inline]] int remove_clique_t(int x) {
  int ds= 0;
  if constexpr(Multi) {
   if(Lscale) {
    for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
     const int id= clq_ids[j];
     const int r= cr[id];
     ds+= saving_diff(r);
     cr[id]= r - 1;
     const u64 bit= u64(1) << (id & 63);
     u64& a2= id < 64 ? m2 : m2x[(id >> 6) - 1];
     u64& a3= id < 64 ? m3 : m3x[(id >> 6) - 1];
     u64& a4= id < 64 ? m4 : m4x[(id >> 6) - 1];
     a2= (a2 & ~bit) | ((u64)(r == 3) << (id & 63));
     a3= (a3 & ~bit) | ((u64)(r == 4) << (id & 63));
     a4= (a4 & ~bit) | ((u64)(r == 5) << (id & 63));
    }
   } else {
    for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
     const int id= clq_ids[j];
     const int r= cr[id];
     ds+= saving_diff(r);
     cr[id]= r - 1;
    }
   }
  } else {
   if(Lscale) {
    for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
     const int id= clq_ids[j];
     const int r= cr[id];
     ds+= saving_diff(r);
     cr[id]= r - 1;
     const u64 bit= u64(1) << (id & 63);
     m2= (m2 & ~bit) | ((u64)(r == 3) << (id & 63));
     m3= (m3 & ~bit) | ((u64)(r == 4) << (id & 63));
     m4= (m4 & ~bit) | ((u64)(r == 5) << (id & 63));
    }
   } else {
    for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
     const int id= clq_ids[j];
     const int r= cr[id];
     ds+= saving_diff(r);
     cr[id]= r - 1;
    }
   }
  }
  return ds;
 }
 template <bool Multi>
 [[gnu::always_inline]] void restore_clique_t(int x) {
  if constexpr(Multi) {
   if(Lscale) {
    for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
     const int id= clq_ids[j];
     const int r= cr[id];
     cr[id]= r + 1;
     const u64 bit= u64(1) << (id & 63);
     u64& a2= id < 64 ? m2 : m2x[(id >> 6) - 1];
     u64& a3= id < 64 ? m3 : m3x[(id >> 6) - 1];
     u64& a4= id < 64 ? m4 : m4x[(id >> 6) - 1];
     a2= (a2 & ~bit) | ((u64)(r == 1) << (id & 63));
     a3= (a3 & ~bit) | ((u64)(r == 2) << (id & 63));
     a4= (a4 & ~bit) | ((u64)(r == 3) << (id & 63));
    }
   } else {
    for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) ++cr[clq_ids[j]];
   }
  } else {
   if(Lscale) {
    for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) {
     const int id= clq_ids[j];
     const int r= cr[id];
     cr[id]= r + 1;
     const u64 bit= u64(1) << (id & 63);
     m2= (m2 & ~bit) | ((u64)(r == 1) << (id & 63));
     m3= (m3 & ~bit) | ((u64)(r == 2) << (id & 63));
     m4= (m4 & ~bit) | ((u64)(r == 3) << (id & 63));
    }
   } else {
    for(int j= clq_off[x]; j < clq_off[x + 1]; ++j) ++cr[clq_ids[j]];
   }
  }
 }
 template <bool Multi>
 void dfs_t(u64 U, int d, int cur, int S, int EU, int a0, int a1, int sav, u64 cand) {
  int ub= cur + S + EU - sav;
  const int tb= turan_bound(a0, a1);
  if(tb < ub) ub= tb;
  if(ub <= best) return;
  {
   const int need= cur + S + EU - sav - best;
   if(Lscale && need <= prio_need) {
    if(refined_extra_t<Multi>(U, need) >= need) return;
   }
  }
  if(EU == 0) {
   if(cur + S > best) best= cur + S;
   return;
  }
  int rem_n= 0;
  int rem_v[64], rem_s[64];
  u64 rem_nb[64];
  while(cand) {
   const int x= __builtin_ctzll(cand);
   cand&= cand - 1;
   const int dx= dv[x];
   const int du= degU[x];
   int s;
   if(dx >= du) s= 1;
   else if(-dx >= du) s= 0;
   else continue;
   const u64 rest= U ^ (u64(1) << x);
   const u64 nb= adj[x] & rest;
   const int tot= deg0[x] - du;
   const int mx= (tot + (dx < 0 ? -dx : dx)) >> 1;
   cur+= s == 0 ? ((tot - dx) >> 1) : ((tot + dx) >> 1);
   S-= mx;
   EU-= du;
   if(s == 0) ++a0;
   else ++a1;
   int deltaS= 0;
   if(s == 0) {
    for(u64 z= nb; z; z&= z - 1) {
     const int u= __builtin_ctzll(z);
     deltaS+= dv[u] >= 0;
     ++dv[u];
     --degU[u];
    }
   } else {
    for(u64 z= nb; z; z&= z - 1) {
     const int u= __builtin_ctzll(z);
     deltaS+= dv[u] <= 0;
     --dv[u];
     --degU[u];
    }
   }
   S+= deltaS;
   U= rest;
   sav-= remove_clique_t<Multi>(x);
   rem_v[rem_n]= x, rem_s[rem_n]= s, rem_nb[rem_n]= nb, ++rem_n;
   int u2= cur + S + EU - sav;
   const int t2= turan_bound(a0, a1);
   if(t2 < u2) u2= t2;
   if(u2 <= best) goto cleanup;
   {
    const int need= cur + S + EU - sav - best;
    if(Lscale && need <= prio_need) {
     if(refined_extra_t<Multi>(U, need) >= need) goto cleanup;
    }
   }
   if(EU == 0) {
    if(cur + S > best) best= cur + S;
    goto cleanup;
   }
   cand|= adj[x] & U;
  }
  if(U) {
   while(d < n && !((U >> order[d]) & 1)) ++d;
   const int v= order[d];
   const u64 rest= U ^ (u64(1) << v);
   const u64 nb= adj[v] & rest;
   const int bd= degU[v];
   const int vd= dv[v];
   int first= vd <= 0 ? 0 : 1;
   int nit= 2;
   if(vd >= bd) { first= 1; nit= 1; }
   else if(-vd >= bd) { first= 0; nit= 1; }
   const int tot= deg0[v] - bd;
   const int mx= (tot + (vd < 0 ? -vd : vd)) >> 1;
   const int baseS= S - mx;
   const int baseEU= EU - bd;
   const int c0v= (tot + vd) >> 1;
   const int c1v= (tot - vd) >> 1;
   const int dsav= remove_clique_t<Multi>(v);
   // apply first side
   {
    const int s= first;
    const int sgn= s == 0 ? 1 : -1;
    int deltaS= 0;
    int deltaS2= 0;
    if(s == 0) {
     for(u64 z= nb; z; z&= z - 1) {
      const int u= __builtin_ctzll(z);
      const int a= dv[u];
      deltaS+= a >= 0;
      if(nit == 2) deltaS2+= a <= 0;
      dv[u]= (signed char)(a + 1);
      --degU[u];
     }
    } else {
     for(u64 z= nb; z; z&= z - 1) {
      const int u= __builtin_ctzll(z);
      const int a= dv[u];
      deltaS+= a <= 0;
      if(nit == 2) deltaS2+= a >= 0;
      dv[u]= (signed char)(a - 1);
      --degU[u];
     }
    }
    dfs_t<Multi>(rest, d + 1, cur + (s == 0 ? c1v : c0v), baseS + deltaS, baseEU, a0 + (s == 0), a1 + (s == 1), sav - dsav, nb);
    if(nit == 2) {
     const int s2= 1 - s;
     for(u64 z= nb; z; z&= z - 1) {
      const int u= __builtin_ctzll(z);
      dv[u]= (signed char)(dv[u] - 2 * sgn);
     }
     dfs_t<Multi>(rest, d + 1, cur + (s2 == 0 ? c1v : c0v), baseS + deltaS2, baseEU, a0 + (s2 == 0), a1 + (s2 == 1), sav - dsav, nb);
     for(u64 z= nb; z; z&= z - 1) {
      const int u= __builtin_ctzll(z);
      dv[u]= (signed char)(dv[u] + sgn);
      ++degU[u];
     }
    } else {
     for(u64 z= nb; z; z&= z - 1) {
      const int u= __builtin_ctzll(z);
      dv[u]= (signed char)(dv[u] - sgn);
      ++degU[u];
     }
    }
   }
   restore_clique_t<Multi>(v);
  }
cleanup:
  for(int i= rem_n - 1; i >= 0; --i) {
   const int x= rem_v[i], s= rem_s[i];
   restore_clique_t<Multi>(x);
   if(s == 0) {
    for(u64 z= rem_nb[i]; z; z&= z - 1) {
     const int u= __builtin_ctzll(z);
     --dv[u];
     ++degU[u];
    }
   } else {
    for(u64 z= rem_nb[i]; z; z&= z - 1) {
     const int u= __builtin_ctzll(z);
     ++dv[u];
     ++degU[u];
    }
   }
  }
 }
public:
 FastSolver(int n_, const std::vector<std::vector<int>>& nbr)
     : n(n_), m([&] {
        int s= 0;
        for(auto& a: nbr) s+= int(a.size());
        return s / 2;
       }()),
       adj(n_, 0), order(n_), degU(n_, 0), dv(n_, 0), deg0(n_, 0) {
  for(int u= 0; u < n; ++u) {
   for(int v: nbr[u]) adj[u]|= u64(1) << v;
   degU[u]= int(nbr[u].size());
   deg0[u]= degU[u];
  }
  for(int i= 0; i < n; ++i) order[i]= i;
  std::sort(order.begin(), order.end(), [&](int a, int b) {
   const std::size_t da= nbr[a].size(), db= nbr[b].size();
   return da != db ? da > db : a > b;
  });
  build_cliques(nbr);
 }
 template <bool Multi>
 int run_t(int lb) {
  best= lb;
  u64 U= n == 64 ? ~u64(0) : ((u64(1) << n) - 1);
  int sav= 0;
  for(int r: cr) sav+= clique_saving(r);
  const int v0= order[0];
  const u64 rest= U ^ (u64(1) << v0);
  const u64 nb= adj[v0] & rest;
  const int dg0= degU[v0];
  for(u64 z= nb; z; z&= z - 1) {
   const int u= __builtin_ctzll(z);
   ++dv[u];
   --degU[u];
  }
  sav-= remove_clique_t<Multi>(v0);
  dfs_t<Multi>(rest, 1, 0, dg0, m - dg0, 1, 0, sav, nb);
  return best;
 }
 int run(int lb) {
  if(cw == 1) return run_t<false>(lb);
  return run_t<true>(lb);
 }
};
// 1 つの連結成分の最大カットの大きさ。
inline int solve_component(int n, const std::vector<std::vector<int>>& nbr) {
 if(n <= 1) return 0;
 const int lb= local_search(n, nbr);
 if(1LL * (n / 2) * (n - n / 2) <= lb) return lb;
 if(n <= 64) {
  FastSolver solver(n, nbr);
  return solver.run(lb);
 }
 ComponentSolver<0> solver(n, nbr);
 return solver.run(lb);
}
}  // namespace max_cut_internal
// 無向グラフ (n 頂点、辺の並び es) の最大カットの大きさ (辺の数) を返す。
template <EdgeRange Es>
int max_cut(int n, const Es& es) {
 using max_cut_internal::u64;
 assert(n >= 0);
 if(n == 0) return 0;
 std::vector<std::vector<int>> nbr(n);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  const int a= int(a0), b= int(b0);
  assert(0 <= a && a < n && 0 <= b && b < n);
  if(a == b) continue;
  nbr[a].push_back(b), nbr[b].push_back(a);
 }
 for(int v= 0; v < n; ++v) {
  auto& a= nbr[v];
  std::sort(a.begin(), a.end());
  a.erase(std::unique(a.begin(), a.end()), a.end());
 }
 // 次数 0 と 1 の頂点の還元。
 std::vector<char> alive(n, 1);
 std::vector<int> deg(n);
 for(int v= 0; v < n; ++v) deg[v]= int(nbr[v].size());
 int ans= 0;
 std::vector<int> stk;
 for(int v= 0; v < n; ++v)
  if(deg[v] <= 1) stk.push_back(v);
 while(!stk.empty()) {
  const int v= stk.back();
  stk.pop_back();
  if(!alive[v] || deg[v] > 1) continue;
  if(deg[v] == 0) {
   alive[v]= 0;
   continue;
  }
  int u= -1;
  for(int x: nbr[v])
   if(alive[x]) {
    u= x;
    break;
   }
  assert(u >= 0);
  alive[v]= 0, deg[v]= 0;
  ++ans, --deg[u];
  if(deg[u] <= 1) stk.push_back(u);
 }
 // 連結成分に分け、成分ごとに解く。
 std::vector<char> vis(n, 0);
 std::vector<int> comp, idx(n, -1), q;
 for(int s= 0; s < n; ++s) {
  if(!alive[s] || deg[s] == 0 || vis[s]) continue;
  comp.clear(), q.clear();
  vis[s]= 1, q.push_back(s);
  for(std::size_t i= 0; i < q.size(); ++i) {
   const int v= q[i];
   comp.push_back(v);
   for(int x: nbr[v])
    if(alive[x] && !vis[x]) vis[x]= 1, q.push_back(x);
  }
  std::sort(comp.begin(), comp.end());
  const int k= int(comp.size());
  for(int i= 0; i < k; ++i) idx[comp[i]]= i;
  std::vector<std::vector<int>> cadj(k);
  long long e2= 0;
  for(int i= 0; i < k; ++i)
   for(int x: nbr[comp[i]])
    if(alive[x] && idx[x] >= 0) cadj[i].push_back(idx[x]);
  for(int i= 0; i < k; ++i) e2+= (long long)cadj[i].size();
  const int edges= int(e2 / 2);
  // 二部性の判定。二部グラフならすべての辺をまたがせられる。
  std::vector<int> color(k, -1);
  bool bip= true;
  for(int i= 0; i < k && bip; ++i) {
   if(color[i] >= 0) continue;
   color[i]= 0;
   std::vector<int> qq= {i};
   for(std::size_t qi= 0; qi < qq.size() && bip; ++qi) {
    const int v= qq[qi];
    for(int x: cadj[v]) {
     if(color[x] < 0) color[x]= color[v] ^ 1, qq.push_back(x);
     else if(color[x] == color[v]) {
      bip= false;
      break;
     }
    }
   }
  }
  ans+= bip ? edges : max_cut_internal::solve_component(k, cadj);
  for(int i= 0; i < k; ++i) idx[comp[i]]= -1;
 }
 return ans;
}
