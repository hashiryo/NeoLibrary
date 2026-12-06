#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <span>
#include <vector>
#include "neo/base/ds/graph/EdgeRange.hpp"
#include "neo/base/ds/graph/adjacency.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 1/3 重心分解。木 (森でもよい) の成分を重心で切り、重心の周りの部分木を 2 色に塗り分けて、色の違う 2 頂点を結ぶ
// パスを各ノードで扱う。どのパスも、ちょうど 1 つのノードの「赤と青」の組になる。
// 重心分解 (CentroidDecomposition) は成分から重心を取り除くので、頂点は 1 つの子成分にしか現れない。こちらは辺を 2 つに
// 分けるので、重心は両方の子に現れ、頂点も複数の成分に現れうる。代わりに、すべてのパスを赤と青の組として 1 回ずつ
// 扱えるので、逆元の無い作用 (max、代入など) をパスにまとめてかけるときに引き算が要らない。
//   CentroidDecomposition3 cd(t);       // 骨格 Tree から (森でもよい)
//   CentroidDecomposition3 cd(n, es);   // 辺の並び (EdgeRange) から (森でもよい)
//   CentroidDecomposition3 cd(n, adj);  // 組んである隣接の CSR から
// 分解はノードの列になる。ノード x の成分は、重心 c と、c の周りの部分木を 2 色に分けたもので、色ごとに子のノードがある。
// 子は、c とその色の頂点からなる。
//   cd.node_count()       ノードの数 (O(N))
//   cd.centroid(x)        ノード x の成分の重心
//   cd.parent(x)          ノード x の親 (根は -1)
//   cd.child(x, c)        色 c (0 が赤、1 が青) の子のノード。その色の頂点が無ければ -1
//   cd.node_size(x)       成分の頂点の数 (成分の辺の数 + 1)
//   cd.vertices(x)        成分の頂点の並び。先頭が重心で、親が子より先に来る。部分木は連続した区間になる
//   cd.parent_pos(x, i)   i 番目の頂点の、成分での親の位置 (重心は -1)
//   cd.dist(x, i)         重心からの距離
//   cd.color(x, i)        0 が赤、1 が青。内部のノードの重心 (i = 0) だけ -1
//   cd.group_end(x)       赤の範囲の終わり。内部のノードで赤は [1, group_end)、青は [group_end, node_size)
//   cd.split(u, v)        パス u-v を受け持つノードと、そのノードでの u、v の位置。u != v を前提にする
//   cd.root_node(v)       v を含む木の、分解の根のノード
// 赤の子の並びは親の並びの [0, group_end) を写したもので、青の子は [0] と [group_end, node_size) を順に写したもの
// になる。2 色に分けるのは、部分木の大きさ (辺の数) の和がどちらも [1/3, 2/3] に入るようにする貪欲法で、ノードの
// 深さは 1 + log_{3/2} N 以下、成分の頂点数の総和は O(N log N)、ノードの数は O(N) になる。再帰しない。
namespace centroid_decomposition3_internal {
// 近傍の出し方 (1)。辺の並びから組んだ CSR から、u の近傍を f(v) で 1 つずつ呼ぶ。
struct CsrNeighbors {
 const int* st;
 const int* to;
 template <class F> [[gnu::always_inline]] void operator()(int u, const F& f) const {
  for(int e= st[u]; e < st[u + 1]; ++e) f(to[e]);
 }
};
// 近傍の出し方 (2)。骨格 Tree の子と親を借りる。
struct TreeNeighbors {
 const Tree& t;
 template <class F> [[gnu::always_inline]] void operator()(int u, const F& f) const {
  for(const int v: t.children(u)) f(v);
  const int p= t.parent(u);
  if(p >= 0) f(p);
 }
};
}  // namespace centroid_decomposition3_internal
class CentroidDecomposition3 {
 int n= 0;
 CSR<int> adj;  // 辺の並びから組んだ隣接
 // ノードごと (作った順。親が子より先)
 std::vector<int> cen_, pnode_, ch0_, ch1_, off_, len_, gend_, cp0_, cp1_;
 // 位置ごと (ノード x の範囲は off_[x] から len_[x] 個)。pp_ は同じ配列の中の親の位置
 std::vector<int> vs_, pp_, dep_, down_;
 // 頂点ごと: 属する木の根のノードと、その並びでの位置
 std::vector<int> rnode_, rpos_;
 // 作業用 (添字はノードの中の位置)
 std::vector<int> sz_, mxch_, cnt_, cstart_, clist_, cur_, npp_, stk_, tmp_, invab_, que_;
 std::vector<int> ord_, blk_start_, blk_len_, bord_, nwvs_, nwpp_, nwdep_;
 std::vector<char> seen_;
 void reset() {
  cen_.clear(), pnode_.clear(), ch0_.clear(), ch1_.clear(), off_.clear(), len_.clear(), gend_.clear(), cp0_.clear(), cp1_.clear();
  vs_.clear(), pp_.clear(), dep_.clear(), down_.clear();
  rnode_.assign(std::size_t(n), -1), rpos_.assign(std::size_t(n), -1);
  // 成分の頂点数の総和は N (2 + log_{3/2} N) を超えない。よくある形では N の 22 倍ほどになるので、
  // そこで確保しておく (足りなければ伸びる)。
  {
   const std::size_t est= std::size_t(n) * 22;
   vs_.reserve(est), pp_.reserve(est), dep_.reserve(est), down_.reserve(est);
  }
  const std::size_t m= std::size_t(n);
  sz_.resize(m), mxch_.resize(m), cnt_.resize(m), cstart_.resize(m + 1), clist_.resize(m), cur_.resize(m);
  npp_.resize(m), stk_.resize(m), tmp_.resize(m), invab_.resize(m), que_.resize(m);
  ord_.resize(m), blk_start_.resize(m), blk_len_.resize(m), bord_.resize(m);
  nwvs_.resize(m), nwpp_.resize(m), nwdep_.resize(m), seen_.assign(m, 0);
 }
 // 根の成分を 1 つ作る。s から幅優先で頂点を集め、vs_、pp_、dep_ の末尾に追記する。
 template <class NB> void add_root(int s, const NB& nb) {
  const int x= int(cen_.size());
  cen_.push_back(s), pnode_.push_back(-1), ch0_.push_back(-1), ch1_.push_back(-1), cp0_.push_back(-1), cp1_.push_back(-1);
  off_.push_back(int(vs_.size())), len_.push_back(0), gend_.push_back(1);
  int qh= 0, qt= 0;
  seen_[s]= 1, vs_.push_back(s), pp_.push_back(-1), dep_.push_back(0), que_[qt++]= s, invab_[s]= 0;
  while(qh < qt) {
   const int u= que_[qh++];
   nb(u, [&](int v) {
    if(seen_[v]) return;
    seen_[v]= 1;
    const int rp= int(vs_.size()) - off_[x];
    invab_[v]= rp;
    vs_.push_back(v), pp_.push_back(off_[x] + invab_[u]), dep_.push_back(dep_[off_[x] + invab_[u]] + 1), que_[qt++]= v;
   });
  }
  len_[x]= int(vs_.size()) - off_[x];
 }
 // ノード x の並びを重心で根付けた形に直し、2 色に分けて子のノードを作る。
 void expand(int x) {
  const int o= off_[x], m= len_[x];
  if(m <= 2) {
   // 頂点が 1 つか 2 つ。2 つのときは 2 頂点が赤と青の組になり、その 1 本の辺はこのノードで扱う。
   cen_[x]= vs_[o], gend_[x]= 1;
   return;
  }
  // 位置 0 を根にした部分木の大きさ。重心は、どの隣を切っても残りが半分以下になる最初の頂点。
  for(int i= 0; i < m; ++i) sz_[i]= 1, mxch_[i]= 0;
  for(int i= m - 1; i > 0; --i) {
   const int p= pp_[o + i] - o;
   sz_[p]+= sz_[i];
   if(sz_[i] > mxch_[p]) mxch_[p]= sz_[i];
  }
  int ci= 0;
  for(int i= 0; i < m; ++i)
   if(std::max(m - sz_[i], mxch_[i]) * 2 <= m) {
    ci= i;
    break;
   }
  cen_[x]= vs_[o + ci];
  // 成分を重心で根付けた形の子の CSR を組む (位置は今の並びのまま)。
  for(int i= 0; i < m; ++i) cnt_[i]= 0;
  for(int i= 0; i < m; ++i)
   if(pp_[o + i] >= 0) ++cnt_[pp_[o + i] - o];
  int acc= 0;
  for(int i= 0; i < m; ++i) cstart_[i]= acc, cur_[i]= acc, acc+= cnt_[i];
  cstart_[m]= acc;
  for(int i= m - 1; i >= 0; --i) {
   const int p= pp_[o + i];
   if(p >= 0) clist_[cur_[p - o]++]= i;
  }
  // 重心からの深さ優先。npp_ は新しい根付きでの親、tmp_ は行きがけの並び (どちらもノードの中の位置)。
  // 今の並びの親 (pp_) は上へ戻る辺として 1 回だけ使う。
  for(int i= 0; i < m; ++i) npp_[i]= -2;
  int top= 0;
  npp_[ci]= -1, tmp_[top++]= ci;
  stk_[0]= ci, cur_[ci]= cstart_[ci];
  int sp= 0;
  while(sp >= 0) {
   const int v= stk_[sp];
   if(cur_[v] < cstart_[v + 1]) {
    const int w= clist_[cur_[v]++];
    if(npp_[w] != -2) continue;  // 見た頂点
    npp_[w]= v, tmp_[top++]= w;
    stk_[++sp]= w, cur_[w]= cstart_[w];
   } else {
    const int p= pp_[o + v];
    if(p >= 0 && npp_[p - o] == -2) {
     npp_[p - o]= v, tmp_[top++]= p - o;
     stk_[++sp]= p - o, cur_[p - o]= cstart_[p - o];
    } else {
     --sp;
    }
   }
  }
  assert(top == m);
  // 重心の周りの部分木の大きさ (辺の数) と、貪欲法で 2 色に分ける境目。
  for(int i= 0; i < m; ++i) sz_[tmp_[i]]= 1;
  for(int i= m - 1; i > 0; --i) sz_[npp_[tmp_[i]]]+= sz_[tmp_[i]];
  int nb= 0;
  for(int i= 1; i < m; ++i)
   if(npp_[tmp_[i]] == ci) blk_start_[nb]= i, blk_len_[nb]= sz_[tmp_[i]], ++nb;
  assert(nb >= 2);
  const int emax= m - 1;
  int smax= -1, imax= -1;
  for(int j= 0; j < nb; ++j)
   if(blk_len_[j] > smax) smax= blk_len_[j], imax= j;
  int nred, ered;
  if(3 * smax >= emax) {
   // 一番大きい部分木だけで 1/3 を超えるなら、その 1 つを赤にして先頭に置く。
   nred= 1, ered= smax, bord_[0]= imax;
   for(int j= 0, t= 1; j < nb; ++j)
    if(j != imax) bord_[t++]= j;
  } else {
   // どれも 1/3 未満なので、1/3 を超えるまで前から積む。超えたら止めると 2/3 以下になる。
   int a= 0;
   nred= 0;
   while(nred < nb && 3 * a < emax) a+= blk_len_[nred++];
   ered= a;
   for(int j= 0; j < nb; ++j) bord_[j]= j;
  }
  assert(3 * ered >= emax && 3 * ered <= 2 * emax);
  assert(3 * (emax - ered) >= emax && 3 * (emax - ered) <= 2 * emax);
  // 並べ直す: 重心、赤の部分木、青の部分木。
  int t= 0;
  ord_[t++]= 0;
  for(int j= 0; j < nb; ++j) {
   const int b= bord_[j];
   for(int k= 0; k < blk_len_[b]; ++k) ord_[t++]= blk_start_[b] + k;
  }
  assert(t == m);
  for(int i= 0; i < m; ++i) invab_[tmp_[ord_[i]]]= i;
  for(int i= 0; i < m; ++i) {
   const int v= tmp_[ord_[i]];
   nwvs_[i]= vs_[o + v];
   nwpp_[i]= i == 0 ? -1 : invab_[npp_[v]];
   nwdep_[i]= i == 0 ? 0 : nwdep_[nwpp_[i]] + 1;
  }
  for(int i= 0; i < m; ++i) {
   vs_[o + i]= nwvs_[i];
   pp_[o + i]= nwpp_[i] < 0 ? -1 : o + nwpp_[i];
   dep_[o + i]= nwdep_[i];
  }
  gend_[x]= 1 + ered;
  const int mred= 1 + ered, mblue= m - ered;
  // 赤の子: 親の [0, group_end) をそのまま写す。
  const int yr= int(cen_.size());
  cen_.push_back(vs_[o]), pnode_.push_back(x), ch0_.push_back(-1), ch1_.push_back(-1), cp0_.push_back(-1), cp1_.push_back(-1);
  const int ored= int(vs_.size());
  off_.push_back(ored), len_.push_back(mred), gend_.push_back(1);
  for(int i= 0; i < mred; ++i) {
   vs_.push_back(vs_[o + i]), dep_.push_back(dep_[o + i]);
   const int p= pp_[o + i];
   pp_.push_back(p < 0 ? -1 : ored + (p - o));
  }
  // 青の子: 親の [0] と [group_end, node_size) を順に写す。
  const int yb= int(cen_.size());
  cen_.push_back(vs_[o]), pnode_.push_back(x), ch0_.push_back(-1), ch1_.push_back(-1), cp0_.push_back(-1), cp1_.push_back(-1);
  const int ob= int(vs_.size());
  off_.push_back(ob), len_.push_back(mblue), gend_.push_back(1);
  vs_.push_back(vs_[o]), pp_.push_back(-1), dep_.push_back(0);
  for(int i= gend_[x]; i < m; ++i) {
   vs_.push_back(vs_[o + i]), dep_.push_back(dep_[o + i]);
   const int p= pp_[o + i];
   pp_.push_back(p < 0 ? -1 : (p == o ? ob : ob + (p - o) - (gend_[x] - 1)));
  }
  ch0_[x]= yr, ch1_[x]= yb;
 }
 template <class NB> void build_impl(const NB& nb) {
  reset();
  if(n <= 0) return;
  for(int s= 0; s < n; ++s)
   if(!seen_[s]) add_root(s, nb);
  for(int x= 0; x < int(cen_.size()); ++x) expand(x);
  // 子の並びが確定したあとで、親の位置から子の位置への対応を控える。
  for(int x= 0; x < int(cen_.size()); ++x) {
   const int o= off_[x], m= len_[x];
   down_.resize(std::size_t(o + m), -1);
   if(ch0_[x] >= 0) {
    for(int c= 0; c < 2; ++c) {
     const int y= child(x, c), oy= off_[y], my= len_[y];
     for(int j= 0; j < my; ++j) invab_[vs_[oy + j]]= j;
     (c == 0 ? cp0_[x] : cp1_[x])= invab_[cen_[x]];
     for(int i= 1; i < m; ++i)
      if((i < gend_[x] ? 0 : 1) == c) down_[o + i]= invab_[vs_[o + i]];
    }
   }
  }
  // 根のノードでは、並びが確定したあとに頂点の位置を控える。
  for(int x= 0; x < int(cen_.size()); ++x) {
   if(pnode_[x] >= 0) continue;
   const int o= off_[x], m= len_[x];
   for(int i= 0; i < m; ++i) rnode_[vs_[o + i]]= x, rpos_[vs_[o + i]]= i;
  }
 }
public:
 CentroidDecomposition3()= default;
 template <EdgeRange Es> CentroidDecomposition3(int n_, const Es& es): n(n_) {
  adj= adjacency_vertex(n_, es, Dir::both);
  build_impl(centroid_decomposition3_internal::CsrNeighbors{adj.start.data(), adj.dat.data()});
 }
 CentroidDecomposition3(int n_, const CSR<int>& adj_): n(n_) {
  assert(adj_.size() == n);
  build_impl(centroid_decomposition3_internal::CsrNeighbors{adj_.start.data(), adj_.dat.data()});
 }
 explicit CentroidDecomposition3(const Tree& t): n(int(t.size())) { build_impl(centroid_decomposition3_internal::TreeNeighbors{t}); }
 int size() const { return n; }
 int node_count() const { return int(cen_.size()); }
 int centroid(int x) const { return cen_[x]; }
 int parent(int x) const { return pnode_[x]; }
 int child(int x, int c) const { return c == 0 ? ch0_[x] : ch1_[x]; }
 int node_size(int x) const { return len_[x]; }
 std::span<const int> vertices(int x) const { return {vs_.data() + off_[x], std::size_t(len_[x])}; }
 int parent_pos(int x, int i) const { return pp_[off_[x] + i] < 0 ? -1 : pp_[off_[x] + i] - off_[x]; }
 int dist(int x, int i) const { return dep_[off_[x] + i]; }
 // 内部のノードの重心 (i = 0) は -1。2 頂点のノードは重心が 0 (赤) で、もう 1 つが 1 (青)。
 int color(int x, int i) const { return ch0_[x] < 0 ? (i == 0 ? 0 : 1) : (i == 0 ? -1 : (i < gend_[x] ? 0 : 1)); }
 int group_end(int x) const { return gend_[x]; }
 int root_node(int v) const { return rnode_[v]; }
 struct PathSplit {
  int node, pu, pv;
 };
 PathSplit split(int u, int v) const {
  assert(u != v);
  int x= rnode_[u], pu= rpos_[u], pv= rpos_[v];
  assert(rnode_[v] == x);  // 同じ木の 2 頂点であること
  while(ch0_[x] >= 0) {
   const int g= gend_[x];
   if(pu != 0 && pv != 0) {
    const bool ur= pu < g, vr= pv < g;
    if(ur != vr) break;
    const int y= ur ? ch0_[x] : ch1_[x];
    pu= down_[off_[x] + pu], pv= down_[off_[x] + pv], x= y;
   } else if(pu == 0) {
    const int y= pv < g ? ch0_[x] : ch1_[x];
    pu= pv < g ? cp0_[x] : cp1_[x], pv= down_[off_[x] + pv], x= y;
   } else {
    const int y= pu < g ? ch0_[x] : ch1_[x];
    pv= pu < g ? cp0_[x] : cp1_[x], pu= down_[off_[x] + pu], x= y;
   }
  }
  return {x, pu, pv};
 }
};
