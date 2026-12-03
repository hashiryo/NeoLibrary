#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#ifdef __linux__
#include <sys/mman.h>
#endif
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/graph/EdgeRange.hpp"
#include "neo/base/ds/graph/adjacency.hpp"
// 重心分解で、頂点の値の点加算と「p からの距離が l 以上 r 未満の頂点の値の和」を O(log^2 N) で答える。
// 値は可換群の struct A で受ける (using T、static T ti()、static T op(T, T)、static T inv(T)。可換の印の commute。
// monoid::Additive<PlusTimes<long long>> がこの形)。
//   ContourSum<A> cs(n, es);        // es は辺の並び (EdgeRange)。値はすべて ti()
//   ContourSum<A> cs(n, es, init);  // init[i] が頂点 i の初めの値
//   cs.add(v, x);                   // 頂点 v の値に x を足す
//   cs.sum(v, l, r);                // v からの距離が [l, r) の頂点の値の和
// p の重心木の祖先 A[0], ..., A[k] = p について、
//   f[i] = 成分 A[i] の頂点を dist(·, A[i]) で束ねた列
//   g[i] = 成分 A[i] の頂点を dist(·, 親の重心 A[i-1]) で束ねた列  (i >= 1)
// を足し引きする。距離をそのまま Fenwick 木の添字にするので、区間の端は二分探索ではなく、距離を [0, 最大距離 + 1] に
// 切り詰めるだけで出る。同じ距離の頂点は同じ枠に入るが、和しか見ないので問題ない。
// 頂点ごとの記録は 12 byte の固定幅の配列に詰め、その重心の Fenwick の先頭と長さも記録に直接持つ。重心の番号から
// 引く表を 1 回経由させると、その分だけ演算が伸びる。記録と Fenwick 木は 1 MB 以上なら 2 MB 境界に置き、
// Linux では huge page を頼んで触る前に用意させる (alloc.hpp の AllocNoInit に MADV_POPULATE_WRITE を足した
// 確保を使う。記録には頂点ごとの枠のうち使わない所があり、触った所だけでは 2 MB のまとまりに畳めないため)。
// Fenwick 木は、reserve の枠を抱えず、使う大きさちょうどで確保し直す (使わない所まで用意すると、その分だけ
// 2 MB のまとまりが減る)。
// 計算量は構築 O(N log N)、加算と和が O(log^2 N)。
namespace contour_sum_internal {
// alloc.hpp の AllocNoInit の確保に、Linux では MADV_POPULATE_WRITE (23) まで足す。触る前にページを用意させる。
template <class T> struct AllocPopulate: alloc_internal::AllocNoInit<T> {
 using value_type= T;
 template <class U> struct rebind {
  using other= AllocPopulate<U>;
 };
 AllocPopulate()= default;
 template <class U> AllocPopulate(const AllocPopulate<U>&) {}
 T* allocate(std::size_t n) {
  T* p= alloc_internal::AllocNoInit<T>::allocate(n);
#ifdef __linux__
  const std::size_t bytes= n * sizeof(T);
  if(bytes >= (std::size_t(1) << 20)) {
   constexpr std::size_t H= std::size_t(1) << 21;
   const std::size_t len= (bytes + H - 1) & ~(H - 1);
   madvise(p, len, 23);  // MADV_POPULATE_WRITE (Linux 5.14 以降。古い kernel では EINVAL で無視される)
  }
#endif
  return p;
 }
 template <class U> bool operator==(const AllocPopulate<U>&) const { return true; }
};
template <class T> using Vec= std::vector<T, AllocPopulate<T>>;
}  // namespace contour_sum_internal
template <class A> class ContourSum {
 static_assert(Group<A>, "ContourSum の A は群 (T、ti、op、inv) を渡す");
 static_assert(Commutative<A>, "ContourSum の A は可換な群を渡す (op の順を入れ替えてよい)");
 using T= typename A::T;
 // 重心 1 つぶんの f と g の Fenwick の位置。fbase は添字 0 を空けた先頭。
 struct CInfo {
  int fbase, flen, gbase, glen;
 };
 // 頂点 1 つ、重心祖先 1 つぶんの記録 (12 byte)。
 struct Rec {
  int cid;   // 重心 (cinfo の添字)
  int dist;  // dist(·, cid)。f の 0 起点の距離でもある
  int gpos;  // g の 1 起点の添字 (= dist(·, 親の重心) + 1)。根の重心では 0
 };
 int n= 0, stride= 0;
 CSR<int> adj;
 std::vector<int> rec_cnt;  // 頂点ごとの重心祖先の数
 contour_sum_internal::Vec<Rec> recs;  // n * stride
 std::vector<CInfo> cinfo;  // n
 contour_sum_internal::Vec<T> fw;
 // 重心分解。成分を (成分の根, 親の重心) の組で積む。Fenwick 木の枠は A::ti() で埋めて伸ばす。
 void build(std::vector<T>& tmp) {
  const int* st= adj.start.data(), *to= adj.dat.data();
  std::vector<char> removed(n, 0);
  std::vector<int> par(n, -1), sz(n, 0), dist(n, 0), par2(n, -1), distc(n, 0);
  std::vector<int> comp, comp2;
  std::vector<std::pair<int, int>> stk;
  stk.push_back({0, -1});
  while(!stk.empty()) {
   const int r= stk.back().first, pc= stk.back().second;
   stk.pop_back();
   // 成分を集め、根 r からの距離も出す。親の重心からは r を経由するので +1 になる。
   comp.clear();
   comp.push_back(r);
   par[r]= -1;
   dist[r]= 0;
   int maxd= 0;
   for(std::size_t i= 0; i < comp.size(); ++i) {
    const int u= comp[i];
    for(int e= st[u]; e < st[u + 1]; ++e) {
     const int v= to[e];
     if(removed[v] || v == par[u]) continue;
     par[v]= u;
     dist[v]= dist[u] + 1;
     if(dist[v] > maxd) maxd= dist[v];
     comp.push_back(v);
    }
   }
   const int total= (int)comp.size();
   // 部分木の大きさ。comp は親が先に並ぶので、逆順で足せる。
   for(int i= total - 1; i >= 0; --i) {
    const int u= comp[i];
    int s= 1;
    for(int e= st[u]; e < st[u + 1]; ++e) {
     const int v= to[e];
     if(!removed[v] && par[v] == u) s+= sz[v];
    }
    sz[u]= s;
   }
   // 重心。どの隣を切っても残りが半分以下になる頂点。
   int c= r;
   for(int i= 0; i < total; ++i) {
    const int u= comp[i];
    int mx= total - sz[u];
    for(int e= st[u]; e < st[u + 1]; ++e) {
     const int v= to[e];
     if(!removed[v] && par[v] == u && sz[v] > mx) mx= sz[v];
    }
    if(mx * 2 <= total) {
     c= u;
     break;
    }
   }
   // c からの距離。ついでに c からの最大距離を出す。
   comp2.clear();
   comp2.push_back(c);
   par2[c]= -1;
   distc[c]= 0;
   int maxdc= 0;
   for(std::size_t i= 0; i < comp2.size(); ++i) {
    const int u= comp2[i];
    for(int e= st[u]; e < st[u + 1]; ++e) {
     const int v= to[e];
     if(removed[v] || v == par2[u]) continue;
     par2[v]= u;
     distc[v]= distc[u] + 1;
     if(distc[v] > maxdc) maxdc= distc[v];
     comp2.push_back(v);
    }
   }
   // f の枠。距離 0..maxdc に 1 起点で対応する。
   CInfo ci;
   ci.fbase= (int)tmp.size();
   ci.flen= maxdc + 1;
   tmp.resize(tmp.size() + ci.flen + 1, A::ti());
   // g の枠。親の重心からの距離は dist + 1 で、最大 maxd + 1。1 起点なので長さは maxd + 2。
   if(pc >= 0) {
    ci.gbase= (int)tmp.size();
    ci.glen= maxd + 2;
    tmp.resize(tmp.size() + ci.glen + 1, A::ti());
   } else {
    ci.gbase= 0;
    ci.glen= 0;
   }
   cinfo[c]= ci;
   for(std::size_t i= 0; i < comp2.size(); ++i) {
    const int u= comp2[i];
    Rec& rc= recs[std::size_t(u) * stride + rec_cnt[u]++];
    rc.cid= c;
    rc.dist= distc[u];
    rc.gpos= (pc >= 0) ? dist[u] + 2 : 0;
   }
   removed[c]= 1;
   for(int e= st[c]; e < st[c + 1]; ++e) {
    const int v= to[e];
    if(!removed[v]) stk.push_back({v, c});
   }
  }
 }
 template <EdgeRange Es> void build_from(int n_, const Es& es) {
  n= n_;
  adj= adjacency_vertex(n, es, Dir::both);
  if(n <= 0) return;
  // 重心分解の深さは log2(n) + 1 以下なので、その分の枠を頂点ごとに取る。
  stride= 1;
  while((std::size_t(1) << stride) < std::size_t(n)) ++stride;
  ++stride;
  rec_cnt.assign(n, 0);
  recs.resize(std::size_t(n) * stride);
  cinfo.assign(n, CInfo{0, 0, 0, 0});
  // Fenwick 木は、まず普通の列に組んでから、ちょうどの大きさで確保し直して写す。reserve の枠をそのまま
  // 抱えると、使わない 2 MB のまとまりまで用意することになり、huge page の効きが提出より落ちる。
  std::vector<T> tmp;
  tmp.reserve(std::size_t(n) * 40);
  build(tmp);
  fw.assign(tmp.begin(), tmp.end());
 }
 // 区間 [base, base + len] の Fenwick 木の位置 pos (1 起点) に x を足す。
 [[gnu::always_inline]] void fen_add(int base, int len, int pos, T x) {
  T* d= fw.data() + base;
  for(int k= pos; k <= len; k+= k & -k) d[k]= A::op(d[k], x);
 }
 // 距離 [0, k) の和。k は 0..len に切り詰めて呼ぶ。
 [[gnu::always_inline]] static T fen_prefix(const T* d, int k) {
  T s= A::ti();
  for(; k > 0; k-= k & -k) s= A::op(s, d[k]);
  return s;
 }
public:
 ContourSum()= default;
 // 辺の並びから作る。値はすべて ti()。
 template <EdgeRange Es> ContourSum(int n_, const Es& es) { build_from(n_, es); }
 // 頂点ごとの初めの値 a を入れて作る。
 template <EdgeRange Es> ContourSum(int n_, const Es& es, const std::vector<T>& a) {
  assert(std::size_t(n_) == a.size());
  build_from(n_, es);
  for(int v= 0; v < n; ++v) add(v, a[v]);
 }
 int size() const { return n; }
 // 頂点 v の値に x を足す。
 [[gnu::always_inline]] void add(int v, T x) {
  const Rec* rc= recs.data() + std::size_t(v) * stride;
  const int cnt= rec_cnt[v];
  for(int i= 0; i < cnt; ++i) {
   const CInfo& ci= cinfo[rc[i].cid];
   fen_add(ci.fbase, ci.flen, rc[i].dist + 1, x);
   if(i > 0) fen_add(ci.gbase, ci.glen, rc[i].gpos, x);
  }
 }
 // 頂点 v からの距離が [l, r) の頂点の値の和。
 [[gnu::always_inline]] T sum(int v, int l, int r) const {
  const Rec* rc= recs.data() + std::size_t(v) * stride;
  const int cnt= rec_cnt[v];
  T res= A::ti();
  for(int i= 0; i < cnt; ++i) {
   const int lo= l - rc[i].dist, hi= r - rc[i].dist;
   if(hi <= 0) continue;
   const CInfo& ci= cinfo[rc[i].cid];
   const int a0= lo > 0 ? lo : 0, a1= hi < ci.flen ? hi : ci.flen;
   if(a0 < a1) {
    const T* d= fw.data() + ci.fbase;
    res= A::op(res, fen_prefix(d, a1));
    res= A::op(res, A::inv(fen_prefix(d, a0)));
   }
   if(i + 1 < cnt) {
    const CInfo& cg= cinfo[rc[i + 1].cid];
    const int b0= lo > 0 ? lo : 0, b1= hi < cg.glen ? hi : cg.glen;
    if(b0 < b1) {
     const T* d= fw.data() + cg.gbase;
     res= A::op(res, A::inv(fen_prefix(d, b1)));
     res= A::op(res, fen_prefix(d, b0));
    }
   }
  }
  return res;
 }
};
