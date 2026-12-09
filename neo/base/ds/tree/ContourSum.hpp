#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
#include "neo/base/ds/tree/CentroidDecomposition.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 重心分解で、頂点の値の点加算と「p からの距離が l 以上 r 未満の頂点の値の和」を O(log^2 N) で答える。
// 値は可換群の struct A で受ける (using T、static T ti()、static T op(T, T)、static T inv(T)。可換の印の commute。
// monoid::Additive<PlusTimes<long long>> がこの形)。
//   ContourSum<A> cs(n, es);        // es は辺の並び (EdgeRange)。値はすべて ti()
//   ContourSum<A> cs(n, es, init);  // init[i] が頂点 i の初めの値
//   ContourSum<A> cs(t);            // 骨格 Tree から (森でもよい)
//   ContourSum<A> cs(t, init);      // 骨格 Tree と初めの値から
//   cs.add(v, x);                   // 頂点 v の値に x を足す
//   cs.sum(v, l, r);                // v からの距離が [l, r) の頂点の値の和
// グラフは森でもよい (辺の数は n - 木の数)。重心分解は木ごとに回すので、v の木の頂点だけが和に入る。
// 重心分解は CentroidDecomposition (neo/base/ds/tree/CentroidDecomposition.hpp) に任せ、その visit の中で
// 自分の記録と Fenwick 木の枠を詰める。
// p の重心木の祖先 A[0], ..., A[k] = p について、
//   f[i] = 成分 A[i] の頂点を dist(·, A[i]) で束ねた列
//   g[i] = 成分 A[i] の頂点を dist(·, 親の重心 A[i-1]) で束ねた列  (i >= 1)
// を足し引きする。距離をそのまま Fenwick 木の添字にするので、区間の端は二分探索ではなく、距離を [0, 最大距離 + 1] に
// 切り詰めるだけで出る。同じ距離の頂点は同じ枠に入るが、和しか見ないので問題ない。
// 頂点ごとの記録は 12 byte の固定幅の配列に詰め、その重心の Fenwick の先頭と長さも記録に直接持つ。重心の番号から
// 引く表を 1 回経由させると、その分だけ演算が伸びる。記録と Fenwick 木は 1 MB 以上なら 2 MB 境界に置き、
// Linux では huge page を頼んで触る前に用意させる (alloc.hpp の AllocPopulate を使う。記録には頂点ごとの枠のうち
// 使わない所があり、触った所だけでは 2 MB のまとまりに畳めないため)。
// Fenwick 木は、reserve の枠を抱えず、使う大きさちょうどで確保し直す (使わない所まで用意すると、その分だけ
// 2 MB のまとまりが減る)。
// 計算量は構築 O(N log N)、加算と和が O(log^2 N)。
namespace contour_sum_internal {
template <class T> using Vec= std::vector<T, alloc_internal::AllocPopulate<T>>;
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
 // 重心分解の visit。重心 c ごとに、f と g の Fenwick 木の枠を tmp の末尾に A::ti() で足し、記録を詰める。
 void build(CentroidDecomposition& cd, std::vector<T>& tmp) {
  cd.run([&](int c, int pc) {
   const std::vector<int>& comp2= cd.comp2;
   const int* distc= cd.distc.data();
   const int* dist= cd.dist.data();
   // f の枠。距離 0..maxdc に 1 起点で対応する。
   CInfo ci;
   ci.fbase= (int)tmp.size();
   ci.flen= cd.maxdc + 1;
   tmp.resize(tmp.size() + ci.flen + 1, A::ti());
   // g の枠。親の重心からの距離は dist + 1 で、最大 maxd + 1。1 起点なので長さは maxd + 2。
   if(pc >= 0) {
    ci.gbase= (int)tmp.size();
    ci.glen= cd.maxd + 2;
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
  });
 }
 void init_recs() {
  // 重心分解の深さは log2(n) + 1 以下なので、その分の枠を頂点ごとに取る。
  stride= 1;
  while((std::size_t(1) << stride) < std::size_t(n)) ++stride;
  ++stride;
  rec_cnt.assign(n, 0);
  recs.resize(std::size_t(n) * stride);
  cinfo.assign(n, CInfo{0, 0, 0, 0});
 }
 template <EdgeRange Es> void build_from(int n_, const Es& es) {
  n= n_;
  adj= adjacency_vertex(n, es, Dir::both);
  if(n <= 0) return;
  init_recs();
  // Fenwick 木は、まず普通の列に組んでから、ちょうどの大きさで確保し直して写す。reserve の枠をそのまま
  // 抱えると、使わない 2 MB のまとまりまで用意することになり、huge page の効きが提出より落ちる。
  std::vector<T> tmp;
  tmp.reserve(std::size_t(n) * 40);
  CentroidDecomposition cd(n, adj);
  build(cd, tmp);
  fw.assign(tmp.begin(), tmp.end());
 }
 // 骨格 Tree から作る。隣接は骨格の親と子から借り、組まない。
 void build_from(const Tree& t) {
  n= int(t.size());
  if(n <= 0) return;
  init_recs();
  std::vector<T> tmp;
  tmp.reserve(std::size_t(n) * 40);
  CentroidDecomposition cd(t);
  build(cd, tmp);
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
 // 辺の並びから作る。値はすべて ti()。森でもよい。
 template <EdgeRange Es> ContourSum(int n_, const Es& es) { build_from(n_, es); }
 // 頂点ごとの初めの値 a を入れて作る。
 template <EdgeRange Es> ContourSum(int n_, const Es& es, const std::vector<T>& a) {
  assert(std::size_t(n_) == a.size());
  build_from(n_, es);
  for(int v= 0; v < n; ++v) add(v, a[v]);
 }
 // 骨格 Tree から作る。値はすべて ti()。
 explicit ContourSum(const Tree& t) { build_from(t); }
 // 骨格 Tree と、頂点ごとの初めの値 a から作る。
 ContourSum(const Tree& t, const std::vector<T>& a) {
  assert(t.size() == a.size());
  build_from(t);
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
