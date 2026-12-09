#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 重心分解。木 (森でもよい) の成分を重心で切り分け、成分を 1 つ処理するたびに visit(c, pc) を呼ぶ。
//   CentroidDecomposition cd(t);       // 骨格 Tree から (森でもよい)
//   CentroidDecomposition cd(n, es);   // 辺の並び (EdgeRange) から (森でもよい)
//   CentroidDecomposition cd(n, adj);  // 組んである隣接の CSR から
//   cd.run(visit);
// c は成分の重心、pc は c の重心木の親 (その成分を切り出したときに取り除いた重心。木の根の成分では -1)。
// 処理した成分の頂点と距離はメンバに残り、次の visit まで有効。
//   comp  : 成分の頂点。成分の根 r が先頭で、親が子より先に並ぶ。
//   comp2 : comp を重心 c から近い順に並べたもの。
//   dist  : 添字を頂点にして、r からの距離。
//   distc : 添字を頂点にして、c からの距離。
//   first : 添字を頂点にして、c からその頂点への道で c の次に来る頂点 (c 自身は -1)。c を取り除いてできる
//           子成分の番号の代わりになる。
//   maxd  : r からの最大距離。maxdc は c からの最大距離。
// 再帰しない。森は、まだ取り除いていない頂点の成分を番号の小さい頂点から順に分解する。木が 1 本なら、頂点 0 の
// 成分を 1 回だけ処理する。近傍は、Tree からは children と parent、辺の並びからは隣接の CSR (Dir::both) を組んで引く。
// 辺の並びは森を表すもの (辺の数は n - 木の数) を前提にする。
namespace centroid_decomposition_internal {
// 近傍の出し方 (1)。辺の並びから組んだ CSR から、u の近傍を f(v) で 1 つずつ呼ぶ。
struct CsrNeighbors {
 const int* st;
 const int* to;
 template <class F> [[gnu::always_inline]] void operator()(int u, const F& f) const {
  for(int e= st[u]; e < st[u + 1]; ++e) f(to[e]);
 }
};
// 近傍の出し方 (2)。骨格 Tree の子の CSR と親を借りる。
struct TreeNeighbors {
 const Tree& t;
 template <class F> [[gnu::always_inline]] void operator()(int u, const F& f) const {
  for(const int v: t.children(u)) f(v);
  const int p= t.parent(u);
  if(p >= 0) f(p);
 }
};
}  // namespace centroid_decomposition_internal
class CentroidDecomposition {
 int n= 0;
 CSR<int> adj;                      // 辺の並びから組んだ隣接
 const CSR<int>* ext_adj= nullptr;  // 外から借りた隣接。cd より長く生きていること
 const Tree* ext_tree= nullptr;     // 外から借りた骨格。run の間生きていること
 std::vector<char> removed;
 std::vector<int> par, sz, par2;
 std::vector<std::pair<int, int>> stk;  // (成分の根, 親の重心)
 void init() {
  removed.assign(n, 0), par.assign(n, -1), sz.assign(n, 0), par2.assign(n, -1);
  dist.assign(n, 0), distc.assign(n, 0), first.assign(n, -1);
  comp.reserve(n), comp2.reserve(n), stk.reserve(n);
 }
 // 重心分解の本体。nb は近傍の出し方 (CsrNeighbors か TreeNeighbors)。
 template <class NB, class Visit> void run_walk(const NB& nb, const Visit& visit) {
  // まだ取り除いていない頂点は、どれも手を付けていない成分に属す。木が 1 本なら s = 0 の成分だけになる。
  for(int s= 0; s < n; ++s) {
   if(removed[s]) continue;
   stk.push_back({s, -1});
   while(!stk.empty()) {
    const int r= stk.back().first, pc= stk.back().second;
    stk.pop_back();
    // 成分を集め、根 r からの距離も出す。親の重心からは r を経由するので +1 になる。
    comp.clear();
    comp.push_back(r);
    par[r]= -1;
    dist[r]= 0;
    maxd= 0;
    for(std::size_t i= 0; i < comp.size(); ++i) {
     const int u= comp[i];
     nb(u, [&](int v) {
      if(removed[v] || v == par[u]) return;
      par[v]= u;
      dist[v]= dist[u] + 1;
      if(dist[v] > maxd) maxd= dist[v];
      comp.push_back(v);
     });
    }
    const int total= (int)comp.size();
    // 部分木の大きさ。comp は親が先に並ぶので、逆順で足せる。
    for(int i= total - 1; i >= 0; --i) {
     const int u= comp[i];
     int s= 1;
     nb(u, [&](int v) {
      if(!removed[v] && par[v] == u) s+= sz[v];
     });
     sz[u]= s;
    }
    // 重心。どの隣を切っても残りが半分以下になる頂点。
    int c= r;
    for(int i= 0; i < total; ++i) {
     const int u= comp[i];
     int mx= total - sz[u];
     nb(u, [&](int v) {
      if(!removed[v] && par[v] == u && sz[v] > mx) mx= sz[v];
     });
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
    first[c]= -1;
    maxdc= 0;
    for(std::size_t i= 0; i < comp2.size(); ++i) {
     const int u= comp2[i];
     nb(u, [&](int v) {
      if(removed[v] || v == par2[u]) return;
      par2[v]= u;
      distc[v]= distc[u] + 1;
      first[v]= (u == c) ? v : first[u];
      if(distc[v] > maxdc) maxdc= distc[v];
      comp2.push_back(v);
     });
    }
    visit(c, pc);
    removed[c]= 1;
    nb(c, [&](int v) {
     if(!removed[v]) stk.push_back({v, c});
    });
   }
  }
 }
public:
 std::vector<int> comp, comp2, dist, distc, first;
 int maxd= 0, maxdc= 0;
 CentroidDecomposition()= default;
 // 辺の並びから。森でもよい。
 template <EdgeRange Es> CentroidDecomposition(int n_, const Es& es): n(n_) { init(), adj= adjacency_vertex(n_, es, Dir::both); }
 // 組んである隣接の CSR から。隣接を別に持っているときは、組み直さずに渡せる。
 CentroidDecomposition(int n_, const CSR<int>& adj_): n(n_), ext_adj(&adj_) {
  assert(adj_.size() == n);
  init();
 }
 // 骨格 Tree から。森でもよい。
 explicit CentroidDecomposition(const Tree& t): n(int(t.size())), ext_tree(&t) { init(); }
 int size() const { return n; }
 template <class Visit> void run(const Visit& visit) {
  if(n <= 0) return;
  assert(ext_tree || ext_adj || !adj.start.empty());  // 近傍の元 (Tree、CSR、辺の並びのどれか) が要る
  std::fill(removed.begin(), removed.end(), 0);
  stk.clear();
  if(ext_tree) run_walk(centroid_decomposition_internal::TreeNeighbors{*ext_tree}, visit);
  else if(ext_adj) run_walk(centroid_decomposition_internal::CsrNeighbors{ext_adj->start.data(), ext_adj->dat.data()}, visit);
  else run_walk(centroid_decomposition_internal::CsrNeighbors{adj.start.data(), adj.dat.data()}, visit);
 }
};
