#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 大きさが k 以下の feedback vertex set を 1 つ求める (FPT、パラメータ k)。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の
// 並び (EdgeRange)。feedback vertex set (FVS) とは、その頂点をすべて除くと残りのグラフがサイクルを持たなくなる (森になる)
// 頂点の集合。大きさが k 以下の FVS があれば、その頂点の番号の列を返す (選んだ順で、昇順ではない)。無ければ std::nullopt。
// - 自己ループ (u == v) は無視し、多重辺は 1 本として扱う。端点が 0 <= v < n の外なら assert で止まる。
// - k < 0 なら std::nullopt。n = 0 や辺が 1 本も無ければ k >= 0 で空の列。森なら空の列 (森に FVS は要らない)。
// 算法は分枝と還元。根から次の規則を順に当てる。
// - 次数 0 と 1 の頂点を外す (どのサイクルにも属さない)。
// - 次数 2 の頂点 v (隣 u, w) は、u と w が隣り合っていなければ縮約する (v を消し、辺 {u, w} を張る)。
//   v を含む FVS は v を u に取り替えた同じ大きさの FVS に直せるので、v を含まない同じ大きさの FVS がある。
// - 次数 2 の頂点 v の隣 u, w が隣り合っていれば (三角形 u-v-w)、u を取る枝と w を取る枝の 2 分枝にする。
//   v を含まない FVS があり、そのとき u か w のどちらかは FVS に入る。
// - 還元のあとに残ったグラフは最小次数が 3 以上で、サイクルが残っている。短いサイクルを BFS で探し、その頂点ごとに
//   「その頂点を集合に入れてグラフから除く」分枝をたどる。枝は次数の大きい頂点から試す。
// - 根では、互いに頂点を共有しないサイクルを貪欲に集め、k + 1 本見つかったら std::nullopt を返す (下界)。
// - 残った頂点の数が予算より 2 つ以下しか多くなければ、残った頂点から 2 つを残してすべて選ぶ。
// 時間は、辺の重複を落とす並べ替えに O(m log m)、根の還元と下界に O(k (n + m))、分枝の各節の還元とサイクル探索に
// 最悪 O(n + m)。分枝の木の節の数は、長さ L のサイクルの分枝をたどると最悪 L^k (L は還元のあとに見つかるサイクルの長さで
// L <= n)。次数 2 の頂点を含む三角形の分枝は 2 本なので、その形だけなら 2^k。作業領域は O(n + m)、再帰の深さは k 段。
// k の上限は置かず assert もしない。目安は k <= 12 ほどで、k が大きくても正しい答えを返す (時間は分枝の木の大きさに従う)。
namespace bounded_feedback_vertex_set_internal {
// 辺の追加・削除と頂点の削除を記録して戻せる、単純無向グラフ。隣接は辺 id の列 (inc) で、辺の削除は位置 (pu, pv) を
// 使って O(1) で swap-pop する。辺を消したら id は空きに入れ、新しい辺で使い回す。隣り合うかの判定は、隣接の列の
// 短いほうを走査する。頂点を消すときは、その頂点の辺を全部消してから活っている頂点の列 (actives) から外す。
struct DynamicGraph {
 int n= 0;
 std::vector<std::vector<int>> inc;
 std::vector<int> eu, ev, pu, pv, free_e;
 std::vector<char> vact;
 std::vector<int> actives, apos;
 // 取り消しの記録。b == -1 なら辺 a の追加 (戻すときは辺 a を外す)、b == -2 なら頂点 a の削除 (戻すときは
 // 活る)、b >= 0 なら辺 (a, b) の削除 (戻すときは辺を張り直す)。
 struct Op {
  int a, b;
 };
 std::vector<Op> log;
 bool record= true;
 int other_end(int e, int v) const { return eu[e] == v ? ev[e] : eu[e]; }
 void init(int n_) {
  n= n_;
  inc.assign(n, {});
  vact.assign(n, 1);
  actives.resize(n);
  apos.resize(n);
  for(int v= 0; v < n; ++v) actives[v]= v, apos[v]= v;
 }
 int alloc_edge(int u, int v) {
  int e;
  if(!free_e.empty()) e= free_e.back(), free_e.pop_back(), eu[e]= u, ev[e]= v;
  else e= int(eu.size()), eu.push_back(u), ev.push_back(v), pu.push_back(0), pv.push_back(0);
  pu[e]= int(inc[u].size()), inc[u].push_back(e);
  pv[e]= int(inc[v].size()), inc[v].push_back(e);
  return e;
 }
 void unlink_edge(int e) {
  const int u= eu[e], v= ev[e];
  {
   const int p= pu[e], last= inc[u].back();
   inc[u][p]= last;
   if(last != e) {
    if(eu[last] == u) pu[last]= p;
    else pv[last]= p;
   }
   inc[u].pop_back();
  }
  {
   const int p= pv[e], last= inc[v].back();
   inc[v][p]= last;
   if(last != e) {
    if(eu[last] == v) pu[last]= p;
    else pv[last]= p;
   }
   inc[v].pop_back();
  }
  free_e.push_back(e);
 }
 void add_edge_logged(int u, int v) {
  const int e= alloc_edge(u, v);
  if(record) log.push_back({e, -1});
 }
 void remove_edge_logged(int e) {
  const int u= eu[e], v= ev[e];
  unlink_edge(e);
  if(record) log.push_back({u, v});
 }
 void deactivate_logged(int v) {
  vact[v]= 0;
  const int p= apos[v], last= actives.back();
  actives[p]= last, apos[last]= p;
  actives.pop_back();
  if(record) log.push_back({v, -2});
 }
 void delete_vertex_logged(int v) {
  while(!inc[v].empty()) remove_edge_logged(inc[v].back());
  deactivate_logged(v);
 }
 void undo(std::size_t to) {
  while(log.size() > to) {
   const Op op= log.back();
   log.pop_back();
   if(op.b == -1) unlink_edge(op.a);
   else if(op.b == -2) {
    const int v= op.a;
    vact[v]= 1;
    apos[v]= int(actives.size());
    actives.push_back(v);
   } else alloc_edge(op.a, op.b);
  }
 }
 bool adjacent(int u, int v) const {
  if(inc[u].size() > inc[v].size()) std::swap(u, v);
  for(const int e: inc[u])
   if(other_end(e, u) == v) return true;
  return false;
 }
 void collect_neighbors(int v, std::vector<int>& out) const {
  for(const int e: inc[v]) out.push_back(other_end(e, v));
 }
};
struct Solver {
 DynamicGraph g;
 std::vector<int> chosen;
 std::vector<int> mark, par, dist, bfsq;
 int stamp= 0;
 std::vector<int> amark;
 int stamp2= 0;
 std::vector<int> bmark;
 int bstamp= 0;
 std::vector<int> vmark;
 int vstamp= 0;
 // 還元の合図と分岐の頂点を積む共有の列。head から先がまだ見ていない項目。枝を試すときは、その枝で積んだ項目を
 // 戻す (resize) ことで、枝の失敗のあとに続きから再開できる。
 std::vector<int> work;
 // BFS 木の 2 頂点 x, y を結ぶ非木辺から、単純なサイクルの頂点の列を作る (LCA で共通の祖先より上を落とす)。
 std::vector<int> reconstruct(int x, int y) {
  ++stamp2;
  for(int z= x; z != -1; z= par[z]) amark[z]= stamp2;
  std::vector<int> tail;
  int z= y;
  while(amark[z] != stamp2) tail.push_back(z), z= par[z];
  const int lca= z;
  std::vector<int> cyc;
  for(int w= x; w != lca; w= par[w]) cyc.push_back(w);
  cyc.push_back(lca);
  for(int i= int(tail.size()) - 1; i >= 0; --i) cyc.push_back(tail[i]);
  return cyc;
 }
 // start から深さ depth_limit まで (dist < depth_limit の頂点だけ広げる) BFS し、出会った非木辺から最短のサイクルを返す。
 // 辺を見た回数が work_cap を超えたらその時点で打ち切り、aborted を立てる (見つかっていればそのサイクルを返す)。
 std::vector<int> bfs_cycle(int start, int depth_limit, int work_cap, bool& aborted) {
  aborted= false;
  ++stamp;
  bfsq.clear();
  mark[start]= stamp, par[start]= -1, dist[start]= 0;
  bfsq.push_back(start);
  int head= 0, work_cnt= 0, best_len= INT32_MAX, bx= -1, by= -1;
  while(head < int(bfsq.size())) {
   const int x= bfsq[head++];
   if(dist[x] >= depth_limit) continue;
   for(const int e: g.inc[x]) {
    if(++work_cnt > work_cap) {
     aborted= true;
     break;
    }
    const int y= g.other_end(e, x);
    if(mark[y] != stamp) {
     mark[y]= stamp, par[y]= x, dist[y]= dist[x] + 1;
     bfsq.push_back(y);
    } else if(par[x] != y && par[y] != x) {
     const int len= dist[x] + dist[y] + 1;
     if(len < best_len) best_len= len, bx= x, by= y;
    }
   }
   if(aborted) break;
  }
  if(bx == -1) return {};
  return reconstruct(bx, by);
 }
 // 還元のあとのグラフ (最小次数が 3 以上) から短いサイクルを 1 つ探す。まず活っている頂点から 24 個を等間隔に取り、
 // 次数の小さい 6 個を始点に、浅い BFS (深さ 2 と 4、辺を見る回数に上限) で短いサイクルを探す。見つからなければ
 // 始点からの上限なしの BFS に落ちる (最小次数が 3 以上なのでサイクルは必ずある)。
 std::vector<int> find_short_cycle() {
  const int A= int(g.actives.size());
  int cand[24], nc= 0;
  if(A <= 24) {
   for(int i= 0; i < A; ++i) cand[nc++]= g.actives[i];
  } else {
   for(int i= 0; i < 24; ++i) cand[nc++]= g.actives[int((long long)i * (A - 1) / 23)];
  }
  std::sort(cand, cand + nc, [&](int a, int b) {
   const std::size_t da= g.inc[a].size(), db= g.inc[b].size();
   return da != db ? da < db : a < b;
  });
  int starts[6], ns= 0;
  for(int i= 0; i < nc && ns < 6; ++i) {
   bool dup= false;
   for(int j= 0; j < ns; ++j)
    if(starts[j] == cand[i]) dup= true;
   if(!dup) starts[ns++]= cand[i];
  }
  const int depths[]= {2, 4};
  const int caps[]= {1024, 4096};
  for(int tier= 0; tier < 2; ++tier) {
   std::vector<int> best;
   for(int i= 0; i < ns; ++i) {
    if(!best.empty() && best.size() <= 3) break;
    bool aborted= false;
    std::vector<int> c= bfs_cycle(starts[i], depths[tier], caps[tier], aborted);
    if(!c.empty() && (best.empty() || c.size() < best.size())) best= std::move(c);
   }
   if(!best.empty()) return best;
  }
  bool aborted= false;
  std::vector<int> c= bfs_cycle(starts[0], g.n + 1, INT32_MAX / 2, aborted);
  if(!c.empty()) return c;
  for(int i= 1; i < ns; ++i) {
   c= bfs_cycle(starts[i], g.n + 1, INT32_MAX / 2, aborted);
   if(!c.empty()) return c;
  }
  return {};
 }
 // 互いに頂点を共有しないサイクルを貪欲に集め、budget + 1 本集まったら true を返す (そのとき FVS は budget 個を超える)。
 std::vector<int> find_cycle_avoiding() {
  ++vstamp;
  for(const int start: g.actives) {
   if(bmark[start] == bstamp || vmark[start] == vstamp) continue;
   ++stamp;
   bfsq.clear();
   mark[start]= stamp, par[start]= -1, dist[start]= 0, vmark[start]= vstamp;
   bfsq.push_back(start);
   int head= 0;
   while(head < int(bfsq.size())) {
    const int x= bfsq[head++];
    for(const int e: g.inc[x]) {
     const int y= g.other_end(e, x);
     if(bmark[y] == bstamp) continue;
     if(mark[y] != stamp) {
      mark[y]= stamp, par[y]= x, dist[y]= dist[x] + 1, vmark[y]= vstamp;
      bfsq.push_back(y);
     } else if(par[x] != y && par[y] != x) {
      return reconstruct(x, y);
     }
    }
   }
  }
  return {};
 }
 bool packing_exceeds(int budget) {
  ++bstamp;
  int found= 0;
  while(true) {
   std::vector<int> cyc= find_cycle_avoiding();
   if(cyc.empty()) break;
   if(++found > budget) return true;
   for(const int v: cyc) bmark[v]= bstamp;
  }
  return false;
 }
 // work の head から先を見て還元を進め、分岐する。見つかったら true で、chosen に答える頂点が積まれている。
 // 失敗して戻るときは、この呼び出しで進めた work と g の変更 (log0 より先) を戻す。
 bool dfs(int budget, std::size_t head, bool root) {
  const std::size_t log0= g.log.size();
  const std::size_t w0= work.size();
  g.record= !root;
  while(head < work.size()) {
   const int v= work[head++];
   if(!g.vact[v]) continue;
   const int d= int(g.inc[v].size());
   if(d <= 1) {
    const int nb= d == 1 ? g.other_end(g.inc[v][0], v) : -1;
    g.delete_vertex_logged(v);
    if(nb != -1 && g.vact[nb]) work.push_back(nb);
   } else if(d == 2) {
    const int u= g.other_end(g.inc[v][0], v);
    const int w= g.other_end(g.inc[v][1], v);
    if(g.adjacent(u, w)) {
     // 三角形 u-v-w は u を取るか w を取るかで 2 分枝する。次数の大きいほうを先に試す。
     if(budget == 0) {
      work.resize(w0), g.undo(log0);
      return false;
     }
     int first= u, second= w;
     if(g.inc[first].size() < g.inc[second].size()) std::swap(first, second);
     g.record= true;
     for(const int pick: {first, second}) {
      const std::size_t logb= g.log.size();
      const std::size_t wb= work.size();
      chosen.push_back(pick);
      for(const int e: g.inc[pick]) work.push_back(g.other_end(e, pick));
      g.delete_vertex_logged(pick);
      if(dfs(budget - 1, head, false)) return true;
      chosen.pop_back();
      work.resize(wb);
      g.undo(logb);
     }
     work.resize(w0), g.undo(log0);
     return false;
    } else {
     g.delete_vertex_logged(v);
     g.add_edge_logged(u, w);
     work.push_back(u);
     work.push_back(w);
    }
   }
  }
  g.record= true;
  // 残った頂点はすべて次数が 3 以上。頂点が残っていればサイクルがある。
  const int A= int(g.actives.size());
  if(A == 0) return true;
  if(budget == 0) {
   work.resize(w0), g.undo(log0);
   return false;
  }
  if(budget >= A - 2) {
   for(int i= 0; i < A - 2; ++i) chosen.push_back(g.actives[i]);
   return true;
  }
  if(root && packing_exceeds(budget)) {
   work.resize(w0), g.undo(log0);
   return false;
  }
  std::vector<int> cyc= find_short_cycle();
  std::sort(cyc.begin(), cyc.end(), [&](int a, int b) {
   return g.inc[a].size() != g.inc[b].size() ? g.inc[a].size() > g.inc[b].size() : a < b;
  });
  for(const int pick: cyc) {
   const std::size_t logb= g.log.size();
   const std::size_t wb= work.size();
   chosen.push_back(pick);
   for(const int e: g.inc[pick]) work.push_back(g.other_end(e, pick));
   g.delete_vertex_logged(pick);
   if(dfs(budget - 1, head, false)) return true;
   chosen.pop_back();
   work.resize(wb);
   g.undo(logb);
  }
  work.resize(w0), g.undo(log0);
  return false;
 }
 bool run(int k) {
  chosen.clear();
  work.clear();
  mark.assign(g.n, 0), par.assign(g.n, -1), dist.assign(g.n, 0);
  amark.assign(g.n, 0), bmark.assign(g.n, 0), vmark.assign(g.n, 0);
  work.reserve(g.n + 64);
  for(int v= 0; v < g.n; ++v)
   if(g.inc[v].size() <= 2) work.push_back(v);
  if(!dfs(k, 0, true)) return false;
  return true;
 }
};
}  // namespace bounded_feedback_vertex_set_internal
template <EdgeRange Es> inline std::optional<std::vector<int>> bounded_feedback_vertex_set(int n, const Es& es, int k) {
 assert(n >= 0);
 // 自己ループを飛ばし、多重辺を 1 本にまとめる。ここで端点の範囲を確かめる。
 std::vector<uint64_t> keys;
 keys.reserve(es.size());
 for(auto [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v) continue;
  if(u > v) std::swap(u, v);
  keys.push_back((uint64_t(uint32_t(u)) << 32) | uint64_t(uint32_t(v)));
 }
 if(k < 0) return std::nullopt;
 if(keys.empty()) return std::vector<int>{};
 std::sort(keys.begin(), keys.end());
 keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
 bounded_feedback_vertex_set_internal::Solver solver;
 solver.g.init(n);
 {
  std::vector<int> deg(n, 0);
  for(const uint64_t ky: keys) ++deg[int(ky >> 32)], ++deg[int(ky & 0xffffffffULL)];
  for(int v= 0; v < n; ++v) solver.g.inc[v].reserve(deg[v]);
  for(const uint64_t ky: keys) solver.g.alloc_edge(int(ky >> 32), int(ky & 0xffffffffULL));
 }
 if(!solver.run(k)) return std::nullopt;
 return solver.chosen;
}
