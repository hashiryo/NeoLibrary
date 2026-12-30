#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 疎なグラフ (n 頂点、辺の並び es) の最大独立集合を 1 つ返す (branch-and-reduce)。
// 頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)。自己ループは無視し、多重辺は 1 本として扱う。
// 端点は 0 以上 n 未満であることを前提にし、外れていれば assert で止まる。n = 0 なら空の列を返す。
// 返す頂点の並びは選んだ順で、番号の昇順ではない (clique.hpp の max_independent_set と同じ)。最大独立集合は複数あり、そのうちの 1 つを返す。
// 還元 (各節で適用できるものがなくなるまで繰り返す):
// - 次数 0: その頂点を解に入れて除く。
// - 次数 1: 次数 1 の頂点 v を解に入れ、その隣 u と共に除く (v を含む最大独立集合がある)。
// - 次数 2: 隣の 2 頂点 u, w が隣り合うなら三角形なので v を解に入れ N[v] を除く。隣り合わないなら
//   folding で {u, v, w} を新しい頂点 v' に畳む (N(v') = (N(u) ∪ N(w)) \ {u, v, w})。最大独立集合の大きさは 1 増える。
//   復元は、v' が解に入っていれば u と w を、入っていなければ v を解に戻す。
// - 次数 4 以下で、隣の次数の和が 256 以下の N(v) がクリークな頂点 (simplicial) は、v を解に入れ N[v] を除く。
// - domination: 隣り合う u, v で N[u] ⊆ N[v] (閉近傍) なら v を除く。
// - unconfined: Akiba–Iwata の定義で v が unconfined なら v を除く (1 回の判定の走査が 20000 を超えたら confined とみなす)。
// 分枝: 残ったグラフを連結成分に分け、成分ごとに独立に解いて足し合わせる。1 つの成分なら最大次数の頂点 v で
// 「v を解に入れる (N[v] を除く)」と「v を除く」の 2 つに分枝し、両方を解いて大きいほうを返す。上界による枝刈りは入れていない。
// 時間は最悪で指数時間で、1 節の還元の手数は頂点の次数と辺の本数に比例する。作業領域は隣接リスト O(n + m) (畳み込みで作った頂点と、
// 除いた頂点の隣接に残る死んだ番号を含む) と、操作の取り消し用の記録、探索の深さごとの頂点の列と解の列である。
// 疎で n が大きいグラフ向けに作った。clique.hpp の max_independent_set は、二部でなく、n が大きいか辺の少ないグラフ
// (平均次数 4 以下、または n >= 4096 で辺の密度 1% 以下) でこの関数を使う。密なグラフでは補グラフの最大クリークで解くほうが速い。
// 次数 2 の畳み込みは新しい頂点の隣接を N(u) ∪ N(w) から作るので、次数の大きい頂点どうしを畳むと作業領域と手数が増える。

namespace sparse_independent_set_internal {
struct FoldRecord {
 int u, v, w, nv;
};
struct Op {
 int type;
 int a, b;
};
class Solver {
 static constexpr int OP_DEL= 0, OP_NEWV= 1, OP_EDGE= 2, OP_SELECT= 3, OP_FOLD= 4;
 std::vector<std::vector<int>> adj;
 std::vector<int> deg;
 std::vector<char> alive;
 std::vector<unsigned> mk1, mk2, mk3, qmark;
 unsigned stamp= 0;
 std::vector<Op> log;
 std::vector<int> selected;
 std::vector<FoldRecord> folds;
 std::vector<int> fold_nb;
 inline void next_stamp() {
  ++stamp;
  if(stamp == 0) {
   std::fill(mk1.begin(), mk1.end(), 0);
   std::fill(mk2.begin(), mk2.end(), 0);
   std::fill(mk3.begin(), mk3.end(), 0);
   std::fill(qmark.begin(), qmark.end(), 0);
   stamp= 1;
  }
 }
 void del(int v) {
  assert(alive[v]);
  for(int u: adj[v]) if(alive[u]) --deg[u];
  alive[v]= 0;
  log.push_back({OP_DEL, v, 0});
 }
 void select(int v) {
  selected.push_back(v);
  log.push_back({OP_SELECT, 0, 0});
 }

 void rollback(std::size_t snap) {
  while(log.size() > snap) {
   const Op op= log.back();
   log.pop_back();
   if(op.type == OP_DEL) {
    const int v= op.a;
    alive[v]= 1;
    for(int u: adj[v]) if(alive[u]) ++deg[u];
   } else if(op.type == OP_NEWV) {
    adj.pop_back(), deg.pop_back(), alive.pop_back(), mk1.pop_back(), mk2.pop_back(), mk3.pop_back(), qmark.pop_back();
   } else if(op.type == OP_EDGE) {
    assert(!adj[op.a].empty() && adj[op.a].back() == op.b);
    assert(!adj[op.b].empty() && adj[op.b].back() == op.a);
    adj[op.a].pop_back(), adj[op.b].pop_back();
    --deg[op.a], --deg[op.b];
   } else if(op.type == OP_SELECT) {
    selected.pop_back();
   } else {
    folds.pop_back();
   }
  }
 }
 [[gnu::always_inline]] bool adjacent(int u, int v) const {
  if(adj[u].size() > adj[v].size()) std::swap(u, v);
  for(int x: adj[u])
   if(x == v) return true;
  return false;
 }
 bool is_clique_neighbors(int v, int d) {
  int nb[4];
  int k= 0;
  for(int x: adj[v]) if(alive[x]) { if(k >= d) return false; nb[k++]= x; }
  if(k != d) return false;
  int sumdeg= 0;
  for(int i= 0; i < d; ++i) {
   sumdeg+= deg[nb[i]];
   if(sumdeg > 256) return false;
  }
  for(int i= 0; i < d; ++i) {
   next_stamp();
   const unsigned st= stamp;
   for(int x: adj[nb[i]]) if(alive[x]) mk1[x]= st;
   for(int j= i + 1; j < d; ++j)
    if(mk1[nb[j]] != st) return false;
  }
  return true;
 }
 template <class Push>
 bool try_domination(int v, Push&& push) {
  next_stamp();
  const unsigned st= stamp;
  for(int x: adj[v]) if(alive[x]) mk1[x]= st;
  for(int u: adj[v]) {
   if(!alive[u] || deg[u] > deg[v]) continue;
   bool ok= true;
   for(int x: adj[u]) if(alive[x] && x != v) {
    if(mk1[x] != st) { ok= false; break; }
   }
   if(ok) {
    for(int x: adj[v]) if(alive[x]) push(x);
    del(v);
    return true;
   }
  }
  return false;
 }
 bool is_unconfined(int v) {
  next_stamp();
  const unsigned stS= stamp;
  next_stamp();
  const unsigned stNS= stamp;
  auto addS=[&](int x) {
   mk1[x]= stS;
   if(mk2[x] != stNS) {
    mk2[x]= stNS;
    for(int y: adj[x]) if(alive[y]) mk2[y]= stNS;
   }
  };
  addS(v);
  for(int y: adj[v]) if(alive[y]) mk2[y]= stNS;
  std::vector<int> S;
  S.push_back(v);
  long long budget= 20000;
  for(;;) {
   next_stamp();
   const unsigned stC= stamp;
   int best_out= 1 << 30, best_w= -1;
   bool any= false;
   for(int s: S) {
    for(int u: adj[s]) {
     if(!alive[u] || mk3[u] == stC) continue;
     mk3[u]= stC;
     if((budget -= deg[u] + 1) < 0) return false;
     int cntS= 0, cntOut= 0, w= -1;
     for(int x: adj[u]) if(alive[x]) {
      if(mk1[x] == stS) {
       if(++cntS > 1) break;
      } else if(mk2[x] != stNS) {
       ++cntOut, w= x;
      }
     }
     if(cntS != 1) continue;
     any= true;
     if(cntOut < best_out) {
      best_out= cntOut, best_w= w;
      if(best_out == 0) return true;
     }
    }
   }
   if(!any) return false;
   if(best_out == 1) {
    S.push_back(best_w);
    addS(best_w);
    continue;
   }
   return false;
  }
 }
 template <class Push>
 void fold(int u, int v, int w, Push&& push) {
  const int nv= int(adj.size());
  folds.push_back({u, v, w, nv});
  log.push_back({OP_FOLD, 0, 0});
  del(u), del(v), del(w);
  // 新しい頂点 v' の隣接は (N(u) ∪ N(w)) のうち残っている頂点。重複を除いて集める。
  next_stamp();
  const unsigned st= stamp;
  fold_nb.clear();
  for(int x: adj[u]) if(alive[x] && mk1[x] != st) mk1[x]= st, fold_nb.push_back(x);
  for(int x: adj[w]) if(alive[x] && mk1[x] != st) mk1[x]= st, fold_nb.push_back(x);
  adj.emplace_back();
  adj.back().reserve(fold_nb.size());
  deg.push_back(0);
  alive.push_back(1);
  mk1.push_back(0), mk2.push_back(0), mk3.push_back(0), qmark.push_back(0);
  log.push_back({OP_NEWV, 0, 0});
  for(int x: fold_nb) {
   adj[nv].push_back(x);
   adj[x].push_back(nv);
   ++deg[nv], ++deg[x];
   log.push_back({OP_EDGE, nv, x});
   push(x);
  }
  push(nv);
 }
 void reduce(const std::vector<int>& verts) {
  std::vector<int> small, big;
  small.reserve(64), big.reserve(64);
  next_stamp();
  const unsigned qst= stamp;
  auto push=[&](int x) {
   if(!alive[x] || qmark[x] == qst) return;
   qmark[x]= qst;
   if(deg[x] <= 2) small.push_back(x);
   else big.push_back(x);
  };
  for(int v: verts) if(alive[v]) push(v);
  while(!small.empty() || !big.empty()) {
   int v;
   if(!small.empty()) {
    v= small.back();
    small.pop_back();
    if(!alive[v]) continue;
    qmark[v]= 0;
    if(deg[v] > 2) { push(v); continue; }
   } else {
    v= big.back();
    big.pop_back();
    if(!alive[v]) continue;
    qmark[v]= 0;
    if(deg[v] <= 2) { push(v); continue; }
   }
   const int d= deg[v];
   if(d == 0) {
    select(v);
    del(v);
    continue;
   }
   if(d == 1) {
    int u= -1;
    for(int x: adj[v]) if(alive[x]) { u= x; break; }
    assert(u >= 0);
    select(v);
    for(int x: adj[u]) if(alive[x] && x != v) push(x);
    del(v), del(u);
    continue;
   }
   if(d == 2) {
    int u= -1, w= -1;
    for(int x: adj[v]) if(alive[x]) {
     if(u < 0) u= x;
     else { w= x; break; }
    }
    assert(u >= 0 && w >= 0);
    if(adjacent(u, w)) {
      select(v);
     for(int x: adj[u]) if(alive[x] && x != v && x != w) push(x);
     for(int x: adj[w]) if(alive[x] && x != v && x != u) push(x);
     del(v), del(u), del(w);
    } else {
      fold(u, v, w, push);
    }
    continue;
   }
   if(d <= 4 && is_clique_neighbors(v, d)) {
    select(v);
    int nbrs[4];
    int k= 0;
    for(int x: adj[v]) if(alive[x]) nbrs[k++]= x;
    for(int i= 0; i < k; ++i)
     for(int y: adj[nbrs[i]]) if(alive[y] && y != v) push(y);
    del(v);
    for(int i= 0; i < k; ++i) del(nbrs[i]);
    continue;
   }
   if(try_domination(v, push)) { continue; }
   if(is_unconfined(v)) {
    for(int x: adj[v]) if(alive[x]) push(x);
    del(v);
    continue;
   }
  }
 }
 std::vector<int> solve(const std::vector<int>& verts) {
  const int entry_n= int(adj.size());
  const std::size_t snap= log.size();
  const std::size_t sel_base= selected.size();
  const std::size_t fold_base= folds.size();
  reduce(verts);
  std::vector<int> active;
  active.reserve(verts.size());
  for(int v: verts) if(alive[v]) active.push_back(v);
  for(int v= entry_n; v < int(adj.size()); ++v) if(alive[v]) active.push_back(v);
  std::vector<int> child_sol;
  if(!active.empty()) {
   // 連結成分に分ける。
   next_stamp();
   const unsigned vis= stamp;
   std::vector<int> comp;
   comp.push_back(active[0]);
   mk3[active[0]]= vis;
   for(std::size_t i= 0; i < comp.size(); ++i) {
    const int v= comp[i];
    for(int u: adj[v]) if(alive[u] && mk3[u] != vis) {
     mk3[u]= vis;
     comp.push_back(u);
    }
   }
   if(comp.size() == active.size()) {
    // 1 つの連結成分。最大次数の頂点で分枝する。
    int bv= active[0];
    for(int v: active)
     if(deg[v] > deg[bv] || (deg[v] == deg[bv] && v < bv)) bv= v;
    const std::size_t sA= log.size();
    select(bv);
    for(int u: adj[bv]) if(alive[u]) del(u);
    del(bv);
    child_sol= solve(active);
    child_sol.push_back(bv);
    rollback(sA);
    const std::size_t sB= log.size();
    del(bv);
    auto solB= solve(active);
    rollback(sB);
    if(solB.size() > child_sol.size()) child_sol= std::move(solB);
   } else {
    std::vector<std::vector<int>> all;
    all.push_back(std::move(comp));
    for(int v: active) if(mk3[v] != vis) {
     std::vector<int> c;
     c.push_back(v);
     mk3[v]= vis;
     for(std::size_t i= 0; i < c.size(); ++i) {
      const int x= c[i];
      for(int u: adj[x]) if(alive[u] && mk3[u] != vis) {
       mk3[u]= vis;
       c.push_back(u);
      }
     }
     all.push_back(std::move(c));
    }
    for(auto& c: all) {
     auto s= solve(c);
     child_sol.insert(child_sol.end(), s.begin(), s.end());
    }
   }
  }
  std::vector<int> res;
  next_stamp();
  const unsigned mst= stamp;
  std::vector<int> touched;
  auto set_mark=[&](int id) {
   if(mk1[id] != mst) {
    mk1[id]= mst;
    touched.push_back(id);
   }
  };
  for(std::size_t i= sel_base; i < selected.size(); ++i) set_mark(selected[i]);
  for(int id: child_sol) set_mark(id);
  for(std::size_t i= folds.size(); i > fold_base;) {
   --i;
   const FoldRecord f= folds[i];
   if(mk1[f.nv] == mst) {
    mk1[f.nv]= 0;
    set_mark(f.u), set_mark(f.w);
   } else {
    set_mark(f.v);
   }
  }
  for(int id: touched)
   if(mk1[id] == mst && id < entry_n) res.push_back(id);
  rollback(snap);
  return res;
 }
public:
 Solver(std::vector<std::vector<int>>&& adj_) : adj(std::move(adj_)) {
  const int n= int(adj.size());
  deg.resize(n);
  for(int v= 0; v < n; ++v) deg[v]= int(adj[v].size());
  alive.assign(n, 1);
  mk1.assign(n, 0), mk2.assign(n, 0), mk3.assign(n, 0), qmark.assign(n, 0);
 }
 std::vector<int> run() {
  if(adj.empty()) return {};
  std::vector<int> all(adj.size());
  for(int i= 0; i < int(adj.size()); ++i) all[i]= i;
  return solve(all);
 }
};
}  // namespace sparse_independent_set_internal

template <EdgeRange Es>
std::vector<int> max_independent_set_sparse(int n, const Es& es) {
 assert(n >= 0);
 std::vector<std::vector<int>> adj(n);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  const int a= int(a0), b= int(b0);
  assert(0 <= a && a < n && 0 <= b && b < n);
  if(a == b) continue;
  adj[a].push_back(b);
  adj[b].push_back(a);
 }
 for(int v= 0; v < n; ++v) {
  auto& row= adj[v];
  std::sort(row.begin(), row.end());
  row.erase(std::unique(row.begin(), row.end()), row.end());
 }
 sparse_independent_set_internal::Solver solver(std::move(adj));
 return solver.run();
}
