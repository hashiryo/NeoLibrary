#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <ranges>
#include <utility>
#include <vector>
#include "neo/base/ds/graph/EdgeRange.hpp"
// 有向グラフの、根から全頂点へ届く最小の有向全域木 (arborescence) を求める。頂点 n 個と、有向辺の並び es と、辺の番号で
// 引く重みの並び w、根 root を受ける (w[i] が辺 i の重み、辺 i は es[i] の [0] から [1] への有向辺)。es は要素を構造化束縛
// で 2 つの端点に分けられる並びなら何でもよい (EdgeRange)。多重辺、自己ループ (使わない)、重み 0 の辺があってよい。
// 重みは 0 以上で、総和が w の要素の型に収まること。
// 返すのは {総和, 選んだ辺の番号の並び} で、辺の番号は頂点の番号の順 (根を除く n - 1 個)。根から届かない頂点があるときは
// {0, {}} を返す。n が 1 なら {0, {}} (根だけの木がある)。
// 今の Library の minimum_spanning_aborescence と同じ口にしたもの (綴りは aborescence を arborescence に直した)。
//
// 中身は今の Library の写し。各頂点の入辺のうち最小のものを取り、閉路ができたら閉路を 1 頂点に縮めて繰り返す
// (Chu-Liu/Edmonds)。縮約は、頂点ごとの入辺のヒープ (辺の番号を鍵にした skew heap) を併合し、選んだ辺の重みをヒープの
// 全体から引く (遅延) ことで表す。閉路は undo できる union-find に積み、最後に逆順に戻して、縮めた頂点に選んだ辺を
// 配り直す。1 回の併合と取り出しは O(log m) の償却で、全体は O(m log n)。
namespace minimum_spanning_arborescence_internal {
// 素集合の合併。合併は大きさの大きいほうに寄せ、leader で経路を縮める。
struct UnionFind {
 std::vector<int> parent;
 explicit UnionFind(int n): parent(n, -1) {}
 int leader(int u) { return parent[u] < 0 ? u : parent[u]= leader(parent[u]); }
 [[gnu::always_inline]] bool unite(int a, int b) {
  a= leader(a), b= leader(b);
  if(a == b) return false;
  if(parent[a] > parent[b]) std::swap(a, b);
  parent[a]+= parent[b], parent[b]= a;
  return true;
 }
};
// undo できる union-find。unite のたびに時刻を 1 進め、rollback(t) で時刻 t の状態に戻す。経路を縮めないので leader は
// O(log n) 段。history の 1 つは、合併した根 v とその前の親 p と、その記録が受け持つ unite の回数を持つ (続けて失敗した
// unite は、直前の記録の回数を増やす)。
struct UnionFindUndoable {
 std::vector<int> parent;
 std::vector<std::array<int, 3>> history;
 int now;
 explicit UnionFindUndoable(int n): parent(n, -1), history{{-1, -1, 1}}, now(0) { history.reserve(n + 1); }
 int leader(int u) const { return parent[u] < 0 ? u : leader(parent[u]); }
 [[gnu::always_inline]] bool unite(int a, int b) {
  ++now;
  a= leader(a), b= leader(b);
  if(a == b) {
   ++history.back()[2];
   return false;
  }
  if(parent[a] > parent[b]) std::swap(a, b);
  history.push_back({b, parent[b], 1});
  parent[a]+= parent[b], parent[b]= a;
  return true;
 }
 [[gnu::always_inline]] bool connected(int a, int b) const { return leader(a) == leader(b); }
 [[gnu::always_inline]] int time() const { return now; }
 void rollback(int t) {
  assert(0 <= t && t <= now);
  if(t == now) return;
  for(;;) {
   auto& [v, p, cnt]= history.back();
   now-= cnt;
   if(now < t) {
    cnt= t - now, now= t;
    break;
   }
   parent[parent[v]]-= p, parent[v]= p, history.pop_back();
  }
 }
};
// 辺の番号を鍵にした、併合できるヒープ (skew heap)。鍵 key[e] と、子へまだ配っていない減算 lazy[e] を持ち、根から下りる
// ときに配る。頂点ごとに、その頂点へ入る辺のヒープを持つ。根は -1 で、辺の番号は 0 以上。
template <class Cost> class Heap {
 public:
  explicit Heap(std::vector<Cost> key): key_(std::move(key)), lazy_(key_.size(), 0), child_(key_.size(), {-1, -1}) {}
  [[gnu::always_inline]] Cost key(int e) const { return key_[e]; }
  // 根の辺 e の重みを x だけ引く。子へは x を遅延で持つ (全体から x を引くのと同じ)。
  [[gnu::always_inline]] void apply(int e, Cost x) {
   key_[e]-= x, lazy_[e]+= x;
  }
  int merge(int a, int b) {
   if(a < 0) return b;
   if(b < 0) return a;
   if(key_[b] < key_[a]) std::swap(a, b);
   push_down(a);
   const auto [l, r]= child_[a];
   child_[a]= {merge(r, b), l};
   return a;
  }
  // 根を取り除き、部分木を併合した根を返す。
  int pop(int a) {
   push_down(a);
   return merge(child_[a][0], child_[a][1]);
  }
 private:
  [[gnu::always_inline]] void push_down(int e) {
   if(const Cost x= lazy_[e]; x != 0) {
    const auto [l, r]= child_[e];
    if(l >= 0) apply(l, x);
    if(r >= 0) apply(r, x);
    lazy_[e]= 0;
   }
  }
  std::vector<Cost> key_, lazy_;
  std::vector<std::array<int, 2>> child_;
};
}  // namespace minimum_spanning_arborescence_internal
template <EdgeRange Es, class Ws> std::pair<std::ranges::range_value_t<Ws>, std::vector<int>> minimum_spanning_arborescence(int n, const Es& es, const Ws& w, int root) {
 using Cost= std::ranges::range_value_t<Ws>;
 namespace internal= minimum_spanning_arborescence_internal;
 assert(es.size() == w.size());
 assert(0 <= root && root < n);
 const int m= (int)es.size();
 auto source= [&](int e) {
  const auto& [s, d]= es[e];
  return (int)s;
 };
 auto dest= [&](int e) {
  const auto& [s, d]= es[e];
  return (int)d;
 };
 internal::Heap<Cost> heap(std::vector<Cost>(w.begin(), w.end()));
 std::vector<int> top(n, -1), pick(n, -1);
 std::vector<std::pair<int, int>> cycles;  // 閉路ごとの (そのとき選んだ辺, 縮める前の時刻)
 for(int i= m; i--;) {
  const auto& [s, d]= es[i];
  if(s == d) continue;  // 自己ループは全域木に入らない
  top[d]= heap.merge(top[d], i);
 }
 internal::UnionFind uf(n);
 internal::UnionFindUndoable uf2(n);
 Cost sum= 0;
 for(int i= n; i--;) {
  if(i == root) continue;
  for(int v= i;;) {
   if(top[v] < 0) return {Cost{}, std::vector<int>{}};
   const int e= top[v];
   int x= uf2.leader(source(e));
   pick[v]= e;
   const Cost key= heap.key(e);
   sum+= key, heap.apply(e, key);
   if(uf.unite(v, x)) break;
   const int t= uf2.time();
   int r= -1;
   for(; uf2.unite(v, x); v= r, x= uf2.leader(source(pick[x]))) {
    r= uf2.leader(v);
    top[r]= heap.merge(top[v], top[x]);
   }
   cycles.emplace_back(pick[v], t);
   while(top[v] >= 0 && uf2.connected(v, source(top[v]))) top[v]= heap.pop(top[v]);
  }
 }
 for(auto it= cycles.rbegin(); it != cycles.rend(); ++it) {
  const auto [e, t]= *it;
  const int r= uf2.leader(dest(e));
  uf2.rollback(t);
  const int v= uf2.leader(dest(pick[r]));
  pick[v]= std::exchange(pick[r], e);
 }
 pick.erase(pick.begin() + root);
 return {sum, std::move(pick)};
}
