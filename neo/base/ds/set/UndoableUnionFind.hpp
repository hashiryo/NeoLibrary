#pragma once
#include <array>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/util/Rollbackable.hpp"
// 巻き戻せる union-find。合併を大きさの大きいほうに寄せ、経路圧縮はしないので find は O(log n)。
// 履歴に積むのは {子, 合併前の p[子]} の 2 語だけで、合併を覆う unite の回数も数えない。
// 戻す先は time() が返す積んだ数で指し、rollback(t) は time() が t だったときの状態に戻す。
// 合併しなかった unite は履歴を積まないので、unite 1 回分だけ戻す undo() は持たない。
// 根は p[x] < 0 で、その絶対値が大きさ。
class UndoableUnionFind {
  std::vector<int> p;
  std::vector<std::array<int, 2>> his;
 public:
  explicit UndoableUnionFind(int n= 0): p(n, -1) { his.reserve(n); }
  [[gnu::always_inline]] int find(int x) const {
   while(p[x] >= 0) x= p[x];
   return x;
  }
  [[gnu::always_inline]] bool same(int a, int b) const { return find(a) == find(b); }
  [[gnu::always_inline]] int size(int x) const { return -p[find(x)]; }
  // 合併したら true。
  [[gnu::always_inline]] bool unite(int a, int b) {
   a= find(a), b= find(b);
   if(a == b) return false;
   if(p[a] > p[b]) std::swap(a, b);
   his.push_back({b, p[b]});
   p[a]+= p[b], p[b]= a;
   return true;
  }
  // 積んだ履歴の数。合併 1 回につき 1 増える。
  [[gnu::always_inline]] int time() const { return (int)his.size(); }
  void rollback(int t) {
   assert(0 <= t), assert(t <= (int)his.size());
   while((int)his.size() > t) {
    const auto [v, pv]= his.back();
    his.pop_back();
    p[p[v]]-= pv, p[v]= pv;
   }
  }
};
// time() と rollback(t) で戻せるので、構造の口 Rollbackable (neo/base/core/util/Rollbackable.hpp) を満たし、時間の上のセグ木 (offline_lifetimes) に渡せる。
static_assert(Rollbackable<UndoableUnionFind>);
