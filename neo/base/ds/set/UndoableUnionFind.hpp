#pragma once
#include <array>
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/util/Rollbackable.hpp"
// 巻き戻せる union-find。合併を大きさの大きいほうに寄せ、経路圧縮はしないので find は O(log n)。
//   UndoableUnionFind uf(n);                // 連結性と成分の大きさ (型を書く所では UndoableUnionFind<>)
//   UndoableUnionFind<long long> uf(n);     // 頂点に値を持たせ、成分の和も答える (add と component_sum)
// 戻す先は time() が返す積んだ数で指し、rollback(t) は time() が t だったときの状態に戻す。
// 合併しなかった unite は履歴を積まないので、unite 1 回分だけ戻す undo() は持たない。
// 根は p[x] < 0 で、その絶対値が大きさ。
// 和を持つ版は、s[x] が x が根なら成分の和、根でなければ使わない (合併したときに s[子] を書き換えないので、合併を戻すと
// そのまま成分の和に戻る)。履歴は合併と加算を 1 本に積み、加算は加算したときの根を積むので、戻すときに find をしない。
// T は +、-、+=、-= で演算でき、既定構築できる型。

// 成分の和を持つ版 (T が void でないとき)。
template <class T= void> class UndoableUnionFind {
 std::vector<int> p;
 std::vector<T> s;
 struct Entry {
  T x;    // 加算: 加算した値。合併では使わない。
  int v;  // 加算: 加算したときの根。合併: 子の頂点。
  int pv; // 加算: 0。合併: 合併前の p[子] (負の大きさ)。
 };
 std::vector<Entry> his;
public:
 explicit UndoableUnionFind(int n= 0): p(n, -1), s(n) { his.reserve(n); }
 explicit UndoableUnionFind(const std::vector<T>& init): p(init.size(), -1), s(init) { his.reserve(init.size()); }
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
  his.push_back(Entry{T(), b, p[b]});
  p[a]+= p[b], p[b]= a, s[a]+= s[b];
  return true;
 }
 // 頂点 v の成分の和に x を足す。
 [[gnu::always_inline]] void add(int v, const T& x) {
  const int r= find(v);
  his.push_back(Entry{x, r, 0});
  s[r]+= x;
 }
 // v の成分の和。
 [[gnu::always_inline]] T component_sum(int v) const { return s[find(v)]; }
 // 積んだ履歴の数。合併 1 回か加算 1 回につき 1 増える。
 [[gnu::always_inline]] int time() const { return (int)his.size(); }
 void rollback(int t) {
  assert(0 <= t), assert(t <= (int)his.size());
  while((int)his.size() > t) {
   const Entry e= his.back();
   his.pop_back();
   if(e.pv != 0) {
    const int a= p[e.v];
    p[a]-= e.pv, s[a]-= s[e.v], p[e.v]= e.pv;
   } else s[e.v]-= e.x;
  }
 }
};
// 和を持たない版。履歴に積むのは {子, 合併前の p[子]} の 2 語だけで、合併を覆う unite の回数も数えない。
template <> class UndoableUnionFind<void> {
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
static_assert(Rollbackable<UndoableUnionFind<>>);
static_assert(Rollbackable<UndoableUnionFind<long long>>);
