#pragma once
#include <array>
#include <cassert>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/structure.hpp"
#include "neo/base/core/util/Rollbackable.hpp"
// 巻き戻せるポテンシャル付き union-find。unite の意味と群 G の受け方は PotentializedUnionFind と同じで、
// 経路圧縮をせず、合併を大きさの大きいほうに寄せるので find は O(log n)。
// 履歴に積むのは {子, 合併前の p[子]} の 2 語だけ。合併前の重みは積まない。戻したあと根に戻った頂点の重みは
// 合併したときの値のまま残るが、根の重みを読む所が無い (根までの相対は p[x] >= 0 の頂点の重みだけを読む) ので、
// 戻さなくてよい。戻す先は time() が返す積んだ数で指し、rollback(t) は time() が t だったときの状態に戻す。
template <class G> class UndoablePotentializedUnionFind {
  using group= typename GroupOf<G>::type;
 public:
  using T= typename group::T;
 private:
  T id= group::ti();
  std::vector<int> p;
  std::vector<T> w;
  std::vector<std::array<int, 2>> his;
  // 根までの相対 g(根)^-1 * g(x) を acc に入れ、根を返す。
  [[gnu::always_inline]] int root(int x, T& acc) const {
   if(p[x] < 0) {
    acc= id;
    return x;
   }
   acc= w[x];
   for(x= p[x]; p[x] >= 0; x= p[x]) acc= group::op(w[x], acc);
   return x;
  }
 public:
  explicit UndoablePotentializedUnionFind(int n= 0): p(n, -1), w(n, group::ti()) { his.reserve(n); }
  [[gnu::always_inline]] int find(int x) const {
   while(p[x] >= 0) x= p[x];
   return x;
  }
  [[gnu::always_inline]] bool same(int a, int b) const { return find(a) == find(b); }
  [[gnu::always_inline]] int size(int x) const { return -p[find(x)]; }
  // g(根)^-1 * g(u)
  [[gnu::always_inline]] T potential(int u) const {
   T acc;
   root(u, acc);
   return acc;
  }
  // 同じ成分なら g(v)^-1 * g(u)、違えば std::nullopt。
  [[gnu::always_inline]] std::optional<T> diff(int u, int v) const {
   T pu, pv;
   const int a= root(u, pu), b= root(v, pv);
   if(a != b) return std::nullopt;
   return group::op(group::inv(pv), pu);
  }
  // g(u) = g(v) * w を課す。0: 合併した、1: 同じ成分で前から成り立っていた、2: 同じ成分で矛盾した。
  [[gnu::always_inline]] int unite(int u, int v, const T& wuv) {
   T pu, pv;
   int a= root(u, pu), b= root(v, pv);
   T d= group::op(pv, wuv);  // 根 b から見た u の値
   if(a == b) return d == pu ? 1 : 2;
   d= group::op(d, group::inv(pu));
   if(p[a] < p[b]) std::swap(a, b), d= group::inv(d);
   his.push_back({a, p[a]});
   p[b]+= p[a], p[a]= b, w[a]= std::move(d);
   return 0;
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
// 口の形は群 G によらないので、long long (加法の群) の 1 つの実体で確かめる。
static_assert(Rollbackable<UndoablePotentializedUnionFind<long long>>);
