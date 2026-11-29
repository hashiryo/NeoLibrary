#pragma once
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/PlusTimes.hpp"
#include "neo/base/core/algebra/monoid.hpp"
// ポテンシャル付き union-find。各頂点 x に群 G の値 g(x) を対応させ、unite(u, v, w) で g(u) = g(v) * w を課す。
// 値は根からの相対 (g(根)^-1 * g(x)) だけを持つ。親とその相対を 1 つの配列の要素にまとめ、find は再帰で経路を縮める。
// 群 G は using T、static T ti()、static T op(const T&, const T&)、static T inv(const T&) を持つ struct で受ける。
// T という名前の型を持たない型 (long long、ZMod など) を渡すと、加法の群として読む。可換でない群も受ける。
// 合併は大きさの大きいほうに寄せるので、find は経路圧縮と合わせて償却 O(α(n))。経路の縮約で群の演算を 1 段ごとに 1 回行う。
namespace potentialized_union_find_internal {
// G が値の型 T を持てば群そのもの、持たなければ数の型で、加法の群として読む。
template <class G, class= void> struct GroupOf {
 using type= monoid::Additive<PlusTimes<G>>;
};
template <class G> struct GroupOf<G, std::void_t<typename G::T>> {
 using type= G;
};
}  // namespace potentialized_union_find_internal
template <class G> class PotentializedUnionFind {
  using group= typename potentialized_union_find_internal::GroupOf<G>::type;
 public:
  using T= typename group::T;
 private:
  struct Elem {
   int p;
   T w;
  };
  T id= group::ti();
  std::vector<Elem> e;
 public:
  explicit PotentializedUnionFind(int n= 0): e(n, Elem{-1, group::ti()}) {}
  // 経路を縮めて根を返す。
  int find(int x) {
   if(e[x].p < 0) return x;
   const int r= find(e[x].p);
   e[x].w= group::op(e[e[x].p].w, e[x].w);
   return e[x].p= r;
  }
  [[gnu::always_inline]] bool same(int a, int b) { return find(a) == find(b); }
  [[gnu::always_inline]] int size(int x) { return -e[find(x)].p; }
  // g(根)^-1 * g(u)
  [[gnu::always_inline]] T potential(int u) {
   find(u);
   return e[u].w;
  }
  // g(u) = g(v) * w を課す。0: 合併した、1: 同じ成分で前から成り立っていた、2: 同じ成分で矛盾した。
  [[gnu::always_inline]] int unite(int u, int v, const T& w) {
   int a= find(u), b= find(v);
   T d= group::op(group::op(e[v].w, w), group::inv(e[u].w));
   if(a == b) return d == id ? 1 : 2;
   if(e[a].p < e[b].p) std::swap(a, b), d= group::inv(d);
   e[b].p+= e[a].p, e[a].p= b, e[a].w= std::move(d);
   return 0;
  }
  // 同じ成分なら g(v)^-1 * g(u)、違えば std::nullopt。
  [[gnu::always_inline]] std::optional<T> diff(int u, int v) {
   const int a= find(u), b= find(v);
   if(a != b) return std::nullopt;
   return group::op(group::inv(e[v].w), e[u].w);
  }
};
