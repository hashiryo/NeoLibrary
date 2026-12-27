#pragma once
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/structure.hpp"
// ポテンシャル付き union-find。各頂点 x に群 G の値 g(x) を対応させ、unite(u, v, w) で g(u) = g(v) * w を課す。
// 値は根からの相対 (g(根)^-1 * g(x)) だけを持つ。親とその相対を 1 つの配列の要素にまとめ、find は再帰で経路を縮める。
// 群 G は using T、static T ti()、static T op(const T&, const T&)、static T inv(const T&) を持つ struct で受ける。
// T という名前の型を持たない型 (long long、ZMod など) を渡すと、加法の群として読む (読み替えは structure.hpp の GroupOf)。
// 可換でない群も受ける。
// 合併は大きさの大きいほうに寄せるので、find は経路圧縮と合わせて償却 O(α(n))。経路の縮約で群の演算を 1 段ごとに 1 回行う。
template <class G> class PotentializedUnionFind {
  using group= typename GroupOf<G>::type;
 public:
  using T= typename group::T;
 private:
  struct Elem {
   int p;
   T w;
  };
  std::vector<Elem> e;
 public:
  explicit PotentializedUnionFind(int n= 0): e(n, Elem{-1, group::ti()}) {}
  // 経路を縮めて根を返す。親が根なら、相対はもう根からの値なので、単位元との積を省いてすぐ返す
  // (経路を縮めたあとはほとんどの頂点がこの形になる。2 次の行列の群で find が 2 倍ほど速くなる)。
  int find(int x) {
   const int p= e[x].p;
   if(p < 0) return x;
   if(e[p].p < 0) return p;
   const int r= find(p);
   e[x].w= group::op(e[p].w, e[x].w);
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
   T d= group::op(e[v].w, w);  // 根 b から見た u の値
   if(a == b) return d == e[u].w ? 1 : 2;
   d= group::op(d, group::inv(e[u].w));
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
