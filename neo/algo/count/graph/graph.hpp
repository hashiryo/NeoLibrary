#pragma once
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/algo/count/graph/graph_basic.hpp"
#include "neo/base/core/set_fps/composite.hpp"
#include "neo/base/core/set_fps/subset_convolve.hpp"
#include "neo/base/core/set_fps/digraph_simd.hpp"
#include "neo/base/core/set_fps/exp.hpp"
#include "neo/base/core/set_fps/inv.hpp"
#include "neo/base/core/set_fps/log.hpp"
#include "neo/algo/count/set_fps/power_projection.hpp"
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/set_fps/zeta.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (頂点 n 個、多重辺と自己ループも可) の、頂点の部分集合 S ごとの数え上げ。返す列の S 番目は、S が誘導する部分グラフ
// (の辺の部分集合) についての値。辺は es に (u, v) の組で渡す (どの口も Es で受け、要素を構造化束縛で 2 つの端点に分けられる並びなら
// 何でもよい)。今の Library の UndirectedGraphSetPowerSeries のメンバ関数を、
// グラフを受ける関数に分けたもの。集合冪級数の演算は sps の関数 (法が奇数の ZMod なら速い核) を使う。
// 集合冪級数を使わない数え上げ (edge_num、connected_component_num、cycle_space_rank、odd_deg_num、selfloop_num) は
// graph_basic.hpp にあり、このヘッダはそれを読む。集合冪級数の共通部を読まずにその 5 つを使えるようにするため。
//   graph<T>: 2^{辺の数} (辺の部分集合の数)、connected_graph<T>: 連結な辺の部分集合の数、cycle_space_size<T>: 2^{閉路空間の次元}、
//   eulerian_graph<T>: 連結なオイラーグラフ、connected_bipartite_graph<T>: 連結な二部グラフ (辺の部分集合と 2 色の塗り分けの組の
//   半分。T は 2 と 2^{辺の数} で割れること)、tree<T>: 全域木、forest<T>: 全域森、cycle_graph<T>: 閉路 (長さ 3 以上、多重辺の
//   2 本の閉路を含む。T は 2 で割れること)、biconnected_graph<T>: 点双連結、two_edge_connected_graph<T>: 二辺連結、
//   cactus_graph<T>: サボテン、acyclic_orientations<T>: 非巡回な向き付け
//   colorings_using_exactly_k_colors_num<T>: 全体をちょうど k 色で塗る数 (k = 0..n、色の名前を区別しない)
//   chromatic_polynomial<T>: 色多項式の係数、tutte_polynomial<T>(x, y): Tutte 多項式の値
//   all_matching<T>: マッチングの数、k_matching<T>: 辺 k 本のマッチングの数 (k = 0..n/2)
//   only_biconnected(f)、articulation_union(f): 連結なものの重み f と、点双連結な塊の重みを互いに変換する
//   only_2edge_connected(f, n, es)、bridge_union(f, n, es): 連結なものの重みと、二辺連結な塊の重みを互いに変換する (橋の本数を使う)
// 完全マッチングの数は hafnian (neo/algo/compute/set_fps/hafnian.hpp) を使う。
// 有向グラフ (辺 es[i] = (a, b) は a → b、多重辺と自己ループも可) の数え上げもここに置く。w (辺ごとの重み、長さ m) を渡すと、[S] は
// 条件を満たす辺の部分集合 E' (G[S] の辺から選ぶ) についての prod_{e ∈ E'} w_e の和。w を省くと数 (重みが全部 1)。どちらも O(3^n)。
//   strongly_connected_digraph<T>(n, es[, w]): G[S] が強連結になる辺の部分集合 ([∅] は 0)
//   acyclic_digraph<T>(n, es[, w]): G[S] が DAG になる辺の部分集合 ([∅] は 1、自己ループは選べない)
namespace sps {
namespace sps_graph_internal {
// 辺の並びを、要素が int 2 つの pair の列 (有向グラフの核 digraph_simd.hpp が受ける型) に写す。同じ型なら写さない。
inline const std::vector<std::pair<int, int>>& copied(const std::vector<std::pair<int, int>>& es) { return es; }
template <EdgeRange Es> std::vector<std::pair<int, int>> copied(const Es& es) {
 std::vector<std::pair<int, int>> r;
 r.reserve(es.size());
 for(const auto& [u, v]: es) r.push_back({u, v});
 return r;
}
// r[S] = x^{e[S]}。指数の最大までの冪の表を引く。
template <class T, class E> std::vector<T> powers(T x, const std::vector<E>& e) {
 std::vector<T> pw(std::size_t(e.empty() ? 0 : *std::max_element(e.begin(), e.end())) + 1, T(1)), r(e.size());
 for(std::size_t k= 1; k < pw.size(); ++k) pw[k]= pw[k - 1] * x;
 for(std::size_t s= 0; s < e.size(); ++s) r[s]= pw[e[s]];
 return r;
}
template <class T, class Fn> void transform_articulation(std::vector<T>& f, const Fn& g) {
 const int M= f.size() / 2;
 std::vector<T> tmp(M);
 for(int I= M; I; I>>= 1) {
  for(int t= 0; t < M; t+= I)
   for(int u= I, t2= t << 1; u--;) tmp[t | u]= f[t2 | I | u];
  tmp= g(tmp);
  for(int t= 0; t < M; t+= I)
   for(int u= I, t2= t << 1; u--;) f[t2 | I | u]= tmp[t | u];
 }
}
template <class T, bool B> void transform_bridge(std::vector<T>& f, const G& g) {
 const int M= g.N / 2;
 std::vector<T> tmp(M), tmp2;
 for(int i= g.n, I= M; --i; I>>= 1) {
  for(int t= 0; t < M; t+= I)
   for(int u= I, t2= t << 1; u--;) tmp[t | u]= f[t2 | I | u];
  tmp2.assign(M, T());
  for(int t= 0; t < M; t+= I)
   for(int j= i, J= I, t2= t << 1; J>>= 1, j--;)
    for(int s= J, J2= J * 2; s < I; s+= J2)
     for(int u= s + J; u-- > s;) {
      if constexpr(B) tmp2[t | u]+= f[t2 | u] * T(g.adj[i * g.m + j]);
      else tmp2[t | u]-= f[t2 | u] * T(g.adj[i * g.m + j]);
     }
  tmp= sps::convolve(tmp, sps::exp(tmp2));
  for(int t= 0; t < M; t+= I)
   for(int u= I, t2= t << 1; u--;) f[t2 | I | u]= tmp[t | u];
 }
}
}  // namespace sps_graph_internal
template <class T, EdgeRange Es> std::vector<T> graph(int n, const Es& es) { return sps_graph_internal::powers<T>(T(2), edge_num(n, es)); }
template <class T, EdgeRange Es> std::vector<T> cycle_space_size(int n, const Es& es) { return sps_graph_internal::powers<T>(T(2), cycle_space_rank(n, es)); }
template <class T, EdgeRange Es> std::vector<T> connected_graph(int n, const Es& es) { return sps::log(graph<T>(n, es)); }
template <class T, EdgeRange Es> std::vector<T> eulerian_graph(int n, const Es& es) { return sps::log(cycle_space_size<T>(n, es)); }
template <class T, EdgeRange Es> std::vector<T> connected_bipartite_graph(int n, const Es& es) {
 const auto e= edge_num(n, es);
 const T half= T(1) / T(2);
 std::vector<T> tmp= sps_graph_internal::powers<T>(T(2), e), r= sps_graph_internal::powers<T>(half, e);
 r= sps::convolve(r, r);
 for(std::size_t s= 0; s < r.size(); ++s) r[s]*= tmp[s];
 r= sps::log(r);
 for(auto& x: r) x*= half;
 return r;
}
template <class T, EdgeRange Es> std::vector<T> tree(int n, const Es& es) {
 const int N= 1 << n;
 auto e= edge_num(n, es);
 std::vector<T> r= {T(), T(1)};
 if(n == 0) return {T()};
 r.reserve(N);
 for(int I= 2; I < N; I<<= 1) {
  std::vector<T> g(r);
  for(int s= I; --s;) g[s]*= T(e[s | I] - e[s] - e[I]);
  g= sps::exp(g), std::copy(g.begin(), g.end(), std::back_inserter(r));
 }
 return r;
}
template <class T, EdgeRange Es> std::vector<T> forest(int n, const Es& es) { return sps::exp(tree<T>(n, es)); }
template <class T, EdgeRange Es> std::vector<T> cycle_graph(int n, const Es& es) {
 const sps_graph_internal::G g(n, es);
 const int N= g.N, m= g.m;
 std::vector<T> r(N, T());
 if(n == 0) return r;
 std::vector<T> dp(std::size_t(N) * std::max(n - 1, 1));
 auto D= [&](int s, int j) -> T& { return dp[std::size_t(s) * std::max(n - 1, 1) + j]; };
 for(int i= n, I= N; I>>= 1, --i;) {
  for(int s= I; --s;) std::fill_n(&D(s, 0), i, T());
  for(int j= i; j--;) D(1 << j, j)= T(g.adj[i * m + j]);
  for(int s= 1; s < I; ++s)
   for(int t= s, j, u, rr, k; t; r[s | I]+= D(s, j) * T(g.adj[j * m + i]))
    for(t^= 1 << (j= __builtin_ctz(t)), u= rr= s ^ (1 << j); u; D(s, j)+= D(rr, k) * T(g.adj[k * m + j])) u^= 1 << (k= __builtin_ctz(u));
 }
 for(int i= n; i--;)
  for(int j= i; j--;) r[(1 << i) | (1 << j)]-= T(g.adj[i * m + j]);
 for(int s= N; --s;) r[s]/= T(2);
 return r;
}
template <class T> std::vector<T> only_biconnected(std::vector<T> f) { sps_graph_internal::transform_articulation(f, [](const std::vector<T>& x) { return sps::log(x); }); return f; }
template <class T> std::vector<T> articulation_union(std::vector<T> f) { sps_graph_internal::transform_articulation(f, [](const std::vector<T>& x) { return sps::exp(x); }); return f; }
template <class T, EdgeRange Es> std::vector<T> only_2edge_connected(std::vector<T> f, int n, const Es& es) { sps_graph_internal::transform_bridge<T, false>(f, sps_graph_internal::G(n, es)); return f; }
template <class T, EdgeRange Es> std::vector<T> bridge_union(std::vector<T> f, int n, const Es& es) { sps_graph_internal::transform_bridge<T, true>(f, sps_graph_internal::G(n, es)); return f; }
template <class T, EdgeRange Es> std::vector<T> biconnected_graph(int n, const Es& es) { return only_biconnected(connected_graph<T>(n, es)); }
template <class T, EdgeRange Es> std::vector<T> two_edge_connected_graph(int n, const Es& es) { return only_2edge_connected(connected_graph<T>(n, es), n, es); }
template <class T, EdgeRange Es> std::vector<T> cactus_graph(int n, const Es& es) {
 const sps_graph_internal::G g(n, es);
 auto r= cycle_graph<T>(n, es);
 for(int i= n; i--;)
  for(int j= i; j--;) r[(1 << i) | (1 << j)]+= T(g.adj[i * g.m + j]);
 return articulation_union(r);
}
template <class T, EdgeRange Es> std::vector<T> acyclic_orientations(int n, const Es& es) {
 auto k= connected_component_num(n, es);
 std::vector<T> f(k.size(), T());
 for(std::size_t s= k.size(); --s;)
  if(k[s] == __builtin_popcount(s)) f[s]= k[s] & 1 ? T() - T(1) : T(1);
 f[0]= T(1);
 return sps::inv(f);
}
template <class T, EdgeRange Es> std::vector<T> colorings_using_exactly_k_colors_num(int n, const Es& es) {
 if(n == 0) return {T()};
 const auto k= connected_component_num(n, es);
 const auto run= [&]<class U>() {
  std::vector<U> indep(k.size(), U());
  for(std::size_t s= k.size(); --s;) indep[s]= U(k[s] == __builtin_popcount(s));
  return sps::egf_transposed(indep);
 };
 if constexpr(std::is_integral_v<T> && sizeof(T) == 8)
  if(5 <= n && n <= 22) {
   // 答えは n 個を k 組に分ける数 (第 2 種スターリング数) 以下なので、n <= 22 なら 2^51 より小さい。速い核の使える 2 つの法で求めて合わせる。
   using A= ZMod<998244353>;
   using B= ZMod<1004535809>;
   const std::vector<A> a= run.template operator()<A>();
   const std::vector<B> b= run.template operator()<B>();
   const B iA= B(A::mod()).inv();
   std::vector<T> r(n + 1);
   for(int i= 0; i <= n; ++i) r[i]= T(a[i].val() + std::uint64_t(A::mod()) * ((b[i] - B(a[i].val())) * iA).val());
   return r;
  }
 return run.template operator()<T>();
}
template <class T, EdgeRange Es> std::vector<T> chromatic_polynomial(int n, const Es& es) {
 auto e= colorings_using_exactly_k_colors_num<T>(n, es);
 if(e.back() == T()) return {T()};
 std::vector<T> r(n + 1, T()), tmp(n);
 tmp[0]= T(1);
 for(int i= 1, j; i < n; ++i)
  for(j= i; j--; tmp[j]*= T() - T(i)) r[j + 1]+= tmp[j] * e[i], tmp[j + 1]+= tmp[j];
 for(int j= n; j--;) r[j + 1]+= tmp[j];
 return r;
}
template <class T, EdgeRange Es> T tutte_polynomial(int n, const Es& es, T x, T y) {
 const sps_graph_internal::G g(n, es);
 const int N= g.N, m= g.m;
 std::vector<int> sum(N);
 std::vector<T> fum= {T(), T(1)}, gg= {T()}, h;
 gg.reserve(N), h.reserve(N);
 for(int i= 0; i < n; h= sps::exp(h), std::copy(h.begin(), h.end(), std::back_inserter(gg)), ++i) {
  sum[0]= 0;
  for(int j= 0; j < i; j++)
   for(int s= 1 << j, t= s; s--;) sum[s | t]= sum[s] + int(g.adj[i * m + j]);
  h.resize(1 << i);
  for(int s= 1 << i; s--;) {
   while(int(fum.size()) <= sum[s]) fum.push_back(fum.back() * y + T(1));
   h[s]= gg[s] * fum[sum[s]];
  }
 }
 x-= T(1);
 int t= ~0, loops= 0;
 for(int i= n; i--;) loops+= int(g.adj[i * m + i]);
 int s= N;
 g.bfs(s - 1, [&](int u) { t^= u; });
 for(--s&= t; s; --s&= t) gg[s]*= x;
 T yp= T(1);
 for(int i= 0; i < loops; ++i) yp*= y;
 return sps::exp(gg)[N - 1] * yp;
}
// 源になる強連結成分の頂点の集合で包除すると、g = 1 - exp(-f) が g[S] = X(S) - sum_{∅≠T⊊S} g[T] X(S\T) F(T → S\T) を満たす
// (X は内側の辺の (1 + w) の積、F(T → U) は T から U への辺の (1 + w) の積)。g を 3^n の和で求め (digraph_simd.hpp)、f = -log(1 - g)。
// 核は要素が pair<int, int> の列を受けるので、ほかの型の辺の並びはその列に写してから渡す。
template <class T, EdgeRange Es> std::vector<T> strongly_connected_digraph(int n, const Es& es, const std::vector<T>& w= {}) {
 const auto& e= sps_graph_internal::copied(es);
 std::vector<T> g= sps_digraph_internal::twisted(n, e, w, false, true, T());
 for(auto& x: g) x= T() - x;
 g[0]= T(1);
 std::vector<T> f= sps::log(g);
 for(auto& x: f) x= T() - x;
 return f;
}
// 源の頂点の集合で包除すると a[S] = sum_{∅≠T⊆S} (-1)^{|T|+1} F(T → S\T) a[S\T]。b[S] = (-1)^{|S|} a[S] は
// b[S] = -sum_{U⊊S} b[U] F(S\U → U) で、辺を逆向きにしたグラフでの強連結と同じ形の 3^n の和になる。
template <class T, EdgeRange Es> std::vector<T> acyclic_digraph(int n, const Es& es, const std::vector<T>& w= {}) {
 const auto& e= sps_graph_internal::copied(es);
 std::vector<T> b= sps_digraph_internal::twisted(n, e, w, true, false, T(1));
 for(std::size_t s= 0; s < b.size(); ++s)
  if(__builtin_popcountll(s) & 1) b[s]= T() - b[s];
 return b;
}
template <class T, EdgeRange Es> T all_matching(int n, const Es& es) {
 auto [cyc, pth]= sps_graph_internal::G(n, es).cyc_pth<T>();
 for(std::size_t s= 0; s < cyc.size(); ++s) cyc[s]+= pth[s];
 return sps::exp(cyc).back();
}
template <class T, EdgeRange Es> std::vector<T> k_matching(int n, const Es& es) {
 auto [cyc, pth]= sps_graph_internal::G(n, es).cyc_pth<T>();
 auto r= sps::egf_transposed(pth, sps::exp(cyc));
 std::reverse(r.begin(), r.end()), r.resize(n / 2 + 1);
 return r;
}
}  // namespace sps
