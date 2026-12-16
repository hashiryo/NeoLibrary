#pragma once
#include <cassert>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/set_fps/zeta.hpp"
// 無向グラフ (頂点 n 個、多重辺と自己ループも可) の、頂点の部分集合 S ごとの数え上げのうち、集合冪級数を使わないもの。
// 返す列の S 番目は、S が誘導する部分グラフ (の辺の部分集合) についての値。辺は es に (u, v) の組で渡す (どの口も Es で受け、
// 要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよい)。集合冪級数を使う数え上げ (graph<T>、tree<T> など) は
// graph.hpp にあり、こちらはその共通部 (ranked_xor などの核) を読まない。edge_num だけは subset_zeta (zeta.hpp) を使う。
//   edge_num (自己ループは数えない)、connected_component_num、cycle_space_rank、odd_deg_num、selfloop_num: 部分集合ごとの整数の列
namespace sps {
namespace sps_graph_internal {
using u64= unsigned long long;
struct G {
 int n, N, m, o;
 std::vector<u64> adj;
 std::vector<int> es;
 template <EdgeRange Es> G(int n_, const Es& edges): n(n_), N(1 << n_), m(n_ + (n_ & 1)), o(m / 2), adj(std::size_t(m) * m), es(n_) {
  for(auto [u, v]: edges) {
   assert(0 <= u && u < n && 0 <= v && v < n);
   adj[u * m + v]= (adj[v * m + u]+= 1), es[u]|= 1 << v, es[v]|= 1 << u;
  }
 }
 template <class F> void bfs(int s, const F& f) const {
  for(int t= s, u, j; t;)
   for(f(u= 1 << __builtin_ctz(t)); u;) j= __builtin_ctz(u), t^= 1 << j, u^= 1 << j, u|= es[j] & t;
 }
 std::vector<u64> edge_num() const {
  std::vector<u64> r(N, 0);
  for(int i= n; i--;)
   for(int j= i; j--;) r[(1 << i) | (1 << j)]= adj[i * m + j];
  sps::subset_zeta(r);  // 自己ループは数えない
  return r;
 }
 std::vector<int> connected_component_num() const {
  std::vector<int> r(N, 0);
  for(int s= N; s--;) bfs(s, [&](int) { r[s]++; });
  return r;
 }
 template <class T> std::vector<T> cyc_only() const {
  std::vector<T> cyc(1 << o);
  for(int i= 0; i < o; ++i) {
   int a= i + i, b= a + 1, K= a + 2, I= 1 << i;
   std::vector<T> dp0(std::size_t(K) << i);
   dp0[a]= T(1);
   for(int s= 0; s < I; ++s) {
    T* dp0s= dp0.data() + (s * K);
    for(int u= s | I, S= u, j, j0, j1; S; S^= 1 << j) {
     j= __builtin_ctz(S), j0= j + j, j1= j0 + 1;
     const u64 *A0= adj.data() + (j0 * m), *A1= A0 + m;
     T x0= dp0s[j0], x1= dp0s[j1];
     cyc[u]+= x0 * T(A0[b]) + x1 * T(A1[b]);
     for(int U= I - 1 - s, k, k0, k1; U; U^= 1 << k) {
      k= __builtin_ctz(U), k0= k + k, k1= k0 + 1;
      dp0s[(K << k) + k0]+= x0 * T(A0[k1]) + x1 * T(A1[k1]), dp0s[(K << k) + k1]+= x0 * T(A0[k0]) + x1 * T(A1[k0]);
     }
    }
   }
  }
  return cyc;
 }
 template <class T> std::pair<std::vector<T>, std::vector<T>> cyc_pth() const {
  std::vector<T> cyc(1 << o), pth(1 << o);
  for(int i= 0; i < o; ++i) {
   int a= i + i, b= a + 1, K= a + 2, I= 1 << i;
   std::vector<T> dp0(std::size_t(K) << i), dp1(std::size_t(K) << i);
   dp0[a]= T(1);
   for(int s= 0; s < I; ++s) {
    T *dp0s= dp0.data() + (s * K), *dp1s= dp1.data() + (s * K);
    for(int j= 0; j < K; ++j) dp1s[b]+= dp0s[j];
    for(int u= s | I, S= u, j, j0, j1; S; S^= 1 << j) {
     j= __builtin_ctz(S), j0= j + j, j1= j0 + 1;
     const u64 *A0= adj.data() + (j0 * m), *A1= A0 + m;
     T x0= dp0s[j0], x1= dp0s[j1], y0= dp1s[j0], y1= dp1s[j1];
     cyc[u]+= x0 * T(A0[b]) + x1 * T(A1[b]), pth[u]+= y0 + y1;
     for(int U= I - 1 - s, k, k0, k1; U; U^= 1 << k) {
      k= __builtin_ctz(U), k0= k + k, k1= k0 + 1;
      dp0s[(K << k) + k0]+= x0 * T(A0[k1]) + x1 * T(A1[k1]), dp0s[(K << k) + k1]+= x0 * T(A0[k0]) + x1 * T(A1[k0]);
      dp1s[(K << k) + k0]+= y0 * T(A0[k1]) + y1 * T(A1[k1]), dp1s[(K << k) + k1]+= y0 * T(A0[k0]) + y1 * T(A1[k0]);
     }
    }
   }
  }
  return {cyc, pth};
 }
};
}  // namespace sps_graph_internal
// 呼ぶ側が使っている名前。受ける口はどの口も EdgeRange で、この型に限らない。
using Edges= std::vector<std::pair<int, int>>;
template <EdgeRange Es>
inline std::vector<unsigned long long> edge_num(int n, const Es& es) { return sps_graph_internal::G(n, es).edge_num(); }
template <EdgeRange Es>
inline std::vector<int> connected_component_num(int n, const Es& es) { return sps_graph_internal::G(n, es).connected_component_num(); }
template <EdgeRange Es>
inline std::vector<unsigned long long> cycle_space_rank(int n, const Es& es) {
 const sps_graph_internal::G g(n, es);
 auto e= g.edge_num();
 auto k= g.connected_component_num();
 for(int s= g.N; s--;) e[s]= e[s] + k[s] - __builtin_popcount(s);
 return e;
}
template <EdgeRange Es>
inline std::vector<unsigned long long> odd_deg_num(int n, const Es& es) {
 const sps_graph_internal::G g(n, es);
 std::vector<unsigned long long> r(g.N, 0);
 for(int i= n, I= g.N; I>>= 1, i--;)
  for(int t= 0, I2= I << 1; t < g.N; t+= I2)
   for(int u= I, v, j; u--;) {
    unsigned long long cnt= 0;
    for(v= t | u; v; v^= 1 << j) cnt+= g.adj[i * g.m + (j= __builtin_ctz(v))];
    r[t | I | u]+= cnt & 1;  // S に入る頂点 i ごとに、S の中の次数の偶奇を足す
   }
 return r;
}
template <EdgeRange Es>
inline std::vector<unsigned long long> selfloop_num(int n, const Es& es) {
 const sps_graph_internal::G g(n, es);
 std::vector<unsigned long long> r(g.N, 0);
 for(int i= 0, I= 1; i < n; ++i, I<<= 1)
  for(int u= I; u--;) r[I | u]= r[u] + g.adj[i * g.m + i];
 return r;
}
}  // namespace sps
