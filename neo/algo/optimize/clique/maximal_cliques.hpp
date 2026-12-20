#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/algo/optimize/clique/clique.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (n 頂点、辺の並び es) の極大クリークをすべて列挙する。
// 頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)。
// 自己ループは無視し、多重辺は 1 本として扱う。
// 孤立点は 1 頂点の極大クリークとして渡す。n = 0 なら何も渡さない。
// 見つけた極大クリークごとに、頂点の番号の列を探索で選んだ順に out(clique) に渡す (番号の昇順ではない)。
// out が bool を返す型なら、false を返した時点で探索を止める。void を返す型なら、すべての極大クリークを渡す。
// 算法は Bron–Kerbosch に Tomita のピボット (P ∪ X の中で P との共通部分が最大の頂点) を付けた形で、P と X をビット列で持つ。
// 外側は全頂点から始める形にした。縮退の順に外側の段を回す形 (Eppstein–Löffler–Strash) も試したが、
// ビット列の幅 ceil(n / 128) 語で 1 回の交差を取る形では、疎な n = 10000 のグラフで前処理と外側の段の手数が増えて遅くなった。
// 隣接のビット列 (1 行 ceil(n / 128) 語の u128) の組み立てと行の取り出しは clique.hpp の clique_internal の build と row を使う。
// 作業領域は、隣接の n * ceil(n / 128) 語 (1 語 16 byte で n = 10000 なら 12.6 MB) と、探索の深さ d ごとの P と X の 2 * ceil(n / 128) 語、出力しているクリークの頂点の列。
namespace maximal_cliques_internal {
using clique_internal::u64;
using clique_internal::u128;
// out にクリークを渡す。out が bool を返す型なら、止めることを true で返す (exact_cover.hpp の emit と同じ約束)。
template <class F>
[[gnu::always_inline]] inline bool emit(const F& out, std::vector<int>& clique) {
 if constexpr(std::is_same_v<std::invoke_result_t<const F&, std::vector<int>&>, bool>) return !out(clique);
 else {
  out(clique);
  return false;
 }
}
// w 語のビット列 a と b の共通部分に立っているビットの数。
[[gnu::always_inline]] inline int popcount_and(const u128* a, const u128* b, int w) {
 int c= 0;
 for(int k= 0; k < w; ++k) {
  const u128 x= a[k] & b[k];
  c+= __builtin_popcountll(u64(x >> 64)) + __builtin_popcountll(u64(x));
 }
 return c;
}
// w 語のビット列に立っているビットの数。
[[gnu::always_inline]] inline int popcount_all(const u128* a, int w) {
 int c= 0;
 for(int k= 0; k < w; ++k) c+= __builtin_popcountll(u64(a[k] >> 64)) + __builtin_popcountll(u64(a[k]));
 return c;
}
// Bron–Kerbosch の探索。深さごとの P と X は、pbuf と xbuf の連続した w 語ずつに置く。
// 子の再帰でバッファが伸びうるので、再帰のあとは添字から取り直す。
template <class F>
class Enumerator {
 const std::vector<u128>& adj;
 const int w;
 const F& out;
 std::vector<u128> pbuf, xbuf;
 std::vector<int> clique;
 // 深さ d までのバッファを用意する。
 [[gnu::always_inline]] void reserve_depth(int d) {
  const std::size_t need= std::size_t(d + 1) * w;
  if(pbuf.size() < need) pbuf.resize(std::max(need, pbuf.size() * 2 + w));
  if(xbuf.size() < need) xbuf.resize(std::max(need, xbuf.size() * 2 + w));
 }
 [[gnu::always_inline]] u128* p_at(int d) { return pbuf.data() + std::size_t(d) * w; }
 [[gnu::always_inline]] u128* x_at(int d) { return xbuf.data() + std::size_t(d) * w; }
 // 深さ depth の候補 v を選び、子の P と X を作って再帰する。止めるなら true を返す。
 bool step(int depth, int v) {
  const u128* P= p_at(depth);
  const u128* X= x_at(depth);
  const u128* av= clique_internal::row(adj, w, v);
  u128* cp= p_at(depth + 1);
  u128* cx= x_at(depth + 1);
  bool any_p= false, any_x= false;
  for(int k= 0; k < w; ++k) {
   const u128 a= P[k] & av[k];
   cp[k]= a, any_p|= a != 0;
   const u128 b= X[k] & av[k];
   cx[k]= b, any_x|= b != 0;
  }
  clique.push_back(v);
  bool stop= false;
  if(any_p) stop= dfs(depth + 1, !any_x);
  else if(!any_x) stop= emit(out, clique);
  clique.pop_back();
  p_at(depth)[v >> 7]&= ~(u128(1) << (v & 127));
  x_at(depth)[v >> 7]|= u128(1) << (v & 127);
  return stop;
 }
 // 深さ depth の P と X から分枝する。P は空でない。X が空なら x_empty が true。止めるなら true を返す。
 bool dfs(int depth, bool x_empty) {
  reserve_depth(depth + 1);
  int best_u= -1, best_c= -1;
  {
   const u128* P= p_at(depth);
   // P の頂点は自分自身と隣り合わないので、P との共通部分は pcount に届かない。
   for(int k= 0; k < w; ++k) {
    u64 lo= u64(P[k]), hi= u64(P[k] >> 64);
    for(; lo; lo&= lo - 1) {
     const int u= (k << 7) + __builtin_ctzll(lo);
     const int c= popcount_and(P, clique_internal::row(adj, w, u), w);
     if(c > best_c) best_c= c, best_u= u;
    }
    for(; hi; hi&= hi - 1) {
     const int u= (k << 7) + 64 + __builtin_ctzll(hi);
     const int c= popcount_and(P, clique_internal::row(adj, w, u), w);
     if(c > best_c) best_c= c, best_u= u;
    }
   }
   // X が空の節では、X 側の頂点が無いので pcount を取らず、X 側の走査もしない。
   // ピボットは P の頂点だけで決まり、前の版と同じになる。
   if(!x_empty) {
    const int pcount= popcount_all(P, w);
    // X の頂点は P のすべてと隣り合うことがあり、そのとき共通部分は pcount になる。届いたら打ち切る。
    if(best_c < pcount) {
     const u128* X= x_at(depth);
     for(int k= 0; k < w && best_c < pcount; ++k) {
      u64 lo= u64(X[k]), hi= u64(X[k] >> 64);
      for(; lo && best_c < pcount; lo&= lo - 1) {
       const int u= (k << 7) + __builtin_ctzll(lo);
       const int c= popcount_and(P, clique_internal::row(adj, w, u), w);
       if(c > best_c) best_c= c, best_u= u;
      }
      for(; hi && best_c < pcount; hi&= hi - 1) {
       const int u= (k << 7) + 64 + __builtin_ctzll(hi);
       const int c= popcount_and(P, clique_internal::row(adj, w, u), w);
       if(c > best_c) best_c= c, best_u= u;
      }
     }
    }
   }
  }
  // 候補は P \ N(best_u)。best_u をピボットにして選んだ順に試す。
  const u128* au= clique_internal::row(adj, w, best_u);
  for(int k= 0; k < w; ++k) {
   u64 lo= u64(p_at(depth)[k]) & ~u64(au[k]);
   for(; lo; lo&= lo - 1)
    if(step(depth, (k << 7) + __builtin_ctzll(lo))) return true;
   u64 hi= u64(p_at(depth)[k] >> 64) & ~u64(au[k] >> 64);
   for(; hi; hi&= hi - 1)
    if(step(depth, (k << 7) + 64 + __builtin_ctzll(hi))) return true;
  }
  return false;
 }
public:
 Enumerator(const std::vector<u128>& adj_, int w_, const F& out_): adj(adj_), w(w_), out(out_) {}
 // 根の候補を全頂点にして探索を始める。
 void run(int n) {
  if(n == 0) return;
  reserve_depth(0);
  u128* P= p_at(0);
  u128* X= x_at(0);
  for(int k= 0; k < w; ++k) P[k]= ~u128(0), X[k]= 0;
  if(n & 127) P[w - 1]= (u128(1) << (n & 127)) - 1;
  dfs(0, true);
 }
};
}  // namespace maximal_cliques_internal
// 無向グラフの極大クリークをすべて列挙する。極大クリークごとに、頂点の番号の列を out に渡す。
template <EdgeRange Es, class F>
void enumerate_maximal_cliques(int n, const Es& es, const F& out) {
 using maximal_cliques_internal::u128;
 assert(n >= 0);
 if(n == 0) return;
 const int w= (n + 127) >> 7;
 const std::vector<u128> adj= clique_internal::build(n, es);
 maximal_cliques_internal::Enumerator<F> solver(adj, w, out);
 solver.run(n);
}
