#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>
#include "neo/base/ds/graph/EdgeRange.hpp"
#include "neo/base/ds/hash/HashMap.hpp"
// 無向グラフの木幅が 2 以下かの判定と、2 以下なら幅 2 以下の木分解。
// 直列・並列の縮約で、次数 0 と 1 の頂点は消し、次数 2 の頂点は消して残りの隣どうしを辺で結び、多重辺は 1 本にまとめる。
// 次数 2 以下の頂点を消し続けて空になれば木幅は 2 以下、次数 3 以上の頂点が残れば 3 以上。
// 袋は頂点ごとに 1 つで、袋 u は u と、u を消すときの残りの隣 (0〜2 個)。
// 袋の木の辺は (親, 子) の組で、親は消すときに残った 2 つの隣のうち先に消えるほうにする。
// 隣が無い頂点 (各連結成分の根) は最後に消す頂点 (根) の子にするので、袋の木は 1 本になる。
// 自己ループと多重辺は落とす (木幅に効かない)。
// 頂点が 0 個なら袋が無く、幅 0 の木分解を返す。辺が無ければ袋はどれも 1 個で幅 0。
// 連結でなくてもよい (袋の森を根の袋につないで 1 本にする)。幅は 0 か 1 か 2 で、木幅そのもの (2 以下のとき)。
//
// 中は、まず次数と生きた隣の XOR だけを数え、次数 0 と 1 の頂点を剥がす。
// 次数 1 の頂点の唯一の隣は XOR で引けるので、隣接を組まずに剥がせる。
// 残った 2-core の辺だけを半辺 (to, next, rev) の双方向リストにし、次数 2 の頂点を全部積んで順に処理する。
// 次数は減るだけなので、各頂点は「次数 2 で積む」を高々 1 回しかしない。
// 次数 2 の頂点 u の隣 a, b を結ぶ辺が無ければ、u の 2 辺を a-b に付け替え (抑制)、あれば u と 2 辺を消す (三角形)。
// 付け替えは a→u と b→u の半辺の行き先だけを変えるので、リストの付け替えが要らない。
// 消した半辺は行き先を NIL にして飛ばし、走査の途中で詰め直す (死んだ半辺を飛ばすのは高々 1 回)。
// a-b の有無は、a か b の次数が 2 以下なら隣の XOR で、小さいほうの次数が 8 以下ならその頂点のリストの走査で、どちらも 9 以上なら次数の大きい頂点どうしの辺の表 (開番地法のハッシュ) で見る。
// 次数は減るだけなので、表を作った後に増える辺の鍵は、辺を作るときに同じ所を通って入る。表からは何も除かない。
// 作業領域は std::vector に取る。
// procon-judge の yosupo-tree-decomposition-width-2 で書き比べた、Library Checker の C++ 最速の提出 (yosupo_404920、canard の生成物) と同じ方法で、入出力を FastScanner と fwrite から pj.hpp の形にしている。
struct TreeDecompositionWidth2 {
 int width;                                  // 木分解の幅 (0, 1, 2)。頂点が 0 個なら 0
 int root;                                   // 袋の木の根 (最後に消した頂点)。頂点が 0 個なら -1
 std::vector<int> start;                     // 長さ n + 1。袋 u の頂点は vertex[start[u]] から start[u + 1] の手前
 std::vector<int> vertex;                    // 袋の中の頂点。袋 u の先頭は u
 std::vector<std::array<int, 2>> tree_edge;  // 袋の木の辺 (親, 子)
};
namespace tree_decomposition_width2_internal {
using u32= unsigned;
constexpr u32 NIL= ~u32(0);
// これ以下の次数の頂点は、表を使わずに隣のリストを走査して辺の有無を見る。
constexpr u32 SCAN_LIMIT= 8;
}  // namespace tree_decomposition_width2_internal
template <EdgeRange Es>
inline std::optional<TreeDecompositionWidth2> tree_decomposition_width2(int n, const Es& es) {
 using namespace tree_decomposition_width2_internal;
 if(n == 0) return TreeDecompositionWidth2{0, -1, {0}, {}, {}};
 assert(n > 0);
 const u32 N= n;
 // 自己ループと多重辺を落とす。辺は (小さいほう << 32) | 大きいほうの形で持つ。
 std::vector<std::uint64_t> key;
 key.reserve(es.size());
 {
  HashMap<char> seen;
  for(const auto& e: es) {
   const auto& [a0, b0]= e;
   assert(0 <= a0 && a0 < n && 0 <= b0 && b0 < n);
   u32 a= a0, b= b0;
   if(a == b) continue;
   if(a > b) std::swap(a, b);
   const std::uint64_t k= (std::uint64_t(a) << 32) | b;
   if(seen.contains(k)) continue;
   seen.set(k, 0);
   key.push_back(k);
  }
 }
 // 次数と、生きた隣の XOR を数える。
 std::vector<u32> deg(N, 0), xv(N, 0);
 for(std::uint64_t k: key) {
  const u32 a= u32(k >> 32), b= u32(k);
  ++deg[a], ++deg[b], xv[a]^= b, xv[b]^= a;
 }
 // 次数 0 と 1 の頂点を剥がす。次数 1 の頂点の唯一の隣は XOR で引ける。
 std::vector<u32> order;
 order.reserve(N);
 std::vector<std::array<u32, 2>> later(N, {NIL, NIL});
 std::vector<u32> rank(N, NIL);
 int width= 0;
 for(u32 v= 0; v < N; ++v)
  if(deg[v] <= 1) order.push_back(v);
 for(std::size_t read= 0; read < order.size(); ++read) {
  const u32 u= order[read];
  if(deg[u] == 1) {
   const u32 v= xv[u];
   later[u][0]= v, width= 1;
   --deg[v], xv[v]^= u;
   if(deg[v] == 1) order.push_back(v);
  }
  rank[u]= u32(read), deg[u]= NIL;
 }
 // 残りの 2-core。次数 2 の頂点を積む。次数が 3 以上から 2 に下がる頂点は、そのときに積む。
 const std::size_t leaf_end= order.size();
 for(u32 v= 0; v < N; ++v)
  if(deg[v] == 2) order.push_back(v);
 // 2-core の辺だけを半辺のリストにする。辺の番号は 2 * (辺の番号) とその次の組で、rev で互いを指す。
 std::vector<u32> head, to, nxt, rev;
 if(leaf_end != order.size()) {
  std::size_t mm= 0;
  for(u32 v= 0; v < N; ++v)
   if(deg[v] != NIL) mm+= deg[v];
  mm/= 2;
  head.assign(N, NIL), to.resize(2 * mm), nxt.resize(2 * mm), rev.resize(2 * mm);
  std::size_t cnt= 0;
  for(std::uint64_t k: key) {
   const u32 a= u32(k >> 32), b= u32(k);
   if(deg[a] == NIL || deg[b] == NIL) continue;
   const u32 e= u32(2 * cnt++);
   to[e]= b, rev[e]= e + 1, nxt[e]= head[a], head[a]= e;
   to[e + 1]= a, rev[e + 1]= e, nxt[e + 1]= head[b], head[b]= e + 1;
  }
  assert(cnt == mm);
 }
 std::vector<std::uint64_t>().swap(key);
 // u の最初の生きた半辺。
 auto first= [&](u32 u) {
  u32 e= head[u];
  while(e != NIL && to[e] == NIL) e= nxt[e];
  return e;
 };
 // u の隣に v があるか。v のリストを走査し、途中で死んだ半辺を詰め直す。
 auto adjacent_compact= [&](u32 u, u32 v) {
  u32 e= first(u);
  head[u]= e;
  while(e != NIL) {
   if(to[e] == v) return true;
   u32 f= nxt[e];
   while(f != NIL && to[f] == NIL) f= nxt[f];
   nxt[e]= f, e= f;
  }
  return false;
 };
 // u の隣に v があるか。詰め直しをしない。
 auto adjacent= [&](u32 u, u32 v) {
  for(u32 e= head[u]; e != NIL; e= nxt[e])
   if(to[e] == v) return true;
  return false;
 };
 // 次数が SCAN_LIMIT より大きい頂点どうしの生きた辺を 1 本ずつ渡す (小さいほうの端点から 1 回だけ)。
 auto high_enumerate= [&](auto&& f) {
  for(u32 u= 0; u < N; ++u) {
   if(deg[u] == NIL || deg[u] <= SCAN_LIMIT) continue;
   for(u32 e= head[u]; e != NIL; e= nxt[e]) {
    const u32 v= to[e];
    if(v != NIL && u < v && deg[v] > SCAN_LIMIT) f(u, v);
   }
  }
 };
 auto high_mix= [](std::uint64_t x) {
  x^= x >> 30, x*= 0xbf58476d1ce4e5b9ull;
  x^= x >> 27, x*= 0x94d049bb133111ebull;
  return x ^ (x >> 31);
 };
 // 大きい次数どうしの辺の表。除かないので、空きの 0 に 1 度置いた鍵は動かさない。鍵は 0 にならない (端点の小さいほうを上位に置くので、端点が 2 つとも 0 の辺は無い)。
 // 最初の 1 回は次数の小さいほうのリストをそのまま走査し、2 回目に表を作る (遅延)。
 std::uint64_t high_last= ~std::uint64_t(0);
 std::vector<std::uint64_t> high_t;
 auto high_contains_or_insert= [&](u32 a, u32 b) {
  if(a > b) std::swap(a, b);
  const std::uint64_t k= (std::uint64_t(a) << 32) | b;
  if(k == high_last) return true;
  const bool first_query= (high_last == ~std::uint64_t(0));
  high_last= k;
  // 最初の 1 回は表を作らず、次数の小さいほうのリストをそのまま走査する。表を作るのは 2 回目から。
  if(first_query) return adjacent(deg[a] <= deg[b] ? a : b, deg[a] <= deg[b] ? b : a);
  if(high_t.empty()) {
   std::size_t cnt= 0;
   high_enumerate([&](u32, u32) { ++cnt; });
   std::size_t cap= 16;
   while(cap < 2 * cnt) cap<<= 1;
   high_t.assign(cap, 0);
   high_enumerate([&](u32 u, u32 v) {
    std::size_t i= high_mix((std::uint64_t(u) << 32) | v) & (cap - 1);
    while(high_t[i]) i= (i + 1) & (cap - 1);
    high_t[i]= (std::uint64_t(u) << 32) | v;
   });
  }
  const std::uint64_t mask= high_t.size() - 1;
  std::size_t i= high_mix(k) & mask;
  while(high_t[i]) {
   if(high_t[i] == k) return true;
   i= (i + 1) & mask;
  }
  high_t[i]= k;
  return false;
 };
 // 2-core を縮約する。処理した頂点は order に積んだ順に並ぶ (order が待ち行列と答えを兼ねる)。
 for(std::size_t read= leaf_end; read < order.size(); ++read) {
  const u32 u= order[read];
  const u32 d= deg[u];
  if(d == 1) {
   const u32 e= first(u), v= to[e];
   const u32 r= rev[e];
   to[e]= to[r]= NIL;
   --deg[v], xv[v]^= u;
   later[u][0]= v;
   if(deg[v] == 2) order.push_back(v);
  } else if(d == 2) {
   const u32 e= first(u);
   u32 f= nxt[e];
   while(f != NIL && to[f] == NIL) f= nxt[f];
   assert(f != NIL);
   const u32 a= to[e], b= to[f];
   later[u][0]= a, later[u][1]= b, width= 2;
   const u32 da= deg[a], db= deg[b];
   bool dup;
   if(da <= 2) dup= (da == 2 && xv[a] == (u ^ b));
   else if(db <= 2) dup= (db == 2 && xv[b] == (u ^ a));
   else if(std::min(da, db) <= SCAN_LIMIT) dup= (da <= db ? adjacent_compact(a, b) : adjacent_compact(b, a));
   else dup= high_contains_or_insert(a, b);
   if(dup) {  // 三角形。u の 2 辺を消し、a-b は残す。
    to[e]= to[rev[e]]= NIL;
    to[f]= to[rev[f]]= NIL;
    --deg[a], xv[a]^= u;
    --deg[b], xv[b]^= u;
    if(deg[a] == 2) order.push_back(a);
    if(deg[b] == 2) order.push_back(b);
   } else {  // 抑制。u を消し、a と b を結ぶ。
    const u32 p= rev[e], q= rev[f];
    to[p]= b, rev[p]= q;
    to[q]= a, rev[q]= p;
    to[e]= to[f]= NIL;
    xv[a]^= u ^ b;
    xv[b]^= u ^ a;
   }
  }
  rank[u]= u32(read), deg[u]= NIL;
 }
 if(order.size() != std::size_t(N)) return std::nullopt;
 // 袋の親は、later の 2 つのうち先に消えるほうにする。
 for(u32 v= 0; v < N; ++v)
  if(later[v][1] != NIL && rank[later[v][0]] > rank[later[v][1]]) std::swap(later[v][0], later[v][1]);
 TreeDecompositionWidth2 res;
 res.width= width;
 res.root= int(order.back());
 res.start.resize(N + 1);
 std::size_t total= N;
 for(u32 v= 0; v < N; ++v) total+= (later[v][0] != NIL) + (later[v][1] != NIL);
 res.vertex.reserve(total), res.tree_edge.reserve(N - 1);
 for(u32 v= 0; v < N; ++v) {
  res.start[v]= int(res.vertex.size());
  res.vertex.push_back(int(v));
  if(later[v][0] != NIL) res.vertex.push_back(int(later[v][0]));
  if(later[v][1] != NIL) res.vertex.push_back(int(later[v][1]));
 }
 res.start[N]= int(res.vertex.size());
 for(u32 v= 0; v < N; ++v) {
  u32 p= later[v][0];
  if(p == NIL) {
   if(v == u32(res.root)) continue;
   p= u32(res.root);
  }
  res.tree_edge.push_back({int(p), int(v)});
 }
 return res;
}
