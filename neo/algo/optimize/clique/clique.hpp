#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <queue>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフの最大クリーク、最大独立集合、最小頂点被覆、クリークの列挙。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び
// (EdgeRange)。自己ループは無視し、多重辺は 1 本として扱う。
// - max_clique(n, es): 最大クリークを 1 つ返す。
// - max_independent_set(n, es): 最大独立集合を 1 つ返す (補グラフの最大クリーク)。
// - min_vertex_cover(n, es): 最小頂点被覆を 1 つ返す (最大独立集合の補集合)。
// - enumerate_cliques(n, es, out): 空でないクリークを 1 つずつ out(clique) に渡す。
// 隣接は頂点ごとに ceil(n / 128) 語の 128 bit の bitset で持つ。最大クリークは、根で最小幅 (smallest-last。次数の小さい頂点から
// 外していった順の逆) に番号を振り直し、その順に全頂点を 1 回だけ貪欲彩色して色の順に番号を振り直し、候補の頂点と色クラスを
// bitset のまま持つ分枝限定 (BBMC, San Segundo 2011) で求める。以後の探索はこの静的な順で彩色するので、節ごとに候補を次数で
// 並べ替えたり作業用の配列を 0 で埋めたりしない。色の大きい頂点から分枝し、今のクリークの大きさと色の数の和が最良を超えない
// 枝を切る。最初の最良は、根で候補との隣接がいちばん多い頂点を足していく貪欲クリーク。
// 返す頂点の並びは探索で選んだ順 (根に近い頂点が先頭) で、番号の昇順ではない。最大クリークや最大独立集合は複数あることが
// あり、そのうちの 1 つを返す。
// 作業領域は隣接の bitset の n * ceil(n / 128) 語 (n = 300 で 15 KB、n = 5000 で 3.2 MB、n = 20000 で 50 MB) のほか、番号を
// 振り直した隣接をもう 1 本 (組む間だけ 2 倍) と、探索の深さぶんの候補集合 (深さ 1 あたり ceil(n / 128) 語) を持つ。
// 計算量は最悪 2^n で、1 節あたりの手数は候補の頂点 1 つにつき隣接の語数に比例する。乱択のグラフでは、節ごとに候補を次数で
// 並べ替える前の版の 0.6 倍ほどの時間で解ける (手元、Apple M2 Max)。クリークの列挙は、次数の小さい頂点から順に外していく
// (縮退の順) 順で、外す頂点を必ず含むクリークだけを深さ優先で作るので、どのクリークも 1 回だけ出る。
namespace clique_internal {
using u128= __uint128_t;
using u64= unsigned long long;
// 1 行 w 語の bitset a の、頂点 v の行の先頭。
[[gnu::always_inline]] inline const u128* row(const std::vector<u128>& a, int w, int v) { return a.data() + std::size_t(v) * w; }
// 1 行の 1 の数。
[[gnu::always_inline]] inline int count_row(const u128* a, int w) {
 int c= 0;
 for(int i= 0; i < w; ++i) c+= __builtin_popcountll(u64(a[i] >> 64)) + __builtin_popcountll(u64(a[i]));
 return c;
}
// 辺の並びから隣接の bitset を組む。自己ループは無視し、多重辺は同じ辺として扱う。
template <EdgeRange Es> inline std::vector<u128> build(int n, const Es& es) {
 const int w= (n + 127) >> 7;
 std::vector<u128> adj(std::size_t(n) * w);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  const int a= int(a0), b= int(b0);
  assert(0 <= a && a < n && 0 <= b && b < n);
  if(a == b) continue;
  adj[std::size_t(a) * w + (b >> 7)]|= u128(1) << (b & 127);
  adj[std::size_t(b) * w + (a >> 7)]|= u128(1) << (a & 127);
 }
 return adj;
}
// 隣接を補グラフの隣接に置き換える。自分自身のビットは変えない (自己ループは無い)。
inline void to_complement(std::vector<u128>& adj, int n, int w) {
 for(int u= n; u--;)
  for(int v= u; v--;) {
   adj[std::size_t(u) * w + (v >> 7)]^= u128(1) << (v & 127);
   adj[std::size_t(v) * w + (u >> 7)]^= u128(1) << (u & 127);
  }
}
// w 語の bitset a に 1 が立っているか。
[[gnu::always_inline]] inline bool any_word(const u128* a, int w) {
 for(int i= 0; i < w; ++i)
  if(a[i]) return true;
 return false;
}
// w 語の bitset a で、いちばん小さい 1 の位置。1 が無ければ -1。
[[gnu::always_inline]] inline int first_bit(const u128* a, int w) {
 for(int i= 0; i < w; ++i) {
  if(u64 lo= u64(a[i])) return i * 128 + __builtin_ctzll(lo);
  if(u64 hi= u64(a[i] >> 64)) return i * 128 + 64 + __builtin_ctzll(hi);
 }
 return -1;
}
// 最小幅 (smallest-last) の順。次数の小さい頂点から順に外し、次数が同じなら番号の小さい頂点から外す。
// 外した順の逆を並べる。新番号 i の頂点はこの順の i 番目で、この順に番号を振り直して根で 1 回彩色すると、
// 貪欲彩色の色の数が小さくなりやすい (Prosser, arXiv:1207.4616)。
inline std::vector<int> smallest_last_order(const std::vector<u128>& adj, int n, int w) {
 using node= std::pair<int, int>;  // (次数, 頂点)
 std::priority_queue<node, std::vector<node>, std::greater<node>> pq;
 std::vector<int> deg(n);
 for(int v= 0; v < n; ++v) {
  deg[v]= count_row(row(adj, w, v), w);
  pq.emplace(deg[v], v);
 }
 std::vector<char> gone(n, 0);
 std::vector<int> removal;
 removal.reserve(n);
 for(int step= 0; step < n; ++step) {
  // 次数は減る一方なので、残っている頂点について最後に push した (次数, 番号) が最初に出てくる。
  int v;
  while(true) {
   const node p= pq.top();
   pq.pop();
   if(!gone[p.second] && deg[p.second] == p.first) {
    v= p.second;
    break;
   }
  }
  gone[v]= 1, removal.push_back(v);
  const u128* a= row(adj, w, v);
  for(int i= 0; i < w; ++i) {
   u64 lo= u64(a[i]), hi= u64(a[i] >> 64);
   for(; lo; lo&= lo - 1) {
    const int u= i * 128 + __builtin_ctzll(lo);
    if(gone[u]) continue;
    --deg[u], pq.emplace(deg[u], u);
   }
   for(; hi; hi&= hi - 1) {
    const int u= i * 128 + 64 + __builtin_ctzll(hi);
    if(gone[u]) continue;
    --deg[u], pq.emplace(deg[u], u);
   }
  }
 }
 std::vector<int> order(n);
 for(int i= 0; i < n; ++i) order[i]= removal[n - 1 - i];
 return order;
}
// 頂点を to_new で振り直した隣接を組む。build で多重辺は 1 本のビットにしてあるので、u < v の組だけを見る。
inline std::vector<u128> renumber(const std::vector<u128>& adj, int n, int w, const std::vector<int>& to_new) {
 std::vector<u128> ret(std::size_t(n) * w);
 for(int u= 0; u < n; ++u) {
  const u128* a= row(adj, w, u);
  const int ru= to_new[u];
  for(int i= 0; i < w; ++i) {
   u64 lo= u64(a[i]), hi= u64(a[i] >> 64);
   for(; lo; lo&= lo - 1) {
    const int v= i * 128 + __builtin_ctzll(lo);
    if(v <= u) continue;
    const int rv= to_new[v];
    ret[std::size_t(ru) * w + (rv >> 7)]|= u128(1) << (rv & 127);
    ret[std::size_t(rv) * w + (ru >> 7)]|= u128(1) << (ru & 127);
   }
   for(; hi; hi&= hi - 1) {
    const int v= i * 128 + 64 + __builtin_ctzll(hi);
    if(v <= u) continue;
    const int rv= to_new[v];
    ret[std::size_t(ru) * w + (rv >> 7)]|= u128(1) << (rv & 127);
    ret[std::size_t(rv) * w + (ru >> 7)]|= u128(1) << (ru & 127);
   }
  }
 }
 return ret;
}
// 全頂点を貪欲彩色し、色の順 (同じ色では元の順) に並べた頂点順を返す。根で 1 回だけ呼び、この順を探索の静的な順にする。
inline std::vector<int> root_colour_order(const std::vector<u128>& adj, int n, int w) {
 std::vector<int> order(n);
 std::vector<u128> U(w), Q(w);
 for(int v= 0; v < n; ++v) U[v >> 7]|= u128(1) << (v & 127);
 int idx= 0;
 while(any_word(U.data(), w)) {
  for(int k= 0; k < w; ++k) Q[k]= U[k];
  while(any_word(Q.data(), w)) {
   const int v= first_bit(Q.data(), w);
   order[idx++]= v;
   U[v >> 7]&= ~(u128(1) << (v & 127));
   Q[v >> 7]&= ~(u128(1) << (v & 127));
   const u128* a= row(adj, w, v);
   for(int k= 0; k < w; ++k) Q[k]&= ~a[k];
  }
 }
 return order;
}
// 候補集合と色クラスを bitset のまま持つ分枝限定 (BBMC)。adj は根で決めた静的な順に番号を振り直した隣接。
// 各深さの候補集合 P は pbuf の連続した w 語で、親が子の P を置いてから呼ぶ。色の順の頂点と色クラスの境目は ibuf に置く。
class Bbmc {
 const std::vector<u128>& adj;
 const int n, w;
 std::vector<u128> pbuf;
 std::size_t pused= 0;
 std::vector<int> ibuf;
 std::size_t iused= 0;
 std::vector<int> cur, best_v;
 int best= 0;
 // pbuf の pused から need 語を確保して先頭を返す。
 [[gnu::always_inline]] u128* alloc_p(std::size_t need) {
  if(pbuf.size() < pused + need) pbuf.resize(std::max(pused + need, pbuf.size() * 2 + 16));
  return pbuf.data() + pused;
 }
 // ibuf の iused から need 個を確保して先頭を返す。
 [[gnu::always_inline]] int* alloc_i(std::size_t need) {
  if(ibuf.size() < iused + need) ibuf.resize(std::max(iused + need, ibuf.size() * 2 + 16));
  return ibuf.data() + iused;
 }
 // 深さ pbase の候補 P を貪欲彩色し、order に色の順の頂点を、bounds に色クラスの終わり (除く) を書いて、色の数を返す。
 // 色 c の頂点は互いに隣り合わないので、P の中のクリークは色 1 から c までで高々 c 頂点。
 int colour(std::size_t pbase, int* order, int* bounds) {
  const std::size_t upos= pbase + w;
  u128* U= alloc_p(2 * w);
  u128* Q= U + w;
  {
   const u128* P= pbuf.data() + pbase;
   for(int k= 0; k < w; ++k) U[k]= P[k];
  }
  int idx= 0, colors= 0;
  bounds[0]= 0;
  while(any_word(U, w)) {
   ++colors;
   for(int k= 0; k < w; ++k) Q[k]= U[k];
   while(any_word(Q, w)) {
    const int v= first_bit(Q, w);
    order[idx++]= v;
    U[v >> 7]&= ~(u128(1) << (v & 127));
    Q[v >> 7]&= ~(u128(1) << (v & 127));
    const u128* a= row(adj, w, v);
    for(int k= 0; k < w; ++k) Q[k]&= ~a[k];
   }
   bounds[colors]= idx;
  }
  pused= upos;
  return colors;
 }
 // 深さ pbase の候補 P から分枝する。呼ぶときは pused = pbase + w。
 void dfs(std::size_t pbase) {
  const std::size_t p0= pbase + w;
  const std::size_t i0= iused;
  int m= 0;
  {
   const u128* P= pbuf.data() + pbase;
   for(int k= 0; k < w; ++k) m+= __builtin_popcountll(u64(P[k] >> 64)) + __builtin_popcountll(u64(P[k]));
  }
  const std::size_t obase= iused;
  alloc_i(m), iused+= m;
  const std::size_t bbase= iused;
  alloc_i(m + 1), iused+= m + 1;
  int* order= ibuf.data() + obase;
  int* bounds= ibuf.data() + bbase;
  int c= colour(pbase, order, bounds);
  for(int i= m; i-- > 0;) {
   // 頂点 order[i] の色は、bounds[c - 1] <= i < bounds[c] を満たす c。
   while(i < (ibuf.data() + bbase)[c - 1]) --c;
   if(int(cur.size()) + c <= best) break;
   const int v= (ibuf.data() + obase)[i];
   cur.push_back(v);
   if(int(cur.size()) > best) best= int(cur.size()), best_v= cur;
   // 子の候補は、P (頂点 order[0..i]) と v の隣接の積。
   alloc_p(w);
   const u128* P= pbuf.data() + pbase;
   u128* child= pbuf.data() + p0;
   bool nonempty= false;
   const u128* a= row(adj, w, v);
   for(int k= 0; k < w; ++k) {
    const u128 x= P[k] & a[k];
    child[k]= x;
    nonempty|= x != 0;
   }
   if(nonempty) {
    pused= p0 + w;
    dfs(p0);
   }
   pused= p0;
   cur.pop_back();
   u128* P2= pbuf.data() + pbase;
   P2[v >> 7]&= ~(u128(1) << (v & 127));
  }
  iused= i0;
  pused= p0;
 }
 // 候補 cand の中での頂点 v の次数 (v と cand の両方に入っている頂点の数)。
 [[gnu::always_inline]] int cand_degree(const u128* cand, int v) const {
  const u128* a= row(adj, w, v);
  int d= 0;
  for(int k= 0; k < w; ++k) {
   const u128 t= a[k] & cand[k];
   d+= __builtin_popcountll(u64(t >> 64)) + __builtin_popcountll(u64(t));
  }
  return d;
 }
 // 貪欲クリーク。候補の全頂点から始めて、候補の中で候補との隣接がいちばん多い頂点を足していく。
 std::vector<int> greedy_clique() const {
  std::vector<u128> cand(w, 0);
  for(int v= 0; v < n; ++v) cand[v >> 7]|= u128(1) << (v & 127);
  std::vector<int> ret;
  while(any_word(cand.data(), w)) {
   int best_v= -1, best_d= -1;
   for(int i= 0; i < w; ++i) {
    u64 lo= u64(cand[i]), hi= u64(cand[i] >> 64);
    for(; lo; lo&= lo - 1) {
     const int v= i * 128 + __builtin_ctzll(lo);
     const int d= cand_degree(cand.data(), v);
     if(best_d < d) best_d= d, best_v= v;
    }
    for(; hi; hi&= hi - 1) {
     const int v= i * 128 + 64 + __builtin_ctzll(hi);
     const int d= cand_degree(cand.data(), v);
     if(best_d < d) best_d= d, best_v= v;
    }
   }
   ret.push_back(best_v);
   const u128* a= row(adj, w, best_v);
   for(int k= 0; k < w; ++k) cand[k]&= a[k];
  }
  return ret;
 }
public:
 Bbmc(const std::vector<u128>& a, int n_, int w_): adj(a), n(n_), w(w_) {}
 // 最大クリークの頂点を、振り直した番号で、探索で選んだ順に返す。
 std::vector<int> run() {
  best_v= greedy_clique();
  best= int(best_v.size());
  // 根の候補は全頂点。
  u128* P= alloc_p(w);
  for(int k= 0; k < w; ++k) P[k]= 0;
  for(int v= 0; v < n; ++v) P[v >> 7]|= u128(1) << (v & 127);
  const std::size_t base= pused;
  pused+= w;
  dfs(base);
  return best_v;
 }
};
// 最大クリークを 1 つ返す。戻り値は元の番号で、探索で選んだ順。
inline std::vector<int> calc(const std::vector<u128>& adj, int n, int w) {
 if(n == 0) return {};
 // 最小幅の順に番号を振り直し、その順に全頂点を貪欲彩色して、色の順を探索の静的な順にする (MCSa と同じ順)。
 const std::vector<int> sl= smallest_last_order(adj, n, w);
 std::vector<int> to_new_sl(n);
 for(int i= 0; i < n; ++i) to_new_sl[sl[i]]= i;
 std::vector<u128> adj_sl= renumber(adj, n, w, to_new_sl);
 const std::vector<int> colour_order= root_colour_order(adj_sl, n, w);
 std::vector<u128>().swap(adj_sl);
 std::vector<int> to_old(n), to_new(n);
 for(int i= 0; i < n; ++i) to_old[i]= sl[colour_order[i]], to_new[to_old[i]]= i;
 const std::vector<u128> adj2= renumber(adj, n, w, to_new);
 Bbmc solver(adj2, n, w);
 const std::vector<int> res= solver.run();
 std::vector<int> ret;
 ret.reserve(res.size());
 for(const int v: res) ret.push_back(to_old[v]);
 return ret;
}
}  // namespace clique_internal
// 最大クリークを 1 つ返す。頂点の並びは選んだ順で、番号の昇順ではない。
template <EdgeRange Es> inline std::vector<int> max_clique(int n, const Es& es) {
 using clique_internal::u128;
 return clique_internal::calc(clique_internal::build(n, es), n, (n + 127) >> 7);
}
// 最大独立集合を 1 つ返す。補グラフの最大クリーク。頂点の並びは選んだ順で、番号の昇順ではない。
template <EdgeRange Es> inline std::vector<int> max_independent_set(int n, const Es& es) {
 using clique_internal::u128;
 std::vector<u128> adj= clique_internal::build(n, es);
 clique_internal::to_complement(adj, n, (n + 127) >> 7);
 return clique_internal::calc(adj, n, (n + 127) >> 7);
}
// 最小頂点被覆を 1 つ返す。番号の昇順。大きさは n - (最大独立集合の大きさ) で、補集合が最大独立集合になる。
template <EdgeRange Es> inline std::vector<int> min_vertex_cover(int n, const Es& es) {
 using clique_internal::u128;
 std::vector<u128> adj= clique_internal::build(n, es);
 clique_internal::to_complement(adj, n, (n + 127) >> 7);
 const std::vector<int> ind= clique_internal::calc(adj, n, (n + 127) >> 7);
 std::vector<char> in(n, 0);
 for(const int v: ind) in[v]= 1;
 std::vector<int> ret;
 ret.reserve(std::size_t(n) - ind.size());
 for(int v= 0; v < n; ++v)
  if(!in[v]) ret.push_back(v);
 return ret;
}
// 空でないクリークを 1 つずつ out(clique) に渡す。clique は選んだ順で、番号の昇順ではない。空のクリークは渡さない。
template <EdgeRange Es, class F> inline void enumerate_cliques(int n, const Es& es, const F& out) {
 using clique_internal::u128;
 const int w= (n + 127) >> 7;
 const std::vector<u128> adj= clique_internal::build(n, es);
 std::vector<u128> buf;
 std::vector<int> deg(n), clique, nbd;
 for(int u= 0; u < n; ++u) deg[u]= clique_internal::count_row(clique_internal::row(adj, w, u), w);
 // 縮退の順に頂点を外す。外す頂点を必ず含むクリークを、外したあとも残る頂点の中の隣接だけから作る。
 int nn= 0;
 auto dfs= [&](auto& dfs, int k) -> void {
  out(clique);
  for(int i= k; i < nn; ++i) {
   const int v= nbd[i];
   const u128* a= clique_internal::row(adj, w, v);
   bool all= 1;
   for(int j= 0; j < w; ++j) all&= (a[j] & buf[j]) == buf[j];
   if(!all) continue;
   clique.push_back(v);
   buf[v >> 7]|= u128(1) << (v & 127);
   dfs(dfs, i + 1);
   clique.pop_back();
   buf[v >> 7]^= u128(1) << (v & 127);
  }
 };
 std::vector<char> unused(n, 1);
 for(int _= n; _--;) {
  int v= 0, min_d= n;
  for(int i= n; i--;)
   if(unused[i] && min_d > deg[i]) v= i, min_d= deg[i];
  clique.assign(1, v);
  buf.assign(w, 0);
  buf[v >> 7]|= u128(1) << (v & 127);
  nbd.clear();
  const u128* a= clique_internal::row(adj, w, v);
  for(int i= 0; i < n; ++i)
   if(((a[i >> 7] >> (i & 127)) & 1) & unused[i]) nbd.push_back(i);
  nn= int(nbd.size());
  dfs(dfs, 0);
  unused[v]= 0;
  for(const int u: nbd) --deg[u];
 }
}
