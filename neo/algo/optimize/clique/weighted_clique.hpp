#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>
#include "neo/algo/optimize/clique/clique.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (n 頂点、辺の並び es) の、重み付きの最大クリークと最大独立集合を 1 つずつ返す。
// 頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)、w は各頂点の重み (0 以上) の並びで、大きさは n。
// 返すのは重みの和が最大のクリーク (独立集合) の頂点の列で、並びは探索で選んだ順 (番号の昇順ではない)。
// 和が最大のクリーク (独立集合) は複数あることがあり、そのうちの 1 つを返す。
// 重みが 0 の頂点は、含んでも和が増えず、隣り合う頂点を減らすだけなので探索から除く。そのため重みがすべて 0 のときは空の列を返す。
// 自己ループは無視し、多重辺は 1 本として扱う。端点が 0 <= v < n の外、w の大きさが n でない、負の重みがあるときは assert で止まる。
// n = 0 なら空の列を返す。
// 算法は分枝限定。n <= 128 では重みが正の頂点だけを、その中での次数の大きい順 (同じなら重みの大きい順、同じなら番号の
// 小さい順) に並べ直し、n >= 129 では全頂点を次数の大きい順 (同じなら重みの大きい順、同じなら番号の小さい順) に並べ直す。
// 隣接と候補集合と色クラスをビット列で持つ (BBMC の重み付き版)。各節で候補をその静的な順に貪欲彩色し、
// 色クラスごとの最大の重みを足した和を上界にする。色クラスは互いに隣り合わないので、そのクラスからクリークに入るのは
// 高々 1 頂点で、重みはクラスの最大の重み以下となる。色の大きいクラスから分枝し、今のクリークの重みと
// 色 1 から c までのクラスの最大の重みの和が最良を超えない枝を切る。
// n <= 128 の探索では、最初の最良は重みの大きい上位 24 頂点のおのおのから始める、候補との隣接を保ちながら
// 重みのいちばん大きい頂点を足していく貪欲クリークのいちばん重いもの。貪欲の和が重みの正の頂点の和と等しくなったら、
// それが最適なので探索しない。n >= 129 の探索では、最初の最良は重みのいちばん大きい頂点から始める 1 本の貪欲クリーク。
// n <= 128 (隣接が 1 語) のときは、候補集合を 1 つの u128 の値で持ち、色クラスの表を深さごとに 1 本の配列に確保する専用の
// 探索を使う。n >= 129 のときは、深さごとに候補集合と色クラスの表を伸びる配列から確保する一般の探索を使う。
// 隣接は頂点ごとに ceil(n / 128) 語の 128 bit の bitset で持つ (clique.hpp と同じ)。作業領域は隣接の n * ceil(n / 128) 語
// (n = 300 で 15 KB、n = 5000 で 3.2 MB、n = 20000 で 50 MB) のほか、n <= 128 では深さごとの色クラスの表
// (深さ 1 あたり int の 2n + 1 個と long long の n + 1 個。その深さに初めて降りたときに確保する) を、n >= 129 では探索の深さぶんの候補集合 (深さ 1 あたり ceil(n / 128) 語) と
// 色クラスの表を持つ。
// 計算量は最悪 2^n。1 節の手数は候補の頂点 1 つにつき隣接の語数に比例する。
namespace weighted_clique_internal {
using clique_internal::u64;
using clique_internal::u128;
// 1 語のビット列の、いちばん小さい 1 の位置。
[[gnu::always_inline]] inline int first_bit1(u128 x) {
 const u64 lo= u64(x);
 return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll(u64(x >> 64));
}
// 1 語のビット列の 1 の数。
[[gnu::always_inline]] inline int popcount1(u128 x) {
 return __builtin_popcountll(u64(x >> 64)) + __builtin_popcountll(u64(x));
}
// n <= 128 専用の分枝限定。adj は根で決めた静的な順に番号を振り直した隣接 (1 行 1 語)、weight はその順の重み。
class WeightedBbmc1 {
 const u128* adj;
 const long long* weight;
 const int n;
 // 深さ depth の色クラスの表。order と bounds は islots[depth]、cw は wslots[depth] に置く。
 // その深さに初めて降りたときに確保するので、浅い探索では使う分だけを持つ。
 std::unique_ptr<int[]> islots[128];
 std::unique_ptr<long long[]> wslots[128];
 int cur[128], clen= 0;
 std::vector<int> best_v;
 long long best= 0;
 u128 posmask= 0;
 long long possum= 0;
 // 候補 P を静的な順に貪欲彩色する。order に色クラスの順の頂点を、bounds に色クラスの終わり (除く) を、
 // cw に色 1 から c までのクラスの最大の重みの和を書いて、色の数を返す。
 [[gnu::always_inline]] int colour(u128 P, int* order, int* bounds, long long* cw) {
  u128 U= P;
  int idx= 0, colors= 0;
  bounds[0]= 0, cw[0]= 0;
  while(U) {
   ++colors;
   u128 Q= U;
   long long mw= 0;
   const int start= idx;
   while(Q) {
    const int v= first_bit1(Q);
    if(mw < weight[v]) mw= weight[v];
    order[idx++]= v;
    const u128 bit= u128(1) << v;
    U&= ~bit;
    Q&= ~bit;
    Q&= ~adj[v];
   }
   // クラスの中を逆順にし、後ろからたどると静的な順 (次数の大きい順) の先頭から試すようにする。
   std::reverse(order + start, order + idx);
   bounds[colors]= idx;
   cw[colors]= cw[colors - 1] + mw;
  }
  return colors;
 }
 // 候補 P から分枝する。cur_w は今のクリークの重みの和、depth は根からの深さ。
 void dfs(u128 P, long long cur_w, int depth) {
  const int m= popcount1(P);
  if(!islots[depth]) {
   islots[depth].reset(new int[std::size_t(2) * n + 1]);
   wslots[depth].reset(new long long[n + 1]);
  }
  int* order= islots[depth].get();
  int* bounds= order + n;
  long long* cw= wslots[depth].get();
  const int colors= colour(P, order, bounds, cw);
  if(cur_w + cw[colors] <= best) return;
  int c= colors;
  for(int i= m; i-- > 0;) {
   while(i < bounds[c - 1]) --c;
   if(cur_w + cw[c] <= best) break;
   const int v= order[i];
   const long long nw= cur_w + weight[v];
   cur[clen++]= v;
   if(nw > best) best= nw, best_v.assign(cur, cur + clen);
   const u128 child= P & adj[v];
   if(child) dfs(child, nw, depth + 1);
   --clen;
   P&= ~(u128(1) << v);
  }
 }
 // cand の 1 のうち、重みがいちばん大きい頂点。同じ重みなら添字の小さい方。
 [[gnu::always_inline]] int heaviest_bit(u128 cand) const {
  int ret= -1;
  u64 lo= u64(cand), hi= u64(cand >> 64);
  for(; lo; lo&= lo - 1) {
   const int v= __builtin_ctzll(lo);
   if(ret < 0 || weight[ret] < weight[v]) ret= v;
  }
  for(; hi; hi&= hi - 1) {
   const int v= 64 + __builtin_ctzll(hi);
   if(ret < 0 || weight[ret] < weight[v]) ret= v;
  }
  return ret;
 }
 // start から始め、候補との隣接を保ちながら重みのいちばん大きい頂点を足していく。
 void greedy_from(int start, int* pick, int& plen, long long& sum) {
  plen= 1;
  pick[0]= start;
  sum= weight[start];
  u128 cand= adj[start] & posmask;
  while(cand) {
   const int v= heaviest_bit(cand);
   pick[plen++]= v, sum+= weight[v];
   cand&= adj[v];
  }
 }
 // 最初の最良: 重みの大きい上位 K 個の頂点のおのおのから始める貪欲クリークのいちばん重いもの。
 void greedy() {
  int starts[128];
  int cnt= 0;
  for(int v= 0; v < n; ++v)
   if((posmask >> v) & 1) starts[cnt++]= v;
  constexpr int K= 24;
  const auto by_weight= [&](int a, int b) {
   if(weight[a] != weight[b]) return weight[a] > weight[b];
   return a < b;
  };
  int use= cnt;
  if(cnt > K) {
   std::partial_sort(starts, starts + K, starts + cnt, by_weight);
   use= K;
  } else {
   std::sort(starts, starts + cnt, by_weight);
  }
  int pick[128];
  int plen= 0;
  for(int i= 0; i < use; ++i) {
   long long sum= 0;
   greedy_from(starts[i], pick, plen, sum);
   if(sum > best) best= sum, best_v.assign(pick, pick + plen);
   if(best == possum) return;
  }
 }
public:
 WeightedBbmc1(const std::vector<u128>& a, const std::vector<long long>& w)
     : adj(a.data()), weight(w.data()), n(int(w.size())) {}
 // 最大重みクリークの頂点を、振り直した番号で、探索で選んだ順に返す。
 std::vector<int> run() {
  for(int v= 0; v < n; ++v)
   if(weight[v] > 0) posmask|= u128(1) << v, possum+= weight[v];
  if(!posmask) return best_v;
  best_v.reserve(n);
  greedy();
  if(best == possum) return best_v;
  // 根の候補は重みが正の頂点。
  dfs(posmask, 0, 0);
  return best_v;
 }
};
// 候補集合と色クラスをビット列のまま持つ分枝限定 (n >= 129)。adj は根で決めた静的な順に番号を振り直した隣接で、weight はその順の重み。
class WeightedBbmc {
 const std::vector<u128>& adj;
 const int words;
 const std::vector<long long>& weight;
 std::vector<u128> pbuf, posmask;
 std::size_t pused= 0;
 std::vector<int> ibuf;
 std::size_t iused= 0;
 std::vector<long long> wbuf;
 std::size_t wused= 0;
 std::vector<int> cur, best_v;
 long long best= 0;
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
 // wbuf の wused から need 個を確保して先頭を返す。
 [[gnu::always_inline]] long long* alloc_w(std::size_t need) {
  if(wbuf.size() < wused + need) wbuf.resize(std::max(wused + need, wbuf.size() * 2 + 16));
  return wbuf.data() + wused;
 }
 // 深さ pbase の候補 P を静的な順に貪欲彩色する。order に色クラスの順の頂点を、bounds に色クラスの終わり (除く) を、
 // cw に色 1 から c までのクラスの最大の重みの和を書いて、色の数を返す。
 int colour(std::size_t pbase, int* order, int* bounds, long long* cw) {
  const std::size_t upos= pbase + words;
  u128* U= alloc_p(2 * words);
  u128* Q= U + words;
  {
   const u128* P= pbuf.data() + pbase;
   for(int k= 0; k < words; ++k) U[k]= P[k];
  }
  int idx= 0, colors= 0;
  bounds[0]= 0, cw[0]= 0;
  while(clique_internal::any_word(U, words)) {
   ++colors;
   for(int k= 0; k < words; ++k) Q[k]= U[k];
   const int start= idx;
   long long mw= 0;
   while(clique_internal::any_word(Q, words)) {
    const int v= clique_internal::first_bit(Q, words);
    if(mw < weight[v]) mw= weight[v];
    order[idx++]= v;
    U[v >> 7]&= ~(u128(1) << (v & 127));
    Q[v >> 7]&= ~(u128(1) << (v & 127));
    const u128* a= clique_internal::row(adj, words, v);
    for(int k= 0; k < words; ++k) Q[k]&= ~a[k];
   }
   // クラスの中を逆順にし、後ろからたどると静的な順 (次数の大きい順) の先頭から試すようにする。
   std::reverse(order + start, order + idx);
   bounds[colors]= idx;
   cw[colors]= cw[colors - 1] + mw;
  }
  pused= upos;
  return colors;
 }
 // 深さ pbase の候補 P から分枝する。呼ぶときは pused = pbase + words。cur_w は今のクリークの重みの和。
 void dfs(std::size_t pbase, long long cur_w) {
  const std::size_t p0= pbase + words;
  const std::size_t i0= iused;
  const std::size_t w0= wused;
  int m= 0;
  {
   const u128* P= pbuf.data() + pbase;
   for(int k= 0; k < words; ++k) m+= __builtin_popcountll(u64(P[k] >> 64)) + __builtin_popcountll(u64(P[k]));
  }
  const std::size_t obase= iused;
  alloc_i(m), iused+= m;
  const std::size_t bbase= iused;
  alloc_i(m + 1), iused+= m + 1;
  const std::size_t cbase= wused;
  alloc_w(m + 1), wused+= m + 1;
  int* order= ibuf.data() + obase;
  int* bounds= ibuf.data() + bbase;
  long long* cw= wbuf.data() + cbase;
  const int colors= colour(pbase, order, bounds, cw);
  if(cur_w + cw[colors] <= best) {
   iused= i0, wused= w0, pused= p0;
   return;
  }
  int c= colors;
  for(int i= m; i-- > 0;) {
   // 子の再帰で ibuf と wbuf が伸びうるので、添字から毎回取り直す。
   // 頂点 order[i] の色は、bounds[c - 1] <= i < bounds[c] を満たす c。
   while(i < ibuf.data()[bbase + c - 1]) --c;
   if(cur_w + wbuf.data()[cbase + c] <= best) break;
   const int v= ibuf.data()[obase + i];
   const long long nw= cur_w + weight[v];
   cur.push_back(v);
   if(nw > best) best= nw, best_v= cur;
   // 子の候補は、P (頂点 order[0..i]) と v の隣接の積。
   alloc_p(words);
   const u128* P= pbuf.data() + pbase;
   u128* child= pbuf.data() + p0;
   bool nonempty= false;
   const u128* a= clique_internal::row(adj, words, v);
   for(int k= 0; k < words; ++k) {
    const u128 x= P[k] & a[k];
    child[k]= x;
    nonempty|= x != 0;
   }
   if(nonempty) {
    pused= p0 + words;
    dfs(p0, nw);
    pused= p0;
   }
   cur.pop_back();
   u128* P2= pbuf.data() + pbase;
   P2[v >> 7]&= ~(u128(1) << (v & 127));
  }
  iused= i0, wused= w0, pused= p0;
 }
 // cand の 1 のうち、重みがいちばん大きい頂点。同じ重みなら添字の小さい方。
 [[gnu::always_inline]] int heaviest_bit(const std::vector<u128>& cand) const {
  int ret= -1;
  for(int k= 0; k < words; ++k) {
   u64 lo= u64(cand[k]), hi= u64(cand[k] >> 64);
   for(; lo; lo&= lo - 1) {
    const int v= (k << 7) + __builtin_ctzll(lo);
    if(ret < 0 || weight[ret] < weight[v]) ret= v;
   }
   for(; hi; hi&= hi - 1) {
    const int v= (k << 7) + 64 + __builtin_ctzll(hi);
    if(ret < 0 || weight[ret] < weight[v]) ret= v;
   }
  }
  return ret;
 }
 // 最初の最良: 重みのいちばん大きい頂点から、候補との隣接を保ちながら重みのいちばん大きい頂点を足していく。
 void greedy() {
  std::vector<u128> cand= posmask;
  std::vector<int> pick;
  long long sum= 0;
  while(true) {
   const int v= heaviest_bit(cand);
   if(v < 0) break;
   pick.push_back(v), sum+= weight[v];
   const u128* a= clique_internal::row(adj, words, v);
   for(int k= 0; k < words; ++k) cand[k]&= a[k];
  }
  if(sum > best) best= sum, best_v= pick;
 }
public:
 WeightedBbmc(const std::vector<u128>& a, int words_, const std::vector<long long>& w): adj(a), words(words_), weight(w) {}
 // 最大重みクリークの頂点を、振り直した番号で、探索で選んだ順に返す。
 std::vector<int> run() {
  posmask.assign(words, 0);
  bool any= false;
  for(int v= 0; v < int(weight.size()); ++v)
   if(weight[v] > 0) posmask[v >> 7]|= u128(1) << (v & 127), any= true;
  if(!any) return best_v;
  greedy();
  // 根の候補は重みが正の頂点。
  u128* P= alloc_p(words);
  for(int k= 0; k < words; ++k) P[k]= posmask[k];
  const std::size_t base= pused;
  pused+= words;
  dfs(base, 0);
  return best_v;
 }
};
// 隣接 (元の番号) と重みから最大重みクリークを解く (n >= 129)。戻り値は元の番号で、探索で選んだ順。
inline std::vector<int> calc(const std::vector<u128>& adj, int n, int words, const std::vector<long long>& w) {
 if(n == 0) return {};
 bool any= false;
 for(int v= 0; v < n; ++v) any|= w[v] > 0;
 if(!any) return {};
 // 次数の大きい順 (同じなら重みの大きい順、同じなら番号の小さい順) に番号を振り直す。
 std::vector<int> order(n);
 std::vector<int> deg(n);
 for(int v= 0; v < n; ++v) {
  order[v]= v;
  deg[v]= clique_internal::count_row(clique_internal::row(adj, words, v), words);
 }
 std::sort(order.begin(), order.end(), [&](int a, int b) {
  if(deg[a] != deg[b]) return deg[a] > deg[b];
  if(w[a] != w[b]) return w[a] > w[b];
  return a < b;
 });
 std::vector<int> to_new(n);
 std::vector<long long> nw(n);
 for(int i= 0; i < n; ++i) to_new[order[i]]= i, nw[i]= w[order[i]];
 const std::vector<u128> adj2= clique_internal::renumber(adj, n, words, to_new);
 WeightedBbmc solver(adj2, words, nw);
 const std::vector<int> res= solver.run();
 std::vector<int> ret;
 ret.reserve(res.size());
 for(const int v: res) ret.push_back(order[v]);
 return ret;
}
// n <= 128 のときの探索。重みが正の頂点だけを振り直し、1 語の隣接を組み直して WeightedBbmc1 に渡す。
// complement が真なら補グラフ (最大独立集合) を解く。
template <EdgeRange Es>
inline std::vector<int> calc1(int n, const Es& es, const std::vector<long long>& w, bool complement) {
 if(n == 0) return {};
 std::vector<u128> adj(n);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  const int a= int(a0), b= int(b0);
  assert(0 <= a && a < n && 0 <= b && b < n);
  if(a == b) continue;
  adj[a]|= u128(1) << b;
  adj[b]|= u128(1) << a;
 }
 u128 pos= 0;
 for(int v= 0; v < n; ++v)
  if(w[v] > 0) pos|= u128(1) << v;
 if(!pos) return {};
 int ord[128];
 int deg[128];
 int cnt= 0;
 for(int v= 0; v < n; ++v)
  if((pos >> v) & 1) ord[cnt++]= v;
 for(int i= 0; i < cnt; ++i) {
  const int v= ord[i];
  const int d= popcount1(adj[v] & pos);
  deg[v]= complement ? cnt - 1 - d : d;
 }
 // 次数 (補グラフなら補グラフでの次数) の大きい順、同じなら重みの大きい順、同じなら番号の小さい順。
 std::sort(ord, ord + cnt, [&](int a, int b) {
  if(deg[a] != deg[b]) return deg[a] > deg[b];
  if(w[a] != w[b]) return w[a] > w[b];
  return a < b;
 });
 int to_new[128];
 long long nw[128];
 for(int i= 0; i < cnt; ++i) to_new[ord[i]]= i, nw[i]= w[ord[i]];
 std::vector<u128> adj2(cnt);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  const int a= int(a0), b= int(b0);
  if(a == b) continue;
  const int ra= (w[a] > 0) ? to_new[a] : -1;
  const int rb= (w[b] > 0) ? to_new[b] : -1;
  if(ra < 0 || rb < 0) continue;
  adj2[ra]|= u128(1) << rb;
  adj2[rb]|= u128(1) << ra;
 }
 if(complement) {
  const u128 all= cnt == 128 ? ~u128(0) : (u128(1) << cnt) - 1;
  for(int i= 0; i < cnt; ++i) adj2[i]= all & ~(adj2[i] | (u128(1) << i));
 }
 const std::vector<long long> nwv(nw, nw + cnt);
 WeightedBbmc1 solver(adj2, nwv);
 const std::vector<int> res= solver.run();
 std::vector<int> ret;
 ret.reserve(res.size());
 for(const int v: res) ret.push_back(ord[v]);
 return ret;
}
inline void check_weights(const std::vector<long long>& w, int n) {
 assert(n >= 0);
 assert(w.size() == std::size_t(n));
 for(int v= 0; v < n; ++v) assert(w[v] >= 0);
}
}  // namespace weighted_clique_internal
// 重み付きの最大クリークを 1 つ返す。重みは 0 以上で、和が最大のクリークの頂点の列を選んだ順 (昇順でない) に返す。
template <EdgeRange Es>
inline std::vector<int> max_weight_clique(int n, const Es& es, const std::vector<long long>& w) {
 using weighted_clique_internal::u128;
 weighted_clique_internal::check_weights(w, n);
 if(n == 0) return {};
 if(n <= 128) return weighted_clique_internal::calc1(n, es, w, false);
 const int words= (n + 127) >> 7;
 const std::vector<u128> adj= clique_internal::build(n, es);
 return weighted_clique_internal::calc(adj, n, words, w);
}
// 重み付きの最大独立集合を 1 つ返す。補グラフの最大重みクリーク。頂点の並びは選んだ順 (昇順でない)。
template <EdgeRange Es>
inline std::vector<int> max_weight_independent_set(int n, const Es& es, const std::vector<long long>& w) {
 using weighted_clique_internal::u128;
 weighted_clique_internal::check_weights(w, n);
 if(n == 0) return {};
 if(n <= 128) return weighted_clique_internal::calc1(n, es, w, true);
 const int words= (n + 127) >> 7;
 std::vector<u128> adj= clique_internal::build(n, es);
 clique_internal::to_complement(adj, n, words);
 return weighted_clique_internal::calc(adj, n, words, w);
}
