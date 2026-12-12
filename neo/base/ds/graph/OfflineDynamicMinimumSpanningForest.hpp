#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>
// 全動的最小全域森のオフライン版。重みつきの辺を足したり消したりしながら、その時点の最小全域森の重みの和を答える。
// 操作を先に全部積んでから solve を 1 回呼ぶ。solve は操作をブロック (平方分割) に分け、ブロックの中で変わらない辺を
// 縮約と削減で小さくしてから、各時点の答えを小さいグラフの Kruskal で出す。
//   OfflineDynamicMinimumSpanningForest<W> f(n);
//   int id = f.link(u, v, w);  // 辺 (u, v, w) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい
//   f.cut(id);                 // 辺の番号 id の辺を消す。生きている辺を指すこと
//   f.cut(u, v);               // 生きている辺 (u, v) のうち、最後に link したものを消す
//   f.query();                 // その時点の最小全域森の重みの和を記録する
//   f.solve(block)             // query の答えを、積んだ順に返す。solve を 2 回呼んでも同じ答えが返る
// cut(id) と cut(u, v) は混ぜてよい。cut(u, v) は、cut(id) で消した辺を選ばず、その組で生きている辺のうち最後に
// link したものを消す。消した辺の番号をもう一度消すことと、範囲の外の番号は前提の違反 (デバッグでは assert で止まる)。
// 問いは「その時点の最小全域森の重みの和」で、連結でないグラフでも成分ごとの森の重みの和を返す (失敗にはしない)。
// 自己ループは森に入らない。平行辺は辺の番号で区別する。重み W は整数型 (既定 int)。答えの和は long long で返すので、
// 和が long long に収まること。
//
// 中身: 操作を B 個ずつのブロックに分け、ブロックごとに次を行う。
//   1. ブロックの始めに生きていて、ブロックの中で触られない辺 (残る辺) の最小全域森 T0 を作り、入らない辺を捨てる。
//   2. ブロックの中で触られる辺 (変わる辺) をすべて重み -∞ として先に union し、T0 の辺を重みの順に見て、
//      選ばれた辺を縮約して base に足す。縮約したあとに残る頂点と辺は O(B) 個になる。
//   3. ブロックの中の操作を順に適用し、問いのたびに小さいグラフで Kruskal をやり直して base に足す。
// 生きている辺の配列は solve の中で作り直すので、solve を 2 回呼んでも状態が残らない。
namespace offline_dynamic_msf_internal {
// 2 つの頂点の組から、その組で最後に link した辺を引く表。開番地法で、消さないので墓標が要らない。
class PairTable {
 static constexpr unsigned long long kEmpty= ~0ull;
 std::vector<unsigned long long> keys= std::vector<unsigned long long>(4, kEmpty);
 std::vector<int> vals= std::vector<int>(4, -1);
 std::size_t mask= 3, shift= 62, count= 0;
 std::size_t slot(unsigned long long k) const { return std::size_t((k * 0x9E3779B97F4A7C15ull) >> shift); }
 void rehash() {
  std::vector<unsigned long long> old_keys;
  std::vector<int> old_vals;
  old_keys.swap(keys), old_vals.swap(vals);
  const std::size_t cap= (mask + 1) << 1;
  --shift, mask= cap - 1, count= 0;
  keys.assign(cap, kEmpty), vals.assign(cap, -1);
  for (std::size_t i= 0; i < old_keys.size(); ++i)
   if (old_keys[i] != kEmpty) set(old_keys[i], old_vals[i]);
 }

 public:
 // 組の先頭 (最後に link した辺)。無ければ -1。
 int get(unsigned long long k) const {
  for (std::size_t h= slot(k);; h= (h + 1) & mask) {
   if (keys[h] == k) return vals[h];
   if (keys[h] == kEmpty) return -1;
  }
 }
 // 組の先頭を v にする。組が無ければ足す。
 void set(unsigned long long k, int v) {
  if ((count + 1) * 2 > mask + 1) rehash();
  std::size_t h= slot(k);
  while (keys[h] != kEmpty && keys[h] != k) h= (h + 1) & mask;
  if (keys[h] == kEmpty) keys[h]= k, ++count;
  vals[h]= v;
 }
};
// 素集合の合併。根は p[x] < 0 で、その絶対値が大きさ。find は道の半分を縮める。
class Dsu {
 std::vector<int> p;

 public:
 explicit Dsu(int n= 0): p(n, -1) {}
 void init(int n) { p.assign(n, -1); }
 int find(int x) {
  while (p[x] >= 0) {
   if (p[p[x]] >= 0) p[x]= p[p[x]];
   x= p[x];
  }
  return x;
 }
 bool unite(int a, int b) {
  a= find(a), b= find(b);
  if (a == b) return false;
  if (p[a] > p[b]) std::swap(a, b);
  p[a]+= p[b], p[b]= a;
  return true;
 }
};
}  // namespace offline_dynamic_msf_internal
template <class W = int> class OfflineDynamicMinimumSpanningForest {
 static_assert(std::is_integral_v<W>, "OfflineDynamicMinimumSpanningForest の W は整数型 (int など) を渡す");
 struct Op {
  unsigned kind;  // 0: link(id), 1: cut(id), 2: query
  int id;
 };
 struct Red {
  long long w;
  int a, b, id;  // id が -1 の辺は、ブロックの中で常に生きている
 };
 int n_= 0;
 std::vector<int> eu_, ev_, prev_, next_;  // 同じ端点の組で、1 つ前 (古い) と 1 つ後 (新しい) に link した生きている辺。-1 は無し
 std::vector<W> ew_;
 std::vector<char> removed_;  // cut で消したか。二度消しを assert で見るため
 std::vector<Op> ops_;
 offline_dynamic_msf_internal::PairTable head_;
 static unsigned long long key_of(int u, int v) {
  if (u > v) std::swap(u, v);
  return (unsigned long long)(unsigned)u << 32 | (unsigned)v;
 }

 public:
 explicit OfflineDynamicMinimumSpanningForest(int n= 0): n_(n) {}
 int size() const { return n_; }
 // 辺 (u, v, w) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい。
 int link(int u, int v, W w) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  const unsigned long long k= key_of(u, v);
  const int id= int(ew_.size()), h= head_.get(k);
  eu_.push_back(u), ev_.push_back(v), ew_.push_back(w), removed_.push_back(0);
  prev_.push_back(h), next_.push_back(-1);
  if (h >= 0) next_[h]= id;
  head_.set(k, id);
  ops_.push_back({0u, id});
  return id;
 }
 // 辺の番号 id の辺を消す。生きている辺を指すこと。消した辺をもう一度消すことと、範囲の外の番号は前提の違反。
 void cut(int id) {
  assert(0 <= id && id < int(ew_.size()));
  assert(!removed_[id]);
  removed_[id]= 1;
  const int o= prev_[id], nw= next_[id];
  if (nw >= 0) prev_[nw]= o;
  else head_.set(key_of(eu_[id], ev_[id]), o);
  if (o >= 0) next_[o]= nw;
  prev_[id]= next_[id]= -1;
  ops_.push_back({1u, id});
 }
 // 生きている辺 (u, v) のうち、最後に link したものを消す。生きている辺が無いときは前提の違反。
 void cut(int u, int v) {
  const unsigned long long k= key_of(u, v);
  const int id= head_.get(k);
  assert(id >= 0);
  cut(id);
 }
 // その時点の最小全域森の重みの和を記録する。
 void query() { ops_.push_back({2u, 0}); }
 // 積んだ操作を先頭から再生し、query の答えを順に返す。block は 1 ブロックの操作の数。
 std::vector<long long> solve(int block= 1500) {
  std::vector<long long> ans;
  const int m= int(ew_.size()), q= int(ops_.size());
  if (q == 0) return ans;
  if (block < 1) block= 1;
  // 重みの順 (同じ重みは辺の番号の順) に 1 回だけ並べる。
  std::vector<int> ord(m);
  for (int i= 0; i < m; ++i) ord[i]= i;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) { return ew_[a] != ew_[b] ? ew_[a] < ew_[b] : a < b; });
  std::vector<char> alive(std::size_t(m), 0);
  std::vector<unsigned> stamp(std::size_t(m), 0);
  std::vector<int> t0, forced, unforced, touched, verts;
  std::vector<Red> red;
  offline_dynamic_msf_internal::Dsu keep(n_), small(0);
  for (int l= 0, blk= 1; l < q; l+= block, ++blk) {
   const int r= std::min(q, l + block);
   // ブロックの中で触られる辺。ブロックの始めに死んでいても、足される辺も入れる。
   touched.clear();
   for (int i= l; i < r; ++i) {
    if (ops_[i].kind == 2) continue;
    const int id= ops_[i].id;
    if (stamp[id] != unsigned(blk)) stamp[id]= unsigned(blk), touched.push_back(id);
   }
   // 残る辺 (ブロックの始めに生きていて、触られない辺) の最小全域森 T0。T0 に入らない辺は捨てる。
   keep.init(n_), t0.clear();
   for (const int id : ord)
    if (alive[id] && stamp[id] != unsigned(blk) && keep.unite(eu_[id], ev_[id])) t0.push_back(id);
   // 変わる辺をすべて重み -∞ として先に union し、T0 を重みの順に見る。選ばれた辺は縮約できる。
   keep.init(n_);
   for (const int id : touched) keep.unite(eu_[id], ev_[id]);
   forced.clear(), unforced.clear();
   for (const int id : t0) {
    if (keep.unite(eu_[id], ev_[id])) forced.push_back(id);
    else unforced.push_back(id);
   }
   // 縮約した辺の重みを base に足し、縮約したあとの頂点を、変わる辺の端点の成分だけにする。
   keep.init(n_), verts.clear();
   long long base= 0;
   for (const int id : forced) keep.unite(eu_[id], ev_[id]), base+= (long long)ew_[id];
   for (const int id : touched) verts.push_back(keep.find(eu_[id])), verts.push_back(keep.find(ev_[id]));
   std::sort(verts.begin(), verts.end());
   verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
   const int vn= int(verts.size());
   auto loc= [&](int v) {
    const int c= keep.find(v);
    const int i= int(std::lower_bound(verts.begin(), verts.end(), c) - verts.begin());
    assert(i < vn && verts[i] == c);
    return i;
   };
   // 小さいグラフの辺。縮約されなかった T0 の辺 (常に生きている) と、変わる辺を重みの順に 1 回だけ並べる。
   red.clear(), red.reserve(unforced.size() + touched.size());
   for (const int id : unforced) {
    const int a= loc(eu_[id]), b= loc(ev_[id]);
    if (a != b) red.push_back({(long long)ew_[id], a, b, -1});
   }
   for (const int id : touched) red.push_back({(long long)ew_[id], loc(eu_[id]), loc(ev_[id]), id});
   std::sort(red.begin(), red.end(), [](const Red& x, const Red& y) { return x.w != y.w ? x.w < y.w : x.id < y.id; });
   // ブロックの中の操作を順に適用し、問いのたびに小さいグラフで Kruskal をやり直す。
   for (int i= l; i < r; ++i) {
    const Op& op= ops_[i];
    if (op.kind == 0) alive[op.id]= 1;
    else if (op.kind == 1) alive[op.id]= 0;
    else {
     small.init(vn);
     long long w= base;
     for (const Red& e : red)
      if ((e.id < 0 || alive[e.id]) && small.unite(e.a, e.b)) w+= e.w;
     ans.push_back(w);
    }
   }
  }
  return ans;
 }
};
