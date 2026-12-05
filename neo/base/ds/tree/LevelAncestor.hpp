#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/tree/LongPathDecomposition.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 木の k 個上の祖先 (level ancestor) を O(1) で答える。骨格 Tree を受け、前処理は build で済ませる。
//   LevelAncestor la(t);  // t は作ったあとに捨ててよい
//   la.la(v, k);          // v の k 個上の祖先 (0 <= k <= depth(v))
// 長さ優先の分解の道を上へ道の長さだけ伸ばした ladder と、道の終わり (葉) にだけ持つ 2 の冪の飛び先の表で答える。
// v の道の終わりを b とすると、v から k 個上は b から K = k + height(v) 個上なので、b の 2^j 個上
// (j = floor(log2 K)) へ飛び、残り (< 2^j) を ladder で引く。飛んだ先の頂点 u は下に 2^j 個以上の頂点を持つので、
// u の道の ladder は残りを必ず覆う。問いは分岐 1 つと、表と ladder をそれぞれ 1 回引くだけでよい。
// 表は道ごとに floor(log2(depth(終わり))) + 1 個で、道の数と深さによる。深さ 5 * 10^5 の道なら 1 本に 19 個、
// 深い道がたくさんある木 (毛虫) では頂点の半数ほどに 18 個ずつになる。ladder は頂点あたり 2 個以下。
// 表には頂点ではなく ladder での位置を入れるので、問いで頂点から位置を引き直さない。
// 位置の順 (行きがけ順) の 1 回の走査で、根からの道 (last_at_depth) から表を引く。
// 再帰しない。前処理は O(N + 表の大きさ)。
class LevelAncestor {
 using Vec= std::vector<int, alloc_internal::AllocNoInit<int>>;
 template <std::size_t OFF> using VecOff= std::vector<int, alloc_internal::AllocNoInit<int, OFF>>;
 Vec ladder_;          // 道を上へ道の長さだけ伸ばした列 (頂点)
 VecOff<64> lpos_;     // 頂点 → ladder での位置
 VecOff<128> hgt_;     // 頂点 → 道の終わりまでの距離 (部分木の高さ)
 VecOff<192> toff_;    // 頂点 → その道の表の始まり
 VecOff<256> tab_;     // 道の終わりごとの、2^j 個上の祖先の ladder での位置
 VecOff<320> dep_;     // 頂点 → 深さ (引数の検査だけに使う)
 int n_= 0;
public:
 LevelAncestor()= default;
 explicit LevelAncestor(const Tree& t) { build(t); }
 void build(const Tree& t) {
  n_= int(t.size());
  ladder_.clear(), lpos_.assign(n_, 0), hgt_.assign(n_, 0), toff_.assign(n_, -1), dep_.assign(n_, 0), tab_.clear();
  if(n_ <= 0) return;
  LongPathDecomposition lp(t);
  // 1. ladder。道の頭から長い子をたどって区画を配り、区画の前には頭の祖先を道の長さだけ置く (根で切る)。
  // 祖先はまず頭に近い順に積み、その区画を反転して一番上の祖先から並べる。
  ladder_.reserve(std::size_t(2) * n_);
  for(int i= 0; i < n_; ++i) {
   const int h= t.to_vertex(i);
   if(lp.head(h) != h) continue;
   const int len= lp.chain_length(h), ext= std::min(len, t.depth(h));
   const std::size_t base= ladder_.size();
   int x= t.parent(h);
   for(int k= 0; k < ext; ++k) ladder_.push_back(x), x= t.parent(x);
   std::reverse(ladder_.begin() + base, ladder_.end());
   int y= h;
   for(int k= 0; k < len; ++k) lpos_[y]= int(ladder_.size()), ladder_.push_back(y), y= lp.long_child(y);
  }
  for(int v= 0; v < n_; ++v) hgt_[v]= lp.height(v), dep_[v]= t.depth(v);
  // 2. 飛び先の表。位置の順 (行きがけ順) に回すと、last_at_depth[d] が v の深さ d の祖先になる。
  // 道の終わり (葉) の所で 2^j 個上の祖先の ladder の位置を積み、その道の頂点に表の始まりを配る。
  std::size_t tab_size= 0;
  for(int v= 0; v < n_; ++v)
   if(hgt_[v] == 0) tab_size+= std::size_t(dep_[v] ? 32 - __builtin_clz(unsigned(dep_[v])) : 0);
  std::vector<int> last_at_depth(std::size_t(*std::max_element(dep_.begin(), dep_.end())) + 1);
  tab_.reserve(tab_size);
  for(int i= 0; i < n_; ++i) {
   const int v= t.to_vertex(i), d= dep_[v];
   last_at_depth[std::size_t(d)]= v;
   if(hgt_[v] != 0) continue;
   // 根 (d = 0) は上に行けないので 0 個。あるなら floor(log2(d)) + 1 個 (2^0, 2^1, ..., 2^(floor(log2 d)))。
   const int cnt= d ? 32 - __builtin_clz(unsigned(d)) : 0, off= int(tab_.size());
   for(int j= 0; j < cnt; ++j) tab_.push_back(lpos_[last_at_depth[std::size_t(d - (1 << j))]]);
   for(int y= lp.head(v); y >= 0; y= lp.long_child(y)) toff_[y]= off;
  }
 }
 [[gnu::always_inline]] int la(int v, int k) const {
  assert(0 <= k && k <= dep_[v]);
  if(!k) return v;
  const int up= k + hgt_[v], j= 31 - __builtin_clz(unsigned(up));
  return ladder_[std::size_t(tab_[std::size_t(toff_[v] + j)] - (up - (1 << j)))];
 }
 [[gnu::always_inline]] int size() const { return n_; }
};
