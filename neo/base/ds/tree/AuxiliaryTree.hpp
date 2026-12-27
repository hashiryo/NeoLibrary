#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>
#include "neo/base/ds/tree/LCA.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 補助木 (auxiliary tree、virtual tree)。骨格 Tree と O(1) の LCA を受ける。
//   AuxiliaryTree at(t, lca);       // t は lca を組んだ木
//   auto r= at.build(vs);           // 頂点の集合。順不同で重複してよい。O(k log k)
//   auto r= at.build_presorted(vs); // 骨格の位置の昇順に並べた集合。O(k)
// 補助木は、集合 S と、S の 2 頂点ずつの LCA を足した木 (S の頂点はすべて残り、S に無い頂点は LCA だけ)。
// 返すもの:
//   vertices  補助木の頂点を骨格の位置の順に並べたもの。骨格の位置は行きがけ順なので、これは補助木の
//             行きがけ順と同じ。添字の大きい方から回れば、子が親より先に来る
//   parent    vertices[i] の補助木での親の添字。補助木の根は -1
//   terminal  vertices[i] が入力の何番目の頂点か。LCA で足した頂点は -1
// 補助木の辺 u -> v は骨格の道なので、辺の長さは depth(v) - depth(u) で引ける。S の頂点の数 k に
// 対して、補助木の頂点は 2k - 1 個以下、深さは骨格と同じ。k = 0 なら空、k = 1 ならその頂点 1 個。
// 入力の頂点は骨格の 1 つの木の頂点であること (別の木を混ぜると assert で止まる)。
// 作業の配列は呼び出しをまたいで使い回す。返す範囲は、このオブジェクトが生きていて、次に build か
// build_presorted を呼ぶまで有効。再帰しない。
class AuxiliaryTree {
 using u64= std::uint64_t;
 const Tree* t_= nullptr;
 const LCA* lca_= nullptr;
 // build の作業。key_ は (位置 << 32) | 入力の添字。
 std::vector<u64> key_;
 std::vector<int> tv_, lv_;  // 終端 (位置の順) と、隣り合う終端の lca (位置の順)
 // 補助木の頂点。build では位置の順、build_presorted では作った順に並ぶ。
 // par_ は添字どうしの親、term_ は入力の添字 (LCA で足した頂点は -1)。
 std::vector<int> av_, par_, term_;
 std::vector<int> st_;  // build: 位置の順に見るときの祖先のスタック / build_presorted: 作る途中の道と、行きがけ順の DFS のスタック
 // build_presorted の作業。子のつながりは、最後の子 (last_) から前の兄弟 (prev_) を逆向きにたどる形にする。
 // rank_ は作った順の添字 → 出力の添字。
 std::vector<int> last_, prev_, rank_;
 // 出力 (位置の順)。build と、作った順がそのまま位置の順になる build_presorted は av_ などをそのまま返すので使わない。
 std::vector<int> ov_, op_, ot_;
 static std::span<const int> span_of(const std::vector<int>& v, std::size_t n) { return {v.data(), n}; }
public:
 struct Result {
  std::span<const int> vertices, parent, terminal;
  std::size_t size() const { return vertices.size(); }
 };
 AuxiliaryTree()= default;
 explicit AuxiliaryTree(const Tree& t, const LCA& lca): t_(&t), lca_(&lca) {}
 // 集合を渡す。順不同で重複してよい。O(k log k)。
 Result build(std::span<const int> vs) {
  assert(t_ != nullptr && lca_ != nullptr);
  const Tree& t= *t_;
  const int n= int(t.size()), k= int(vs.size());
  for(const int v: vs) assert(0 <= v && v < n);
  // 位置と入力の添字を 1 語に詰めて整列する。同じ頂点は添字の小さい方が先に来る。
  key_.resize(std::size_t(k));
  for(int i= 0; i < k; ++i) key_[std::size_t(i)]= (u64(std::uint32_t(t.to_seq(vs[std::size_t(i)]))) << 32) | u64(std::uint32_t(i));
  std::sort(key_.begin(), key_.end());
  int m= 0;
  for(int i= 0; i < k; ++i) {
   if(i && (key_[std::size_t(i)] >> 32) == (key_[m - 1] >> 32)) continue;
   key_[std::size_t(m++)]= key_[std::size_t(i)];
  }
  tv_.resize(std::size_t(m));
  for(int i= 0; i < m; ++i) tv_[std::size_t(i)]= vs[std::size_t(std::uint32_t(key_[std::size_t(i)]))];
  // 隣り合う終端の lca を足す。この集合で、2 頂点ずつの lca はすべて入る。
  lv_.clear();
  if(m >= 2) {
   lv_.resize(std::size_t(m) - 1);
   for(int i= 0; i + 1 < m; ++i) lv_[std::size_t(i)]= (*lca_)(tv_[std::size_t(i)], tv_[std::size_t(i) + 1]), assert(lv_[std::size_t(i)] >= 0);
   std::sort(lv_.begin(), lv_.end(), [&t](int a, int b) { return t.to_seq(a) < t.to_seq(b); });
   std::size_t q= 0;
   for(std::size_t i= 0; i < lv_.size(); ++i)
    if(q == 0 || lv_[q - 1] != lv_[i]) lv_[q++]= lv_[i];
   lv_.resize(q);
  }
  // 位置の順に併合する (終端と lca が同じ頂点なら 1 つにする)。
  const int nl= int(lv_.size());
  av_.resize(std::size_t(m + nl)), par_.resize(std::size_t(m + nl)), term_.resize(std::size_t(m + nl));
  int total= 0, i= 0, j= 0;
  while(i < m || j < nl) {
   const int pv= i < m ? t.to_seq(tv_[std::size_t(i)]) : -1;
   const int pl= j < nl ? t.to_seq(lv_[std::size_t(j)]) : -1;
   if(j == nl || (i < m && pv < pl)) {
    av_[std::size_t(total)]= tv_[std::size_t(i)], term_[std::size_t(total)]= int(std::uint32_t(key_[std::size_t(i)])), ++i;
   } else if(i == m || pl < pv) {
    av_[std::size_t(total)]= lv_[std::size_t(j)], term_[std::size_t(total)]= -1, ++j;
   } else {
    av_[std::size_t(total)]= tv_[std::size_t(i)], term_[std::size_t(total)]= int(std::uint32_t(key_[std::size_t(i)])), ++i, ++j;
   }
   ++total;
  }
  // 位置の順に見て、祖先のスタックの上を親にする。位置の大きい方から回れば子が先。
  st_.clear();
  for(int x= 0; x < total; ++x) {
   while(!st_.empty() && !t.in_subtree(av_[std::size_t(x)], av_[std::size_t(st_.back())])) st_.pop_back();
   par_[std::size_t(x)]= st_.empty() ? -1 : st_.back();
   st_.push_back(x);
  }
  return Result{span_of(av_, std::size_t(total)), span_of(par_, std::size_t(total)), span_of(term_, std::size_t(total))};
 }
 // 骨格の位置の昇順に並べた集合を渡す。重複してよい。O(k)。
 Result build_presorted(std::span<const int> vs) {
  assert(t_ != nullptr && lca_ != nullptr);
  const Tree& t= *t_;
  const int n= int(t.size()), k= int(vs.size());
  av_.clear(), par_.clear(), term_.clear(), st_.clear();
  bool ordered= true;  // 作った順が位置の昇順か (集合が LCA で閉じていればそうなる)
  int prev= -1, last_seq= -1;
  for(int idx= 0; idx < k; ++idx) {
   const int v= vs[std::size_t(idx)];
   assert(0 <= v && v < n);
   const int pv= t.to_seq(v);
   assert(prev <= pv);  // 位置の昇順 (同じ頂点の重複だけを許す)
   if(pv == prev) continue;
   prev= pv;
   if(av_.empty()) {
    av_.push_back(v), par_.push_back(-1), term_.push_back(idx), st_.push_back(0);
    last_seq= pv;
    continue;
   }
   const int top= st_.back(), l= (*lca_)(av_[std::size_t(top)], v);
   assert(l >= 0);
   if(l == av_[std::size_t(top)]) {  // v は top の子孫
    st_.push_back(int(av_.size()));
    av_.push_back(v), par_.push_back(top), term_.push_back(idx);
    if(pv <= last_seq) ordered= false;
    last_seq= pv;
    continue;
   }
   // l より深いスタックの頂点は、部分木がここで閉じる。親を決めて落とす。
   const int ld= t.depth(l);
   while(st_.size() >= 2 && t.depth(av_[std::size_t(st_[st_.size() - 2])]) >= ld) {
    par_[std::size_t(st_.back())]= st_[st_.size() - 2];
    st_.pop_back();
   }
   if(av_[std::size_t(st_.back())] != l) {  // l を足して、top の親にする
    const int li= int(av_.size()), ls= t.to_seq(l);
    av_.push_back(l), par_.push_back(-1), term_.push_back(-1);
    if(last_seq >= ls) ordered= false;
    last_seq= ls;
    par_[std::size_t(st_.back())]= li;
    st_.pop_back();
    st_.push_back(li);
   }
   const int p= st_.back();
   st_.push_back(int(av_.size()));
   av_.push_back(v), par_.push_back(p), term_.push_back(idx);
   if(pv <= last_seq) ordered= false;
   last_seq= pv;
  }
  const int total= int(av_.size());
  if(total == 0) return Result{span_of(ov_, 0), span_of(op_, 0), span_of(ot_, 0)};
  // LCA を足していなければ、作った順がそのまま位置の順。親も、積んだときのまま変わらない。
  if(ordered) return Result{span_of(av_, std::size_t(total)), span_of(par_, std::size_t(total)), span_of(term_, std::size_t(total))};
  while(st_.size() >= 2) par_[std::size_t(st_.back())]= st_[st_.size() - 2], st_.pop_back();
  // 子は作った順がそのまま位置の順なので、作った順に 1 回なぞると、最後の子と前の兄弟の逆向きのつながりができる。
  // 行きがけ順の DFS では、最後の子から前の兄弟をたどって積むと、子が位置の順に降りる。
  last_.assign(std::size_t(total), -1), prev_.resize(std::size_t(total));
  for(int x= 0; x < total; ++x) {
   const int p= par_[std::size_t(x)];
   if(p >= 0) prev_[std::size_t(x)]= last_[std::size_t(p)], last_[std::size_t(p)]= x;
  }
  // 出力は、親が先に来るので、親の添字を読んでから自分のを書ける。
  rank_.resize(std::size_t(total)), ov_.resize(std::size_t(total)), op_.resize(std::size_t(total)), ot_.resize(std::size_t(total));
  const int root= st_.back();
  st_.clear(), st_.push_back(root);
  for(int r= 0; r < total; ++r) {
   const int x= st_.back();
   st_.pop_back();
   const int p= par_[std::size_t(x)];
   ov_[std::size_t(r)]= av_[std::size_t(x)], ot_[std::size_t(r)]= term_[std::size_t(x)];
   op_[std::size_t(r)]= p < 0 ? -1 : rank_[std::size_t(p)];
   rank_[std::size_t(x)]= r;
   for(int c= last_[std::size_t(x)]; c >= 0; c= prev_[std::size_t(c)]) st_.push_back(c);
  }
  return Result{span_of(ov_, std::size_t(total)), span_of(op_, std::size_t(total)), span_of(ot_, std::size_t(total))};
 }
};
