#pragma once
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/ds/tree/Tree.hpp"
// DSU on tree (sack)。根付き木の各頂点 v について、v の部分木の頂点を集めた状態から答えを出す枠組み。
//   DSUonTree dsu(tree);           // 骨格 Tree から。木は run の間生きていること
//   dsu.run(add, remove, solve);   // add(頂点)、remove(頂点)、solve(頂点) を渡す
// add(v) で v を状態に足し、remove(v) で v を状態から外し、solve(v) を v の部分木が状態にそろったときに呼ぶ。
// add と remove は互いに打ち消し合うこと。run を呼ぶ前と後に状態は空に戻る。森なら木ごとに順に回す。
// 重い子の部分木を残し、軽い子の部分木は回しては消すので、add と remove の呼び出しは合わせて O(N log N) 回。
// 骨格 Tree の重い子を先にした行きがけ順の位置を使い、部分木は位置の連続した区間になる。再帰を使わないので、
// 頂点の数と同じ高さの木でも関数の呼び出しが積み上がらない。
class DSUonTree {
 const Tree* t_= nullptr;
 public:
 DSUonTree()= default;
 explicit DSUonTree(const Tree& t): t_(&t) {}
 std::size_t size() const { return t_ ? t_->size() : 0; }
 template <class Add, class Remove, class Solve> void run(const Add& add, const Remove& remove, const Solve& solve) const {
  assert(t_ != nullptr);
  const Tree& t= *t_;
  const int n= int(t.size());
  // 頂点 v の軽い子の部分木は、位置の半開区間 [light_begin(v), r) に並ぶ。重い子の部分木は位置 [l + 1, l + 1 + size(h))。
  const auto light_begin= [&](int v) -> int {
   const int h= t.heavy_child(v);
   return h < 0 ? t.to_seq(v) + t.subtree_size(v) : t.to_seq(h) + t.subtree_size(h);
  };
  struct Frame {
   int v, p;     // 頂点と、次に見る軽い子の部分木の先頭の位置
   bool keep, done_light;
  };
  std::vector<Frame> st;
  for(int root= 0; root < n; ++root) {
   if(t.parent(root) >= 0) continue;
   st.clear();
   st.push_back(Frame{root, light_begin(root), false, false});
   while(!st.empty()) {
    const int v= st.back().v;
    if(!st.back().done_light) {
     const int r= t.to_seq(v) + t.subtree_size(v);
     if(st.back().p < r) {
      const int u= t.to_vertex(st.back().p);
      st.back().p+= t.subtree_size(u);
      st.push_back(Frame{u, light_begin(u), false, false});
     } else {
      st.back().done_light= true;
      const int h= t.heavy_child(v);
      if(h >= 0) st.push_back(Frame{h, light_begin(h), true, false});
     }
    } else {
     const bool keep= st.back().keep;
     st.pop_back();
     const int l= t.to_seq(v), r= l + t.subtree_size(v);
     const int b= light_begin(v);
     for(int i= b; i < r; ++i) add(t.to_vertex(i));
     add(v);
     solve(v);
     if(!keep)
      for(int i= l; i < r; ++i) remove(t.to_vertex(i));
    }
   }
  }
 }
};
