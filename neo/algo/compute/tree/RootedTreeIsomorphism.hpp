#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <span>
#include <vector>
#include "neo/base/ds/tree/Tree.hpp"
#include "neo/base/core/util/splitmix64.hpp"
// 根付き木 (森は受けない) の各部分木の同型の分類。骨格 Tree の根を根として、頂点 v の部分木に、同型なら同じ番号を振る。
//   RootedSubtreeClasses rooted_subtree_classes(const Tree& t);
//   RootedSubtreeClasses rooted_subtree_classes(std::span<const int> parent);   // 親の列から (根は parent[v] == -1、森も受ける)
// 返すもの:
//   cls   頂点 → 部分木の類の番号。0 から詰める。番号は呼び出しごとに決まるもので、別の呼び出しの番号とは比べられない
//   count 類の数
// 子の類の番号を整列した列を鍵にして、同じ列に同じ番号を振る (AHU の方法)。鍵はハッシュ表で引き、整列した列そのものは類ごとに
// 1 つだけ持つ。乱数を使わないので、同じ骨格からはいつも同じ番号が出る。再帰しない。最悪は O(N log N) (星)、形が整っていれば O(N)。
// 親の列を受ける版は、子の類を昇順に並べた列の代わりに、先頭から 1 つずつ足していく途中の列に接頭辞の番号を付け、完成した列に
// 類の番号を振る (reinsirk の sirkit-cpp-library の Graph/Rooted_Tree_Isomorphism.cpp (CC0-1.0) の方法)。整列しないので最悪でも O(N)。
namespace rooted_subtree_classes_internal {
using u64= unsigned long long;
// splitmix64 の仕上げ。鍵のハッシュに使う。衝突は表で実際の列を比べて解くので、速さのためだけのもの。
using splitmix64_internal::mix;
}  // namespace rooted_subtree_classes_internal
struct RootedSubtreeClasses {
 std::vector<int> cls;  // 頂点 → 部分木の類
 int count= 0;          // 類の数
};
inline RootedSubtreeClasses rooted_subtree_classes(const Tree& t) {
 using rooted_subtree_classes_internal::u64;
 RootedSubtreeClasses res;
 const int n= int(t.size());
 res.cls.assign(std::size_t(n), -1);
 if(n == 0) return res;
#ifndef NDEBUG
 int roots= 0;
 for(int v= 0; v < n; ++v) roots+= t.parent(v) < 0;
 assert(roots == 1);  // 森は受けない
#endif
 // 表は類の番号を持ち、空きは -1。負荷が 1/2 以下になる大きさにする。
 std::size_t cap= 1;
 while(cap < std::size_t(n) * 2) cap<<= 1;
 const std::size_t mask= cap - 1;
 std::vector<int> tab(cap, -1);
 // 類ごとの、代表の整列済みの子の列。sig_begin から sig_len 個が sig にある。
 std::vector<int> sig, sig_begin, sig_len;
 std::vector<u64> sig_hash;
 sig.reserve(std::size_t(n));
 sig_begin.reserve(std::size_t(n)), sig_len.reserve(std::size_t(n)), sig_hash.reserve(std::size_t(n));
 std::vector<int> buf;
 // 位置の逆順は、子が親より先に来る順。
 for(int i= n; i-- > 0;) {
  const int v= t.to_vertex(i);
  buf.clear();
  for(const int c: t.children(v)) buf.push_back(res.cls[std::size_t(c)]);
  // 位置の順で既に昇順なら並べ替えない (星のように子が全部同じ類のときに効く)。
  if(!std::is_sorted(buf.begin(), buf.end())) std::sort(buf.begin(), buf.end());
  u64 h= 0x9E3779B97F4A7C15ULL ^ u64(buf.size());
  for(const int x: buf) h= rooted_subtree_classes_internal::mix(h + u64(unsigned(x)) * 0x9E3779B97F4A7C15ULL);
  std::size_t j= std::size_t(h) & mask;
  while(true) {
   const int c= tab[j];
   if(c < 0) {
    const int nc= res.count++;
    res.cls[std::size_t(v)]= nc;
    tab[j]= nc;
    sig_begin.push_back(int(sig.size())), sig_len.push_back(int(buf.size())), sig_hash.push_back(h);
    sig.insert(sig.end(), buf.begin(), buf.end());
    break;
   }
   if(sig_hash[std::size_t(c)] == h && sig_len[std::size_t(c)] == int(buf.size()) &&
      std::equal(buf.begin(), buf.end(), sig.begin() + sig_begin[std::size_t(c)])) {
    res.cls[std::size_t(v)]= c;
    break;
   }
   j= (j + 1) & mask;
  }
 }
 return res;
}
// 親の列から分類する。木を組まないので、Tree を作る手間が要らない問題で速い。森も受け、それぞれの木の根も 1 つの頂点として
// 類を振る (子が無い根は葉と同じ類になる)。
inline RootedSubtreeClasses rooted_subtree_classes(std::span<const int> parent) {
 const int n= int(parent.size());
 RootedSubtreeClasses res;
 if(n == 0) return res;
 res.cls.resize(std::size_t(n));  // 未完成の頂点では接頭辞の番号、完成した頂点では類の番号 (はじめは 0)
 std::vector<int> remaining(std::size_t(n), 0);
 for(int v= 0; v < n; ++v) {
  const int p= parent[std::size_t(v)];
  assert(-1 <= p && p < n);
  if(p >= 0) ++remaining[std::size_t(p)];
 }
 // 未完成の頂点には、これまで受け取った子の類の列の接頭辞番号を付ける。同じ番号を足しても、そこで列が完成する場合と
 // 続きがある場合を分ける。新しい接頭辞は辺ごとに高々 1 個なので、空列を含めても step の数は n 個以内。
 struct Transition { int prefix= 0, terminal= 0; };
 std::vector<Transition> step;
 step.reserve(std::size_t(n));
 step.emplace_back();
 // 完成後は未処理の子の数が要らないので、remaining[v] を同じ類の次の頂点の番号に使う。head[g] が類 g の先頭の頂点。
 std::vector<int> head;
 head.reserve(std::size_t(n));
 int leaves= -1;
 for(int i= 0; i < n; ++i)
  if(remaining[std::size_t(i)] == 0) remaining[std::size_t(i)]= leaves, leaves= i;
 if(leaves != -1) head.push_back(leaves);
 for(int group= 0; group < int(head.size()); ++group) {
  // この類の処理を始める前の大きさより小さければ、その遷移は今回の類の先でまだ作っていない。
  const int first_prefix= int(step.size()), first_terminal= int(head.size());
  for(int v= head[std::size_t(group)]; v != -1; v= remaining[std::size_t(v)]) {
   const int p= parent[std::size_t(v)];
   if(p < 0) continue;
   Transition& edge= step[std::size_t(res.cls[std::size_t(p)])];
   if(--remaining[std::size_t(p)] != 0) {
    if(edge.prefix < first_prefix) edge.prefix= int(step.size()), step.emplace_back();
    res.cls[std::size_t(p)]= edge.prefix;
   } else {
    if(edge.terminal < first_terminal) edge.terminal= int(head.size()), head.push_back(-1);
    res.cls[std::size_t(p)]= edge.terminal;
    remaining[std::size_t(p)]= head[std::size_t(edge.terminal)];
    head[std::size_t(edge.terminal)]= p;
   }
  }
 }
 res.count= int(head.size());
 return res;
}
