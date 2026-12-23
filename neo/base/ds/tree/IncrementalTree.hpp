#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
// 葉を足していくだけの木 (森) で、祖先と LCA を問い合わせる。全部の辺を先に読めないとき (クエリで木が伸びる、版の木を
// たどる永続のキューやスタック) に使う。辺が先に分かっているなら、Tree (la、lca) や LevelAncestor のほうが速い。
//   IncrementalTree t(n);       // 節の置き場を n 個ぶん先に確保する (省いてよい)
//   int add_root()              // 新しい根を足して番号を返す
//   int add_leaf(int p)         // p の子を足して番号を返す
//   int parent(int v) const     // 親。根は -1
//   int depth(int v) const      // 根からの辺の数
//   int la(int v, int k) const  // v の k 個上の祖先 (0 <= k <= depth(v))
//   int lca(int u, int v) const // 最も近い共通の祖先。違う木なら -1
//   int dist(int u, int v) const // 辺の数 (同じ木)
//   int size() const
// 番号は足した順の 0, 1, 2, ...。節に値を持たせるときは、番号で引く配列を呼ぶ側で持つ。
// Myers の飛び先 (skew binary の木) で、節は親、飛び先、深さ、連番の始まりの 4 つだけ持つ。add_leaf は O(1)、
// la、lca、dist は O(log 深さ)。直前に足した節の子を足し続けると番号が連続し、その区間の中の祖先は引き算で分かる
// (一本道を伸ばすだけなら la は O(1))。
class IncrementalTree {
 struct Node {
  int par, jmp, dep;
  int run;  // run から自分までの番号は、この順に親から子へ並ぶ道
 };
 std::vector<Node> t_;
 // v の祖先で深さ d のもの。d <= dep(v)。
 int ascend(int v, int d) const {
  for(;;) {
   const Node& x= t_[v];
   if(const int w= v - (x.dep - d); w >= x.run) return w;
   v= t_[x.jmp].dep >= d ? x.jmp : x.par;
  }
 }
public:
 IncrementalTree()= default;
 explicit IncrementalTree(std::size_t n) { t_.reserve(n); }
 int add_root() {
  const int v= (int)t_.size();
  t_.push_back(Node{-1, v, 0, v});
  return v;
 }
 int add_leaf(int p) {
  assert(0 <= p && p < (int)t_.size());
  const int v= (int)t_.size(), j= t_[p].jmp, k= t_[j].jmp;
  const int d= t_[p].dep;
  // p の飛び先と、そのまた飛び先の長さが等しければ、2 つをまとめて飛ぶ。
  t_.push_back(Node{p, d - t_[j].dep == t_[j].dep - t_[k].dep ? k : p, d + 1, p == v - 1 ? t_[p].run : v});
  return v;
 }
 int parent(int v) const { return t_[v].par; }
 int depth(int v) const { return t_[v].dep; }
 int size() const { return (int)t_.size(); }
 int la(int v, int k) const {
  assert(0 <= k && k <= t_[v].dep);
  return ascend(v, t_[v].dep - k);
 }
 int lca(int u, int v) const {
  if(t_[u].dep > t_[v].dep) std::swap(u, v);
  v= ascend(v, t_[u].dep);
  // 同じ深さの 2 点は、飛び先の深さも同じ。飛び先が違えばその下に LCA は無いので、まとめて飛ぶ。
  while(u != v) {
   if(t_[u].dep == 0) return -1;
   if(t_[u].jmp != t_[v].jmp) u= t_[u].jmp, v= t_[v].jmp;
   else u= t_[u].par, v= t_[v].par;
  }
  return u;
 }
 int dist(int u, int v) const {
  const int w= lca(u, v);
  assert(w >= 0);
  return t_[u].dep + t_[v].dep - 2 * t_[w].dep;
 }
};
