#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/ds/graph/EdgeRange.hpp"
#include "neo/base/ds/graph/adjacency.hpp"
// 根を固定した木の静的な top tree (static top tree)。木を HLD の重い道と軽い辺で分解し、重い道を compress、
// 同じ頂点にぶら下がる軽い子の部分木を rake でまとめて、深さ O(log n) の二分木に組み直す。各節はクラスタ
// (木の連結な一部分) の要約を持ち、頂点の値や辺の値を書き換えたあと update(v) で根までの節を作り直すと、
// 木全体の DP の値が O(log n) で取り直せる。関数の受け方は Rerooting と同じく構築子に渡す。
//   auto stt= make_static_top_tree<Path, Point>(n, edges, root, vertex, compress, rake, add_edge, add_vertex, tip);
//     vertex(v) -> Path:           子を持たない頂点 v だけの道のクラスタ
//     add_vertex(p, v) -> Path:    軽い子の点クラスタ p と頂点 v の道のクラスタ (子を持つ v。p は軽い子が無ければ tip)
//     compress(up, down) -> Path:  上下に連なる 2 つの道のクラスタ (up が根の側)
//     rake(l, r) -> Point:         同じ頂点にぶら下がる 2 つの点クラスタ (可換なこと)
//     add_edge(p, v) -> Point:     軽い子 v の道のクラスタ p を、親から見た点クラスタにする (辺 v の関数は p に含める)
//     tip:                         rake の単位元 (軽い子が無いときの点クラスタ)
//   stt.update(v): v の頂点クラスタから根までを作り直す。頂点 v の値の変更でも、v の親への辺の変更でもよい。
//   stt.root(): 木全体の道のクラスタ。
// 値の決め方は、クラスタの要約を「上端の親から入る値を (p, q) としたときの、下端の値と内側の和」とする形が基本。
// 例は ABC351 G (codeforces でない AtCoder の問題) と Library Checker の point_set_tree_path_composite_sum_fixed_root
// で確かめた。記録は algo-notes の notes/tree-queries.md。
// 形 (節の種類、子、親、頂点ごとの葉) も公開しているので、自分で DP を回したいときは node_type、left、right、parent、
// vertex_node、path_value、point_value を使う。節は子より先に作られるので、番号の小さい順に path_value と
// point_value を読むと下から初期化できる。
// 構築も update も再帰で深くしない (道の形の n = 5 * 10^5 で確かめた)。二分木は部分木の大きさで重みをつけて分ける。
namespace static_top_tree_internal {
enum class NodeType : unsigned char { vertex, add_vertex, compress, rake, add_edge };
struct Structure {
 int n= 0, root= -1;
 std::vector<int> par, left, right, vtx, vnode;
 std::vector<NodeType> type;
 int make(NodeType t, int l, int r, int v) {
  int k= int(par.size());
  par.push_back(-1), left.push_back(l), right.push_back(r), vtx.push_back(v), type.push_back(t);
  if(l >= 0) par[l]= k;
  if(r >= 0) par[r]= k;
  return k;
 }
 int count() const { return int(par.size()); }
};
// 重みつきの平衡二分木。(節, 重み) の並びを、累積の重みが半分を超える所で 2 つに分ける。左右とも空にならない。
// 深さは O(log(重みの和 / 最小の重み)) になる。並びの順は compress では道の順、rake では子の並びの順。
int merge_weighted(Structure& st, const int* nds, const int* ws, int lo, int hi, NodeType t) {
 if(hi - lo == 1) return nds[lo];
 long long total= 0;
 for(int i= lo; i < hi; ++i) total+= ws[i];
 long long rest= total;
 int mid= lo;
 for(int i= lo; i < hi; ++i) {
  if(rest <= ws[i]) break;
  rest-= 2 * ws[i], ++mid;
 }
 if(mid == lo) mid= lo + 1;
 if(mid == hi) mid= hi - 1;
 const int l= merge_weighted(st, nds, ws, lo, mid, t);
 const int r= merge_weighted(st, nds, ws, mid, hi, t);
 return st.make(t, l, r, -1);
}
// 木を組み立てる。n 頂点、辺は n - 1 本の木 (森は受けない)。root を根にする。
template <EdgeRange Es> void build(Structure& st, int n, const Es& edges, int root) {
 st= Structure();
 st.n= n;
 if(n <= 0) return;
 assert(int(edges.size()) == n - 1);  // 木だけを受ける (森は Rerooting の側)
 st.vnode.assign(std::size_t(n), -1);
 if(n == 1) {
  st.root= st.make(NodeType::vertex, -1, -1, 0), st.vnode[0]= st.root;
  return;
 }
 // 隣接の CSR を組む。頂点 v の隣は [start[v], start[v + 1]) で、辺の番号は渡した並びの順。
 std::vector<int> start(std::size_t(n) + 1);
 std::vector<Arc> arcs(2 * std::size_t(n - 1));
 build_csr<Dir::both, Arc>(
     n, edges, [](std::size_t i, int, int to) { return Arc{to, int(i)}; }, start.data(), arcs.data());
 // 根を決めて、親、親への辺、行きがけ順を反復で作る。par は -2 が未訪問、根は -1。
 std::vector<int> par(std::size_t(n), -2), pedge(std::size_t(n), -1), order;
 order.reserve(std::size_t(n));
 std::vector<int> stk;
 stk.reserve(std::size_t(n));
 par[root]= -1, stk.push_back(root);
 while(!stk.empty()) {
  const int v= stk.back();
  stk.pop_back(), order.push_back(v);
  for(int j= start[v]; j < start[v + 1]; ++j)
   if(const int to= arcs[j].to; par[to] == -2) par[to]= v, pedge[to]= arcs[j].id, stk.push_back(to);
 }
 assert(int(order.size()) == n);  // 閉路があると足りない
 // 部分木の大きさと重い子 (行きがけ順の逆に回ると、子が先に確定する)。
 std::vector<int> sz(std::size_t(n), 1), heavy(std::size_t(n), -1);
 for(int i= n; i--;) {
  const int v= order[i];
  int best= -1;
  for(int j= start[v]; j < start[v + 1]; ++j) {
   const int to= arcs[j].to;
   if(to == par[v]) continue;
   sz[v]+= sz[to];
   if(best < 0 || sz[to] > sz[best]) best= to;
  }
  heavy[v]= best;
 }
 // 頂点クラスタを作る (軽い子の道のクラスタを add_edge で点にして rake でまとめ、add_vertex で頂点を足す)。
 // 道の上端に来たら、その重い道の頂点クラスタを compress でまとめる。行きがけ順の逆に回るので、子は先にできている。
 std::vector<int> path_node(std::size_t(n), -1), nds, ws;
 nds.reserve(std::size_t(n)), ws.reserve(std::size_t(n));
 for(int i= n; i--;) {
  const int v= order[i];
  nds.clear(), ws.clear();
  for(int j= start[v]; j < start[v + 1]; ++j) {
   const int to= arcs[j].to;
   if(to == par[v] || to == heavy[v]) continue;
   nds.push_back(st.make(NodeType::add_edge, path_node[to], -1, to)), ws.push_back(sz[to]);
  }
  // 子が 1 つも無い頂点だけ vertex。子があれば (軽い子が無くても) add_vertex で、そのときの点は tip。
  if(heavy[v] < 0 && nds.empty()) st.vnode[v]= st.make(NodeType::vertex, -1, -1, v);
  else st.vnode[v]= st.make(NodeType::add_vertex,
                            nds.empty() ? -1
                                        : merge_weighted(st, nds.data(), ws.data(), 0, int(nds.size()), NodeType::rake),
                            -1, v);
  if(par[v] >= 0 && heavy[par[v]] == v) continue;
  nds.clear(), ws.clear();
  for(int u= v; u >= 0; u= heavy[u]) {
   nds.push_back(st.vnode[u]);
   ws.push_back(sz[u] - (heavy[u] >= 0 ? sz[heavy[u]] : 0));
  }
  path_node[v]= merge_weighted(st, nds.data(), ws.data(), 0, int(nds.size()), NodeType::compress);
 }
 st.root= path_node[root];
 // 節の数は n (vertex と add_vertex) + 軽い辺の数 (add_edge) + 重い辺の数 (compress) + (軽い子の数 - 軽い子を持つ頂点の数)
 // で、星でも 3n を超えない。
 assert(st.count() <= 3 * n);
}
}  // namespace static_top_tree_internal
// 根を固定した版。値の型 Path と Point は Rerooting の T と U と同じく、既定の構築とコピーができる型にする。
template <class Path, class Point, class VF, class CF, class RF, class EF, class AF> class StaticTopTree {
 static_top_tree_internal::Structure st_;
 std::vector<Path> path_;
 std::vector<Point> point_;
 VF vertex_;
 CF compress_;
 RF rake_;
 EF add_edge_;
 AF add_vertex_;
 Point tip_;
 [[gnu::always_inline]] void recompute(int k) {
  using static_top_tree_internal::NodeType;
  switch(st_.type[k]) {
   case NodeType::vertex: path_[k]= vertex_(st_.vtx[k]); break;
   case NodeType::add_vertex:
    path_[k]= st_.left[k] < 0 ? add_vertex_(tip_, st_.vtx[k]) : add_vertex_(point_[st_.left[k]], st_.vtx[k]);
    break;
   case NodeType::compress: path_[k]= compress_(path_[st_.left[k]], path_[st_.right[k]]); break;
   case NodeType::rake: point_[k]= rake_(point_[st_.left[k]], point_[st_.right[k]]); break;
   default: point_[k]= add_edge_(path_[st_.left[k]], st_.vtx[k]); break;
  }
 }
public:
 using NodeType= static_top_tree_internal::NodeType;
 StaticTopTree()= default;
 template <EdgeRange Es>
 StaticTopTree(int n, const Es& edges, int root, const VF& vertex, const CF& compress, const RF& rake, const EF& add_edge,
               const AF& add_vertex, const Point& tip)
     : vertex_(vertex), compress_(compress), rake_(rake), add_edge_(add_edge), add_vertex_(add_vertex), tip_(tip) {
  static_top_tree_internal::build(st_, n, edges, root);
  path_.resize(std::size_t(st_.count())), point_.resize(std::size_t(st_.count()));
  for(int k= 0, e= st_.count(); k < e; ++k) recompute(k);  // 節は子より先に作られている
 }
 std::size_t size() const { return std::size_t(st_.n); }
 // v の頂点クラスタから根までを作り直す。頂点 v の値や、v の親への辺を書き換えたあとに呼ぶ。
 void update(int v) {
  for(int k= st_.vnode[v]; k >= 0; k= st_.par[k]) recompute(k);
 }
 const Path& root() const { return path_[st_.root]; }
 // 形 (自分で DP を回すとき用)。
 int node_count() const { return st_.count(); }
 int root_node() const { return st_.root; }
 NodeType node_type(int k) const { return st_.type[k]; }
 int left(int k) const { return st_.left[k]; }
 int right(int k) const { return st_.right[k]; }
 int parent(int k) const { return st_.par[k]; }
 int node_vertex(int k) const { return st_.vtx[k]; }  // vertex / add_vertex は頂点、add_edge は軽い子の頂点、ほかは -1
 int vertex_node(int v) const { return st_.vnode[v]; }  // 頂点 v の頂点クラスタ
 const Path& path_value(int k) const { return path_[k]; }
 const Point& point_value(int k) const { return point_[k]; }
 const Point& tip() const { return tip_; }
};
template <class Path, class Point, EdgeRange Es, class VF, class CF, class RF, class EF, class AF>
StaticTopTree<Path, Point, VF, CF, RF, EF, AF> make_static_top_tree(int n, const Es& edges, int root, const VF& vertex,
                                                                    const CF& compress, const RF& rake, const EF& add_edge,
                                                                    const AF& add_vertex, const Point& tip) {
 return StaticTopTree<Path, Point, VF, CF, RF, EF, AF>(n, edges, root, vertex, compress, rake, add_edge, add_vertex, tip);
}
