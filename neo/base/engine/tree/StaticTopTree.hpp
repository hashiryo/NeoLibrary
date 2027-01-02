#pragma once
#include <cassert>
#include <cstddef>
#include <span>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 根を固定した木の静的な top tree (static top tree)。木を HLD の重い道と軽い辺で分解し、重い道を compress、
// 同じ頂点にぶら下がる軽い子の部分木を rake でまとめて、深さ O(log n) の二分木に組み直す。各節はクラスタ
// (木の連結な一部分) の要約を持ち、頂点の値や辺の値を書き換えたあと update(v) で根までの節を作り直すと、
// 木全体の DP の値が O(log n) で取り直せる。関数の受け方は Rerooting と同じくコンストラクタに渡す。
//   auto stt= make_static_top_tree<Path, Point>(n, edges, root, vertex, compress, rake, add_edge, add_vertex, tip);
//   auto stt= make_static_top_tree<Path, Point>(t, vertex, compress, rake, add_edge, add_vertex, tip);  // 骨格 Tree から
//     vertex(v) -> Path:           子を持たない頂点 v だけの道のクラスタ
//     add_vertex(p, v) -> Path:    軽い子の点クラスタ p と頂点 v の道のクラスタ (子を持つ v。p は軽い子が無ければ tip)
//     compress(up, down) -> Path:  上下に連なる 2 つの道のクラスタ (up が根の側)
//     rake(l, r) -> Point:         同じ頂点にぶら下がる 2 つの点クラスタ (可換なこと)
//     add_edge(p, v) -> Point:     軽い子 v の道のクラスタ p を、親から見た点クラスタにする (辺 v の関数は p に含める)
//     tip:                         rake の単位元 (軽い子が無いときの点クラスタ)
//   stt.update(v): v の頂点クラスタから根までを作り直す。頂点 v の値の変更でも、v の親への辺の変更でもよい。
//   stt.root(): 木全体の道のクラスタ。
// 木は辺の列か骨格 Tree で渡す。Tree を受ける形の根は骨格の根 (位置 0) なので、別の根にしたいときは Tree を作り直す。
// 親、行きがけ順、部分木の大きさ、重い子、子の列は骨格から借りる。木だけを受け、森は assert で止める (森は Rerooting の側)。
// 節の数は 2n - 1 + 軽い子の数 - 軽い子を持つ頂点の数で、先に数えて節の配列を 1 回で確保する (倍々で伸ばさない)。
// 辺の列を受ける形は、中で骨格を組んで同じ組み立てを使い、クラスタの木を組み終えたら値の配列を確保する前に骨格を手放す。
// 値の決め方は、クラスタの要約を「上端の親から入る値を (p, q) としたときの、下端の値と内側の和」とする形が基本。
// 例は AtCoder の ABC351 G と Library Checker の point_set_tree_path_composite_sum_fixed_root で確かめた。
// 記録は algo-notes の notes/tree-queries.md。
// 形 (節の種類、子、親、頂点ごとの葉) も公開しているので、自分で DP を回したいときは node_type、left、right、parent、
// vertex_node、path_value、point_value を使う。節は子より先に作られるので、番号の小さい順に path_value と
// point_value を読むと下から初期化できる。
// 構築も update も再帰で深くしない (道の形の n = 5 * 10^5 で確かめた)。二分木は部分木の大きさで重みをつけて分ける。
// 根を問いごとに変える版 StaticTopTreeReroot も同じヘッダにある。空でない木を 1 つ持ち、root_at(v) で
// 「v を根にした木全体の DP」を O(log n) で作る。各節は両向きの要約を持つ。Path は上端の親から入る分 (up) と
// 下端から入る分 (down) の 2 組、Point は境界の頂点から入る分 (どちらの向きでも同じ関数) を持つ。
// さらに、根がクラスタの内側にあるときの要約 (内側から見た境界の 1 次関数と、内側の和) を作る関数を渡す。
// 道のクラスタのそれは、上端の親の位置の 1 次関数と下端の位置の 1 次関数の 2 つを持つ (根の側から見て両端に外が付くため)。
//   auto stt= make_static_top_tree_reroot<Path, Point, RootedPath, RootedPoint>(n, edges, root,
//       vertex, compress, rake, add_edge, add_vertex,                       // 上の 5 つ (両向きを埋める)
//       rooted_vertex, add_vertex_rooted, compress_rooted, rake_rooted, add_edge_rooted, tip);
//   auto stt= make_static_top_tree_reroot<Path, Point, RootedPath, RootedPoint>(t, ...);  // 骨格 Tree からも同じ
//     rooted_vertex(light, v) -> RootedPath:  頂点 v の頂点クラスタを v を根にして見た要約 (light は軽い子の点)
//     add_vertex_rooted(p, v) -> RootedPath:  軽い子の内側が根のとき、頂点 v を足す
//     compress_rooted(acc, sib, acc_is_up) -> RootedPath:  acc が根を含む子のとき、兄弟 sib を足す
//     rake_rooted(acc, sib) -> RootedPoint:   点クラスタ acc に兄弟 sib を足す
//     add_edge_rooted(acc, v) -> RootedPoint: 軽い子 v の道クラスタ acc を、親から見た点にする
//   acc は「根を含む側の要約」で、外向きの境界 (道なら上端の親と下端の 2 つ) の 1 次関数と、内側の和を持つ。
// 更新は StaticTopTree の update(v) と同じ。root_at(v) は頂点 v の頂点クラスタから根まで上り、兄弟の要約を足す。
// 例は Library Checker の point_set_tree_path_composite_sum で確かめた (記録は algo-notes の notes/tree-queries.md)。
// 木の受け方は StaticTopTree と同じで、Tree を受ける形の根は骨格の根 (位置 0)、森は assert で止める。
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
inline int merge_weighted(Structure& st, const int* nds, const int* ws, int lo, int hi, NodeType t) {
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
// 骨格 Tree から組む。木だけを受け (森は assert で止める)、根は骨格の根 (位置 0)。
inline void build(Structure& st, const Tree& t) {
 st= Structure();
 const int n= int(t.size());
 st.n= n;
 if(n <= 0) return;
 int roots= 0;
 for(int v= 0; v < n; ++v) roots+= t.parent(v) < 0;
 assert(roots == 1);  // 木だけを受ける (森は Rerooting の側)
 st.vnode.assign(std::size_t(n), -1);
 const int root= t.to_vertex(0);
 if(n == 1) {
  st.root= st.make(NodeType::vertex, -1, -1, root), st.vnode[root]= st.root;
  return;
 }
 // 位置は重い子を先にした行きがけ順なので、逆に回ると子が先に確定する。
 std::vector<int> path_node(std::size_t(n), -1), nds, ws;
 // 節の数は n (vertex か add_vertex) + 軽い子の数 (add_edge) + (軽い子の数 - 軽い子を持つ頂点の数) (rake)
 // + 重い道の compress の数 (n - 1 - 軽い子の数) で、2n - 1 + 軽い子の数 - 軽い子を持つ頂点の数になる。
 // 先に数えて、配列を伸ばさずに 1 回で確保する (倍々で伸ばす途中の写しが、構築のメモリの山になるため)。
 std::size_t total= 2 * std::size_t(n) - 1, light_sum= 0, light_vtx= 0;
 for(int v= 0; v < n; ++v) {
  const int light= int(t.children(v).size()) - (t.heavy_child(v) >= 0);
  if(light > 0) light_sum+= std::size_t(light), ++light_vtx;
 }
 total+= light_sum - light_vtx;
 st.par.reserve(total), st.left.reserve(total), st.right.reserve(total), st.vtx.reserve(total), st.type.reserve(total);
 nds.reserve(std::size_t(n)), ws.reserve(std::size_t(n));
 for(int i= n; i--;) {
  const int v= t.to_vertex(i), hv= t.heavy_child(v);
  nds.clear(), ws.clear();
  for(const int to: t.children(v)) {
   if(to == hv) continue;
   nds.push_back(st.make(NodeType::add_edge, path_node[to], -1, to)), ws.push_back(t.subtree_size(to));
  }
  // 子が 1 つも無い頂点だけ vertex。子があれば (軽い子が無くても) add_vertex で、そのときの点は tip。
  if(hv < 0 && nds.empty()) st.vnode[v]= st.make(NodeType::vertex, -1, -1, v);
  else st.vnode[v]= st.make(NodeType::add_vertex,
                            nds.empty() ? -1
                                        : merge_weighted(st, nds.data(), ws.data(), 0, int(nds.size()), NodeType::rake),
                            -1, v);
  const int pv= t.parent(v);
  if(pv >= 0 && t.heavy_child(pv) == v) continue;
  nds.clear(), ws.clear();
  for(int u= v; u >= 0; u= t.heavy_child(u)) {
   const int hu= t.heavy_child(u);
   nds.push_back(st.vnode[u]);
   ws.push_back(t.subtree_size(u) - (hu >= 0 ? t.subtree_size(hu) : 0));
  }
  path_node[v]= merge_weighted(st, nds.data(), ws.data(), 0, int(nds.size()), NodeType::compress);
 }
 st.root= path_node[root];
 // 先に数えた節の数と、実際に作った節の数が一致する (式は上に書いた)。
 assert(st.count() == int(total));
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
 void init() {
  path_.resize(std::size_t(st_.count())), point_.resize(std::size_t(st_.count()));
  for(int k= 0, e= st_.count(); k < e; ++k) recompute(k);  // 節は子より先に作られている
 }
public:
 using NodeType= static_top_tree_internal::NodeType;
 StaticTopTree()= default;
 // 骨格 Tree から。根は骨格の根 (位置 0)。
 StaticTopTree(const Tree& t, const VF& vertex, const CF& compress, const RF& rake, const EF& add_edge,
               const AF& add_vertex, const Point& tip)
     : vertex_(vertex), compress_(compress), rake_(rake), add_edge_(add_edge), add_vertex_(add_vertex), tip_(tip) {
  static_top_tree_internal::build(st_, t);
  init();
 }
 // 辺の列から (n - 1 本の木)。中で骨格を組んで同じ組み立てを使う。骨格は、値の配列を確保する前に手放す
 // (構築のメモリの山を、Tree を受け取るときと同じにする)。
 template <EdgeRange Es>
 StaticTopTree(int n, const Es& edges, int root, const VF& vertex, const CF& compress, const RF& rake, const EF& add_edge,
               const AF& add_vertex, const Point& tip)
     : vertex_(vertex), compress_(compress), rake_(rake), add_edge_(add_edge), add_vertex_(add_vertex), tip_(tip) {
  {
   const Tree t(n, edges, root);
   static_top_tree_internal::build(st_, t);
  }
  init();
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
template <class Path, class Point, class VF, class CF, class RF, class EF, class AF>
StaticTopTree<Path, Point, VF, CF, RF, EF, AF> make_static_top_tree(const Tree& t, const VF& vertex, const CF& compress,
                                                                    const RF& rake, const EF& add_edge,
                                                                    const AF& add_vertex, const Point& tip) {
 return StaticTopTree<Path, Point, VF, CF, RF, EF, AF>(t, vertex, compress, rake, add_edge, add_vertex, tip);
}
// 根を問いごとに変える版。値の型 Path と Point は StaticTopTree と同じく、既定の構築とコピーができる型にする。
template <class Path, class Point, class RootedPath, class RootedPoint, class VF, class CF, class RF, class EF, class AF,
          class RVF, class AVF, class CRF, class RRF, class EARF>
class StaticTopTreeReroot {
 static_top_tree_internal::Structure st_;
 std::vector<Path> path_;
 std::vector<Point> point_;
 VF vertex_;
 CF compress_;
 RF rake_;
 EF add_edge_;
 AF add_vertex_;
 RVF rooted_vertex_;
 AVF add_vertex_rooted_;
 CRF compress_rooted_;
 RRF rake_rooted_;
 EARF add_edge_rooted_;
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
 void init() {
  path_.resize(std::size_t(st_.count())), point_.resize(std::size_t(st_.count()));
  for(int k= 0, e= st_.count(); k < e; ++k) recompute(k);  // 節は子より先に作られている
 }
public:
 using NodeType= static_top_tree_internal::NodeType;
 StaticTopTreeReroot()= default;
 // 骨格 Tree から。根は骨格の根 (位置 0)。
 StaticTopTreeReroot(const Tree& t, const VF& vertex, const CF& compress, const RF& rake, const EF& add_edge,
                     const AF& add_vertex, const RVF& rooted_vertex, const AVF& add_vertex_rooted,
                     const CRF& compress_rooted, const RRF& rake_rooted, const EARF& add_edge_rooted, const Point& tip)
     : vertex_(vertex), compress_(compress), rake_(rake), add_edge_(add_edge), add_vertex_(add_vertex),
       rooted_vertex_(rooted_vertex), add_vertex_rooted_(add_vertex_rooted), compress_rooted_(compress_rooted),
       rake_rooted_(rake_rooted), add_edge_rooted_(add_edge_rooted), tip_(tip) {
  static_top_tree_internal::build(st_, t);
  init();
 }
 // 辺の列から (n - 1 本の木)。中で骨格を組んで同じ組み立てを使う。骨格は、値の配列を確保する前に手放す
 // (構築のメモリの山を、Tree を受け取るときと同じにする)。
 template <EdgeRange Es>
 StaticTopTreeReroot(int n, const Es& edges, int root, const VF& vertex, const CF& compress, const RF& rake,
                     const EF& add_edge, const AF& add_vertex, const RVF& rooted_vertex,
                     const AVF& add_vertex_rooted, const CRF& compress_rooted, const RRF& rake_rooted,
                     const EARF& add_edge_rooted, const Point& tip)
     : vertex_(vertex), compress_(compress), rake_(rake), add_edge_(add_edge), add_vertex_(add_vertex),
       rooted_vertex_(rooted_vertex), add_vertex_rooted_(add_vertex_rooted), compress_rooted_(compress_rooted),
       rake_rooted_(rake_rooted), add_edge_rooted_(add_edge_rooted), tip_(tip) {
  {
   const Tree t(n, edges, root);
   static_top_tree_internal::build(st_, t);
  }
  init();
 }
 std::size_t size() const { return std::size_t(st_.n); }
 void update(int v) {
  for(int k= st_.vnode[v]; k >= 0; k= st_.par[k]) recompute(k);
 }
 const Path& root() const { return path_[st_.root]; }
 // v を根にした木全体の要約。和などは返り値から読む (例は md を見よ)。
 [[gnu::always_inline]] RootedPath root_at(int v) const {
  using static_top_tree_internal::NodeType;
  int k= st_.vnode[v];
  RootedPath acc= st_.type[k] == NodeType::vertex ? rooted_vertex_(tip_, v)
                                                    : rooted_vertex_(st_.left[k] < 0 ? tip_ : point_[st_.left[k]], v);
  for(;;) {
   const int p= st_.par[k];
   if(p < 0) return acc;
   if(st_.type[p] == NodeType::compress) {
    const bool is_left= st_.left[p] == k;
    acc= compress_rooted_(acc, path_[is_left ? st_.right[p] : st_.left[p]], is_left), k= p;
    continue;
   }
   assert(st_.type[p] == NodeType::add_edge);
   RootedPoint pa= add_edge_rooted_(acc, st_.vtx[p]);
   int m= p;
   for(;;) {
    const int q= st_.par[m];
    assert(q >= 0);
    if(st_.type[q] == NodeType::rake) {
     const bool is_left= st_.left[q] == m;
     pa= rake_rooted_(pa, point_[is_left ? st_.right[q] : st_.left[q]]), m= q;
     continue;
    }
    assert(st_.type[q] == NodeType::add_vertex);
    acc= add_vertex_rooted_(pa, st_.vtx[q]), k= q;
    break;
   }
  }
 }
 // 形 (StaticTopTree と同じ)。
 int node_count() const { return st_.count(); }
 int root_node() const { return st_.root; }
 NodeType node_type(int k) const { return st_.type[k]; }
 int left(int k) const { return st_.left[k]; }
 int right(int k) const { return st_.right[k]; }
 int parent(int k) const { return st_.par[k]; }
 int node_vertex(int k) const { return st_.vtx[k]; }
 int vertex_node(int v) const { return st_.vnode[v]; }
 const Path& path_value(int k) const { return path_[k]; }
 const Point& point_value(int k) const { return point_[k]; }
 const Point& tip() const { return tip_; }
};
template <class Path, class Point, class RootedPath, class RootedPoint, EdgeRange Es, class VF, class CF, class RF,
          class EF, class AF, class RVF, class AVF, class CRF, class RRF, class EARF>
StaticTopTreeReroot<Path, Point, RootedPath, RootedPoint, VF, CF, RF, EF, AF, RVF, AVF, CRF, RRF, EARF>
make_static_top_tree_reroot(int n, const Es& edges, int root, const VF& vertex, const CF& compress, const RF& rake,
                            const EF& add_edge, const AF& add_vertex, const RVF& rooted_vertex,
                            const AVF& add_vertex_rooted, const CRF& compress_rooted, const RRF& rake_rooted,
                            const EARF& add_edge_rooted, const Point& tip) {
 return StaticTopTreeReroot<Path, Point, RootedPath, RootedPoint, VF, CF, RF, EF, AF, RVF, AVF, CRF, RRF, EARF>(
     n, edges, root, vertex, compress, rake, add_edge, add_vertex, rooted_vertex, add_vertex_rooted, compress_rooted,
     rake_rooted, add_edge_rooted, tip);
}
template <class Path, class Point, class RootedPath, class RootedPoint, class VF, class CF, class RF, class EF, class AF,
          class RVF, class AVF, class CRF, class RRF, class EARF>
StaticTopTreeReroot<Path, Point, RootedPath, RootedPoint, VF, CF, RF, EF, AF, RVF, AVF, CRF, RRF, EARF>
make_static_top_tree_reroot(const Tree& t, const VF& vertex, const CF& compress, const RF& rake, const EF& add_edge,
                            const AF& add_vertex, const RVF& rooted_vertex, const AVF& add_vertex_rooted,
                            const CRF& compress_rooted, const RRF& rake_rooted, const EARF& add_edge_rooted,
                            const Point& tip) {
 return StaticTopTreeReroot<Path, Point, RootedPath, RootedPoint, VF, CF, RF, EF, AF, RVF, AVF, CRF, RRF, EARF>(
     t, vertex, compress, rake, add_edge, add_vertex, rooted_vertex, add_vertex_rooted, compress_rooted, rake_rooted,
     add_edge_rooted, tip);
}
