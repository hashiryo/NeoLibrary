#pragma once
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/ds/tree/Tree.hpp"
#include "neo/base/engine/tree/StaticTopTree.hpp"
// 根を問いごとに変える版。空でない木を 1 つ持ち、root_at(v) で「v を根にした木全体の DP」を O(log n) で作る。
// 各節は両向きの要約を持つ。Path は上端の親から入る分 (up) と下端から入る分 (down) の 2 組、Point は
// 境界の頂点から入る分 (どちらの向きでも同じ関数) を持つ。さらに、根がクラスタの内側にあるときの要約
// (内側から見た境界の 1 次関数と、内側の和) を作る関数を渡す。道のクラスタのそれは、上端の親の位置の
// 1 次関数と下端の位置の 1 次関数の 2 つを持つ (根の側から見て両端に外が付くため)。
//   auto stt= make_static_top_tree_reroot<Path, Point, RootedPath, RootedPoint>(n, edges, root,
//       vertex, compress, rake, add_edge, add_vertex,                       // 段 1 と同じ 5 つ (両向きを埋める)
//       rooted_vertex, add_vertex_rooted, compress_rooted, rake_rooted, add_edge_rooted, tip);
//   auto stt= make_static_top_tree_reroot<Path, Point, RootedPath, RootedPoint>(t, ...);  // 骨格 Tree からも同じ
//     rooted_vertex(light, v) -> RootedPath:  頂点 v の頂点クラスタを v を根にして見た要約 (light は軽い子の点)
//     add_vertex_rooted(p, v) -> RootedPath:  軽い子の内側が根のとき、頂点 v を足す
//     compress_rooted(acc, sib, acc_is_up) -> RootedPath:  acc が根を含む子のとき、兄弟 sib を足す
//     rake_rooted(acc, sib) -> RootedPoint:   点クラスタ acc に兄弟 sib を足す
//     add_edge_rooted(acc, v) -> RootedPoint: 軽い子 v の道クラスタ acc を、親から見た点にする
//   acc は「根を含む側の要約」で、外向きの境界 (道なら上端の親と下端の 2 つ) の 1 次関数と、内側の和を持つ。
// 更新は段 1 の update(v) と同じ。root_at(v) は頂点 v の頂点クラスタから根まで上り、兄弟の要約を足す。
// 例は Library Checker の point_set_tree_path_composite_sum で確かめた (記録は algo-notes の notes/tree-queries.md)。
// 木の受け方は StaticTopTree.hpp と同じで、Tree を受ける形の根は骨格の根 (位置 0)、森は assert で止める。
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
  for(int k= 0, e= st_.count(); k < e; ++k) recompute(k);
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
 // 形 (段 1 と同じ)。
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
