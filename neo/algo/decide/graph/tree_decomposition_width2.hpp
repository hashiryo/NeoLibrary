#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフの木幅が 2 以下かの判定と、2 以下なら幅 2 以下の木分解。
// 次数 2 以下の頂点を、残りの隣どうしを辺で結びながら消していく。空になれば木幅は 2 以下、次数 3 以上の頂点だけが残れば 3 以上。
// 袋は頂点ごとに 1 つで、袋 u は u と、u を消すときの残りの隣 (0〜2 個、消える順)。
// 袋の木の辺は (親, 子) の組で、親は消すときに残った 2 つの隣のうち先に消えるほうにする。
// 隣が無い頂点 (各連結成分の根) は最後に消す頂点 (根) の子にするので、袋の木は 1 本になる。
// 自己ループと多重辺は落とす (木幅に効かない)。連結でなくてもよい。
// 頂点が 0 個なら袋が無く、幅 0 の木分解を返す。幅は 0 か 1 か 2 で、木幅そのもの (2 以下のとき)。
//
// 消せるかは、異なる隣が 2 個以下かだけで決まる。そこで頂点ごとに、異なる隣を 3 個まで配列に持ち、4 個目からはリストに積んでおく。
// 配列に空きができたときだけ、消した頂点と配列にある頂点を飛ばしながらリストから 1 個補う。多重辺の判定に、隣接の並べ替えも
// ハッシュも要らない。リストの要素は高々 1 回しか取り出さず、消すたびに増えるのは高々 2 個なので、全体で O(n + m)。
// 初めに次数 1 の頂点を全部はがす。残りがあれば閉路があるので、次数 2 の頂点を消した時点で木幅は 2 になる。
// 消した頂点の配列には、消したときの隣がそのまま残るので、袋はそこから作る。
// 隣を 3 個まで配列に持つ方法は、reinsirk の sirkit-cpp-library の Graph/Tree_Decomposition_Width_Two.cpp (CC0-1.0、
// https://github.com/reinsirk/sirkit-cpp-library) による。消す順と返す型を変えた。
struct TreeDecompositionWidth2 {
 int width;                                  // 木分解の幅 (0, 1, 2)。頂点が 0 個なら 0
 int root;                                   // 袋の木の根 (最後に消した頂点)。頂点が 0 個なら -1
 std::vector<int> start;                     // 長さ n + 1。袋 u の頂点は vertex[start[u]] から start[u + 1] の手前
 std::vector<int> vertex;                    // 袋の中の頂点。袋 u の先頭は u
 std::vector<std::array<int, 2>> tree_edge;  // 袋の木の辺 (親, 子)
};
namespace tree_decomposition_width2_internal {
class Graph {
 static constexpr unsigned NIL= ~0u;
 struct Node {
  std::array<int, 3> nb{-1, -1, -1};  // 異なる隣を 3 個まで。前から詰める
  int deg= 0;                         // 異なる隣の数と 3 の小さいほう。消した頂点では ~(消した順番)
  unsigned head= NIL;                 // 配列に入らなかった隣のリスト
  bool has(int v) const { return int(nb[0] == v) | int(nb[1] == v) | int(nb[2] == v); }
 };
 struct Arc {
  unsigned next;
  int to;
 };
 std::vector<Node> node;
 std::vector<Arc> arc;
 void defer(Node& a, int v) { arc.push_back({a.head, v}), a.head= unsigned(arc.size() - 1); }
 void link(Node& a, int v) {
  if(a.deg < 3) a.nb[a.deg++]= v;
  else defer(a, a.nb[2]), a.nb= {v, a.nb[0], a.nb[1]};  // 新しい隣を配列に置くと、続けて来た同じ辺を配列だけで落とせる
 }
 // u の隣から v を除き、w >= 0 なら w を足す。u の次数が減って limit になったら order に積む。
 void replace(int u, int v, int w, int limit) {
  Node& a= node[u];
  const bool add= w >= 0 && !a.has(w);
  const int i= a.nb[0] == v ? 0 : a.nb[1] == v ? 1 : 2;
  if(a.nb[i] != v) {  // v はリストの中。配列は 3 個のままなので、w もリストに積むだけでよい
   if(add) defer(a, w);
   return;
  }
  if(add) return void(a.nb[i]= w);
  while(a.head != NIL) {
   const auto [next, to]= arc[a.head];
   a.head= next;
   if(node[to].deg >= 0 && !a.has(to)) return void(a.nb[i]= to);
  }
  a.nb[i]= a.nb[--a.deg], a.nb[a.deg]= -1;
  if(a.deg == limit) order.push_back(u);
 }
public:
 std::vector<int> order;  // 消す順
 Graph(int n, std::size_t m): node(n) { arc.reserve(std::min(m, std::size_t(n))), order.reserve(n); }
 // 辺を足す。これまでに無い辺だと言い切れるときだけ true。
 bool add(int u, int v) {
  Node &a= node[u], &b= node[v];
  if(a.has(v) || (a.deg == 3 && b.has(u))) return false;
  const bool fresh= a.deg < 3 || b.deg < 3;
  return link(a, v), link(b, u), fresh;
 }
 // 次数が limit 以下の頂点を、無くなるまで消す。
 void eliminate(int limit) {
  std::size_t i= order.size();
  for(int v= 0; v < int(node.size()); ++v)
   if(0 <= node[v].deg && node[v].deg <= limit) order.push_back(v);
  for(; i < order.size(); ++i) {
   const int v= order[i], a= node[v].nb[0], b= node[v].nb[1];
   node[v].deg= ~int(i);
   if(a >= 0) replace(a, v, b, limit);
   if(b >= 0) replace(b, v, a, limit);
  }
 }
 // 消した v の、消したときの隣を消えた順に。無ければ -1。
 std::array<int, 2> later(int v) const {
  auto [a, b, c]= node[v].nb;
  if(b >= 0 && ~node[a].deg > ~node[b].deg) std::swap(a, b);
  return {a, b};
 }
};
}  // namespace tree_decomposition_width2_internal
template <EdgeRange Es> std::optional<TreeDecompositionWidth2> tree_decomposition_width2(int n, const Es& es) {
 assert(n >= 0 && es.size() < (std::size_t(1) << 30));
 if(n == 0) return TreeDecompositionWidth2{0, -1, {0}, {}, {}};
 tree_decomposition_width2_internal::Graph g(n, es.size());
 // 木幅 2 以下の単純グラフの辺は 2n - 3 本以下 (n >= 2)。それを超えたと分かったら打ち切る。
 std::size_t cnt= 0;
 for(const auto& [a, b]: es) {
  assert(0 <= a && a < n && 0 <= b && b < n);
  if(a != b && g.add(a, b) && ++cnt > 2 * std::size_t(n) - 3) return std::nullopt;
 }
 g.eliminate(1);
 const bool forest= int(g.order.size()) == n;
 if(!forest) g.eliminate(2);
 if(int(g.order.size()) != n) return std::nullopt;
 TreeDecompositionWidth2 r{forest ? cnt > 0 : 2, g.order.back(), {}, {}, {}};
 r.start.resize(n + 1), r.vertex.reserve(3 * std::size_t(n)), r.tree_edge.reserve(n - 1);
 for(int v= 0; v < n; ++v) {
  const auto [a, b]= g.later(v);
  r.start[v]= int(r.vertex.size()), r.vertex.push_back(v);
  if(a >= 0) r.vertex.push_back(a);
  if(b >= 0) r.vertex.push_back(b);
  if(v != r.root) r.tree_edge.push_back({a >= 0 ? a : r.root, v});
 }
 r.start[n]= int(r.vertex.size());
 return r;
}
