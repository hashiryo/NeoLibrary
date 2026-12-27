#pragma once
#include <array>
#include <cstddef>
#include <type_traits>
#include <vector>
// 区間から区間へ辺を張るグラフ。元の頂点を [0, n) に置き、そのあとに区間を表す頂点を 2 組 (区間へ配る木と、区間から集める木) 置いて、
// 区間への辺と区間からの辺を O(log n) 本の辺で表す。辺を張ったあとのグラフは、頂点の数 n、辺の並び es (EdgeRange)、
// 辺の番号で引く重み weight で持つ (weight[i] が es[i] の重み)。es はそのまま adjacency_vertex などに渡せる。
//   add(s, t, c):                                   s → t
//   add_from_range(s_l, s_r, t, c):                 [s_l, s_r) の各頂点 → t
//   add_to_range(s, t_l, t_r, c):                   s → [t_l, t_r) の各頂点
//   add_from_range_to_range(s_l, s_r, t_l, t_r, c): [s_l, s_r) → [t_l, t_r)。頂点を 1 つ使うので、グラフの頂点が 1 つ増える。
// 区間の木の辺の重みは 0。add_from_range_to_range を呼ぶたびに頂点が 1 つ増えるので、n は作ったあとに読む。
// 構築は O(n) で、辺は 4n - 4 本。add_from_range と add_to_range は 1 回 O(log n) 本、add_from_range_to_range は O(log n) 本。
// Cost に void を渡すと、重みを持たない (強連結成分分解や、辺の数だけを数える探索のため)。
template <class Cost= int> class RangeToRangeGraph {
 static constexpr bool W= !std::is_void_v<Cost>;
 using C= std::conditional_t<W, Cost, int>;
 struct None {};
 int base;
 // 区間の木の頂点 (1 以上 2n 未満の番号) を、配る木と集める木の頂点の番号に直す。葉 (n 以上 2n 未満) は元の頂点そのもの。
 [[gnu::always_inline]] inline int to_upper_idx(int i) const { return i >= base ? i - base : base + i; }
 [[gnu::always_inline]] inline int to_lower_idx(int i) const { return i >= base ? i - base : base + base + i; }
 void reserve(std::size_t m) {
  es.reserve(m);
  if constexpr(W) weight.reserve(m);
 }
public:
 int n;                               // 作ったグラフの頂点の数 (元の頂点の数の 3 倍から、add_from_range_to_range のたびに増える)
 std::vector<std::array<int, 2>> es;  // 辺の並び (EdgeRange)
 [[no_unique_address]] std::conditional_t<W, std::vector<C>, None> weight;  // 辺の番号で引く重み
 explicit RangeToRangeGraph(int vertex_count): base(vertex_count), n(3 * vertex_count) {
  reserve(4 * std::size_t(vertex_count));
  // 配る木は親から子へ (区間の頂点から、その中の頂点へ)。集める木は子から親へ (頂点から、それを含む区間の頂点へ)。
  for(int i= 2; i < vertex_count + vertex_count; ++i) add(to_upper_idx(i / 2), to_upper_idx(i));
  for(int i= 2; i < vertex_count + vertex_count; ++i) add(to_lower_idx(i), to_lower_idx(i / 2));
 }
 void add(int s, int t, [[maybe_unused]] C c= 0) {
  if(es.size() == es.capacity()) [[unlikely]] reserve(4 * es.size() + 16);  // 触らない分は実際のメモリを使わないので、大きく伸ばして写す回数を減らす
  es.push_back({s, t});
  if constexpr(W) weight.push_back(c);
 }
 // [s_l, s_r) の各頂点 → t
 void add_from_range(int s_l, int s_r, int t, C c= 0) {
  for(int l= s_l + base, r= s_r + base; l < r; l>>= 1, r>>= 1) {
   if(l & 1) add(to_lower_idx(l++), t, c);
   if(r & 1) add(to_lower_idx(--r), t, c);
  }
 }
 // s → [t_l, t_r) の各頂点
 void add_to_range(int s, int t_l, int t_r, C c= 0) {
  for(int l= t_l + base, r= t_r + base; l < r; l>>= 1, r>>= 1) {
   if(l & 1) add(s, to_upper_idx(l++), c);
   if(r & 1) add(s, to_upper_idx(--r), c);
  }
 }
 // [s_l, s_r) → [t_l, t_r)。真ん中に頂点を 1 つ立て、そこを経由させる。
 void add_from_range_to_range(int s_l, int s_r, int t_l, int t_r, C c= 0) {
  const int v= n++;
  add_from_range(s_l, s_r, v, c);
  add_to_range(v, t_l, t_r, 0);
 }
};
