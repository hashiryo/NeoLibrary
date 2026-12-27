#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <limits>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/algo/compute/geo/convex_hull_3d.hpp"
#include "neo/algo/compute/geo/half_plane_intersection.hpp"
#include "neo/base/core/geo/Convex.hpp"
#include "neo/base/core/geo/Line.hpp"
#include "neo/base/core/geo/Point.hpp"
#include "neo/base/core/geo/Point3D.hpp"
// パワーダイアグラム。点 p_i と重み w_i から、セル V_i = {x : |x - p_i|^2 - w_i <= |x - p_j|^2 - w_j
// (すべての j)} を box で切った凸多角形を作り、入力の添字の順に返す。重みがすべて 0 なら Voronoi 図。
// セルは反時計回りの Convex<R> で、空のセル (隠れた点) は空の Convex<R> にする。
// 浮動小数の入力の版は、壁は p_i を引いた相対座標 y = x - p_i で 2 y . d <= |d|^2 - w_j + w_i
// (d = p_j - p_i) と作り、最後に p_i を足して戻す。こうすると壁の定数が p_i の大きさに依らず、
// 座標が大きくても桁が落ちない。半平面交差の中の判定は浮動小数では相対なので、点の座標はそのまま渡す。
// R は浮動小数。セルごとに、近い壁 32 本と box の辺を半平面交差で解き、できた多角形に届く壁が残っていれば、それも足して解き直す。
// 壁までの距離は全部の組で求めるので O(N^2) で、届く壁が多いときは O(N^2 log N)。
// 同じ点で同じ重みの点は、いちばん小さい添字の 1 つだけがセルを持つ。
// 同じ点で重みが違う点は、重みの大きい方がセルを持ち、小さい方はセルが空になる。
// 整数の入力の版は、点を (x, y, x^2 + y^2 - w) と 3 次元に持ち上げ、凸包の下側の面 (外向きの法線の
// z 成分が負の面) の辺を regular triangulation の辺として、各セルを隣の点との壁と box だけで切る。
// 隣の数の和は O(N) なので、期待 O(N log N) になる。隠れた点は下側の面に現れない点。セルの約束は
// 浮動小数の版と同じ。持ち上げた点がすべて同一平面か同一直線で 3 次元凸包が空になるときは、
// 2 次元の凸包 (鉛直でない平面) か (t, z) の下側の鎖 (鉛直な平面) から見える点と辺を求める。
namespace power_diagram_internal {
using i128= __int128;
using u128= unsigned __int128;
// 整数の入力の版の数の範囲。座標の上限 B = 10^9、重みの上限 W = 10^18。
// 持ち上げた z = x^2 + y^2 - w は [-W, 2B^2 + W] に収まり、差の上限は Z = 2B^2 + 2W。
// B = 10^9、W = 10^18 では Z = 4 * 10^18 <= LLONG_MAX (9.22 * 10^18)。
inline constexpr long long coord_bound= 1000000000LL;
inline constexpr long long weight_bound= 1000000000000000000LL;
inline constexpr u128 coord_bound_u= 1000000000ULL;
inline constexpr u128 weight_bound_u= 1000000000000000000ULL;
inline constexpr u128 z_diff_bound= 2 * coord_bound_u * coord_bound_u + 2 * weight_bound_u;
inline constexpr u128 i128_max_u= ~(u128)0 >> 1;
static_assert(z_diff_bound <= (u128)std::numeric_limits<long long>::max(), "持ち上げた z の差が long long に収まらない");
// orient3d の展開の 6 項 (|abx * (acy * adz - acz * ady)| など) の和の上界は 24 B^2 Z。
// B = 10^9、W = 10^18 では 24 * 10^18 * 4 * 10^18 = 9.6 * 10^37 <= 2^127 - 1 (1.70 * 10^38)。
static_assert(24 * coord_bound_u * coord_bound_u * z_diff_bound <= i128_max_u, "orient3d が __int128 に収まらない");
// 退化の 2 次元凸包と下側の鎖の外積の上界は 4 B Z (2B と Z の積の差)。
static_assert(4 * coord_bound_u * z_diff_bound <= i128_max_u, "退化の外積が __int128 に収まらない");
template <class K> void check_bounds(const std::vector<Point<K>>& ps, const std::vector<K>& ws) {
 static_assert(std::is_integral_v<K> && std::is_signed_v<K>, "座標と重みは符号付きの整数だけを受ける");
 static_assert(sizeof(K) <= sizeof(long long), "座標と重みは long long 以下の幅の型だけを受ける");
 assert(ps.size() == ws.size());
 for(size_t i= 0; i < ps.size(); ++i) {
  const long long x= (long long)ps[i].x, y= (long long)ps[i].y, w= (long long)ws[i];
  assert(-coord_bound <= x && x <= coord_bound);
  assert(-coord_bound <= y && y <= coord_bound);
  assert(-weight_bound <= w && w <= weight_bound);
 }
}
template <class K> Point3D<long long> lift_point(const Point<K>& p, K w) {
 const long long x= (long long)p.x, y= (long long)p.y, wl= (long long)w;
 const i128 z= (i128)x * x + (i128)y * y - (i128)wl;
 assert((i128)std::numeric_limits<long long>::min() <= z && z <= (i128)std::numeric_limits<long long>::max());
 return Point3D<long long>{x, y, (long long)z};
}
// regular triangulation の見える点と辺。visible と adj は入力の添字、edges は (小さい方, 大きい方) の組。
struct RtData {
 std::vector<char> visible;
 std::vector<std::vector<int>> adj;
 std::vector<std::pair<int, int>> edges;
};
template <class K> RtData build_rt(const std::vector<Point<K>>& ps, const std::vector<K>& ws) {
 check_bounds(ps, ws);
 const int n= (int)ps.size();
 RtData rt;
 rt.visible.assign(n, 0);
 rt.adj.resize(n);
 if(n == 0) return rt;
 std::vector<Point3D<long long>> lifted(n);
 for(int i= 0; i < n; ++i) lifted[i]= lift_point(ps[i], ws[i]);
 std::vector<int> ord(n);
 std::iota(ord.begin(), ord.end(), 0);
 std::sort(ord.begin(), ord.end(), [&](int i, int j) {
  if(lifted[i] != lifted[j]) return lifted[i] < lifted[j];
  return i < j;
 });
 // 同じ持ち上げた点は 1 つにまとめ、いちばん小さい入力の添字を代表にする。
 std::vector<Point3D<long long>> pts;
 std::vector<int> orig;
 pts.reserve(n), orig.reserve(n);
 for(int i : ord) {
  if(pts.empty() || pts.back() != lifted[i]) pts.push_back(lifted[i]), orig.push_back(i);
 }
 const int m= (int)pts.size();
 auto edge_u= [](int a, int b) {
  if(a > b) std::swap(a, b);
  return std::pair<int, int>{a, b};
 };
 std::vector<std::pair<int, int>> uedges;
 std::vector<char> visu(m, 0);
 if(m == 1) {
  visu[0]= 1;
 } else {
  const auto faces= convex_hull_3d(pts);
  if(!faces.empty()) {
   for(const auto& f : faces) {
    const int a= f[0], b= f[1], c= f[2];
    const i128 ux= (i128)pts[b].x - pts[a].x, uy= (i128)pts[b].y - pts[a].y;
    const i128 vx= (i128)pts[c].x - pts[a].x, vy= (i128)pts[c].y - pts[a].y;
    // 外から見て反時計回りの面の外向き法線の z 成分。負なら下側の面。
    if(ux * vy - uy * vx < 0) {
     visu[a]= visu[b]= visu[c]= 1;
     uedges.push_back(edge_u(a, b));
     uedges.push_back(edge_u(b, c));
     uedges.push_back(edge_u(c, a));
    }
   }
  }
  if(uedges.empty()) {
   // 退化: 持ち上げた点がすべて同一平面か同一直線 (または m <= 3)。
   int q= -1;
   for(int t= 1; t < m; ++t)
    if(pts[t].x != pts[0].x || pts[t].y != pts[0].y) {
     q= t;
     break;
    }
   if(q < 0) {
    // xy が同じ点だけ。いちばん低い点 (重みが大きい点) だけが見える。
    int best= 0;
    for(int t= 1; t < m; ++t)
     if(pts[t].z < pts[best].z) best= t;
    visu[best]= 1;
   } else {
    const i128 dx= (i128)pts[q].x - pts[0].x, dy= (i128)pts[q].y - pts[0].y;
    bool collinear= true;
    for(int t= 0; t < m && collinear; ++t) {
     const i128 rx= (i128)pts[t].x - pts[0].x, ry= (i128)pts[t].y - pts[0].y;
     if(rx * dy - ry * dx != 0) collinear= false;
    }
    if(!collinear) {
     // 平面は鉛直でない。xy を射影した厳密な 2 次元凸包の角が見え、辺はその周になる。
     std::vector<int> idx(m);
     std::iota(idx.begin(), idx.end(), 0);
     std::sort(idx.begin(), idx.end(), [&](int a, int b) {
      if(pts[a].x != pts[b].x) return pts[a].x < pts[b].x;
      if(pts[a].y != pts[b].y) return pts[a].y < pts[b].y;
      return a < b;
     });
     auto cross2= [&](int a, int b, int c) -> i128 {
      return ((i128)pts[b].x - pts[a].x) * ((i128)pts[c].y - pts[a].y) - ((i128)pts[b].y - pts[a].y) * ((i128)pts[c].x - pts[a].x);
     };
     std::vector<int> h(2 * m);
     int k= 0;
     for(int id : idx) {
      while(k >= 2 && cross2(h[k - 2], h[k - 1], id) <= 0) --k;
      h[k++]= id;
     }
     for(int t= m - 2, lim= k + 1; t >= 0; --t) {
      const int id= idx[t];
      while(k >= lim && cross2(h[k - 2], h[k - 1], id) <= 0) --k;
      h[k++]= id;
     }
     if(k > 1) --k;
     h.resize(k);
     if(h.size() == 1) visu[h[0]]= 1;
     for(int t= 0; t < (int)h.size(); ++t) {
      const int a= h[t], b= h[(t + 1) % h.size()];
      if(a == b) continue;
      visu[a]= visu[b]= 1;
      uedges.push_back(edge_u(a, b));
     }
    } else {
     // 鉛直な平面。t は xy の線に沿って変わる座標で、(t, z) の厳密な下側の鎖が見える。
     bool x_varies= false;
     for(int t= 1; t < m; ++t)
      if(pts[t].x != pts[0].x) x_varies= true;
     auto tval= [&](int i) -> long long { return x_varies ? pts[i].x : pts[i].y; };
     std::vector<int> idx(m);
     std::iota(idx.begin(), idx.end(), 0);
     std::sort(idx.begin(), idx.end(), [&](int a, int b) {
      const long long ta= tval(a), tb= tval(b);
      if(ta != tb) return ta < tb;
      if(pts[a].z != pts[b].z) return pts[a].z < pts[b].z;
      return a < b;
     });
     // 同じ t ではいちばん低い点だけを残す。
     std::vector<int> cand;
     for(int id : idx) {
      if(!cand.empty() && tval(cand.back()) == tval(id)) continue;
      cand.push_back(id);
     }
     auto cross_tz= [&](int a, int b, int c) -> i128 {
      return ((i128)tval(b) - tval(a)) * ((i128)pts[c].z - pts[a].z) - ((i128)pts[b].z - pts[a].z) * ((i128)tval(c) - tval(a));
     };
     std::vector<int> st;
     for(int id : cand) {
      while(st.size() >= 2 && cross_tz(st[st.size() - 2], st.back(), id) <= 0) st.pop_back();
      st.push_back(id);
     }
     if(st.size() == 1) visu[st[0]]= 1;
     for(int t= 0; t + 1 < (int)st.size(); ++t) {
      visu[st[t]]= visu[st[t + 1]]= 1;
      uedges.push_back(edge_u(st[t], st[t + 1]));
     }
    }
   }
  }
 }
 std::sort(uedges.begin(), uedges.end());
 uedges.erase(std::unique(uedges.begin(), uedges.end()), uedges.end());
 rt.edges.reserve(uedges.size());
 for(const auto& [a, b] : uedges) {
  int oa= orig[a], ob= orig[b];
  if(oa > ob) std::swap(oa, ob);
  rt.edges.emplace_back(oa, ob);
 }
 std::sort(rt.edges.begin(), rt.edges.end());
 rt.edges.erase(std::unique(rt.edges.begin(), rt.edges.end()), rt.edges.end());
 for(int i= 0; i < m; ++i)
  if(visu[i]) rt.visible[orig[i]]= 1;
 for(const auto& [a, b] : rt.edges) rt.adj[a].push_back(b), rt.adj[b].push_back(a);
 return rt;
}
}
template <class R> requires(std::is_floating_point_v<R>) std::vector<Convex<R>> power_diagram(const std::vector<Point<R>>& ps, const std::vector<R>& ws, const Convex<R>& box) {
 using P= Point<R>;
 const int n= (int)ps.size();
 std::vector<Convex<R>> ret(n);
 if(n == 0 || box.size() < 3 || !(box.area2() > 0)) return ret;
 Affine<R> back;
 const auto bes= box.edges();
 // box の 2 倍の面積 (box[0] を引いた座標で計算する)。
 R box_a2= 0;
 for(size_t k= 0; k < box.size(); ++k) {
  const P a= box[k] - box[0], b= box[(k + 1) % box.size()] - box[0];
  box_a2+= a.x * b.y - a.y * b.x;
 }
 if(box_a2 < 0) box_a2= -box_a2;
 // 面積が box の 1e-12 倍以下のセル (0 面積の点・線分になる退化のセル) は空にする。
 const R tol= 1e-12 * box_a2;
 constexpr int K= 32;
 constexpr double INF= std::numeric_limits<double>::infinity();
 std::vector<double> key(n);  // 壁までの符号つきの距離を t として、4 t |t|。どの壁を使うかを選ぶだけなので double で足りる
 std::vector<int> id;
 for(int i= 0; i < n; ++i) {
  bool hidden= false;
  const P pi= ps[i];
  for(int j= 0; j < n; ++j) {
   const P d0= ps[j] - pi;
   const double x= (double)d0.x, y= (double)d0.y, dd= x * x + y * y, c= dd + (double)(ws[i] - ws[j]);
   key[j]= c * (c < 0 ? -c : c) / dd;
   if(dd == 0) [[unlikely]] {
    // 同じ点の点。重みが大きい方が勝ち、重みも同じなら添字の小さい方が勝つ。
    key[j]= INF;
    if(j != i && (ws[j] > ws[i] || (ws[j] == ws[i] && j < i))) {
     hidden= true;
     break;
    }
   }
  }
  if(hidden) continue;
  // id の壁と box で切る。
  const auto cut= [&] {
   std::vector<Line<R>> ls;
   ls.reserve(id.size() + bes.size());
   for(int j: id) {
    const P d0= ps[j] - pi;
    const R dd= (R)norm2(d0), c= dd - ws[j] + ws[i];
    // cross(!d0, y - p0) = c / 2 - d0 . y >= 0 が 2 y . d0 <= c と同じ。
    ls.emplace_back(d0 * (c / (2 * dd)), !d0);
   }
   for(const auto& e: bes) ls.emplace_back(e.p - pi, e.q - e.p);
   return half_plane_intersection(std::move(ls));
  };
  // 近い K 本を選ぶ。2K 本たまるごとに半分に絞り、それより遠い壁を見ない。
  double far= INF;
  const auto trim= [&] {
   std::nth_element(id.begin(), id.begin() + K - 1, id.end(), [&](int a, int b) { return key[a] < key[b]; });
   id.resize(K), far= key[id.back()];
  };
  id.clear();
  for(int j= 0; j < n; ++j)
   if(key[j] < far) {
    id.push_back(j);
    if(id.size() == 2 * K) trim();
   }
  if(id.size() > K) trim();
  Convex<R> cell= cut();
  if(cell.size() < 3) continue;
  if(far < INF) {
   // 頂点までの距離の最大 r までに、使っていない壁があれば、r までの壁を全部使って切り直す。r より遠い壁の半平面は、半径 r の円板を
   // 含むので、セルを切らない。
   double r= 0;
   for(const P& v: cell) r= std::max(r, (double)norm2(v));
   const double lim= 4 * r * (1 + 1e-9);
   const auto used= std::count_if(id.begin(), id.end(), [&](int j) { return key[j] <= lim; });
   if(lim >= far && std::count_if(key.begin(), key.end(), [&](double k) { return k <= lim; }) > used) {
    id.clear();
    for(int j= 0; j < n; ++j)
     if(key[j] <= lim) id.push_back(j);
    cell= cut();
   }
  }
  if(cell.size() < 3) continue;
  // 面積が 0 のセルを空にする。境界の頂点のずれでできる面積は tol より小さい。
  R a2= 0;
  for(int k= 0; k < (int)cell.size(); ++k) {
   const P a= cell[k] - cell[0], b= cell[(k + 1) % cell.size()] - cell[0];
   a2+= a.x * b.y - a.y * b.x;
  }
  if(a2 > -tol && a2 < tol) continue;
  back.b= pi;
  ret[i]= back(cell);
 }
 return ret;
}
// 整数の入力の regular triangulation の辺。点 p_i と重み w_i を (x, y, x^2 + y^2 - w) と持ち上げた
// 凸包の下側の面の辺を、(小さい方の添字, 大きい方の添字) の組を辞書式に並べて返す。
// 同じ持ち上げた点は 1 つにまとめて小さい添字を代表にし、その点を含む辺は返さない。
// 持ち上げた点がすべて同一平面か同一直線の退化では、見える点を 2 次元凸包か下側の鎖で決めて、
// その周の辺を返す (共円の点は、すべての凸包の周の辺だけを返し、対角線は返さない)。
// 座標の絶対値は 10^9、重みの絶対値は 10^18 以下で、超える入力は assert で止まる。
template <class K> requires(std::is_integral_v<K> && std::is_signed_v<K> && (sizeof(K) <= sizeof(long long))) std::vector<std::pair<int, int>> regular_triangulation_edges(const std::vector<Point<K>>& ps, const std::vector<K>& ws) {
 return power_diagram_internal::build_rt(ps, ws).edges;
}
// 整数の入力のパワーダイアグラムのセル。K は符号付き整数で、R は浮動小数。
// 点 p_i と重み w_i を (x, y, x^2 + y^2 - w) と持ち上げ、3 次元凸包の下側の面から見える点と
// 隣の点を求め、各セルを隣の点との壁と box だけで half_plane_intersection で切る (期待 O(N log N))。
// セルの約束と面積 0 のセルの切る値は浮動小数の版と同じ。座標の絶対値は 10^9、重みの絶対値は 10^18 以下で、
// 超える入力は assert で止まる。
template <class K, class R> requires(std::is_integral_v<K> && std::is_signed_v<K> && (sizeof(K) <= sizeof(long long)) && std::is_floating_point_v<R>) std::vector<Convex<R>> power_diagram(const std::vector<Point<K>>& ps, const std::vector<K>& ws, const Convex<R>& box) {
 using P= Point<R>;
 using i128= __int128;
 const int n= (int)ps.size();
 std::vector<Convex<R>> ret(n);
 power_diagram_internal::check_bounds(ps, ws);
 if(n == 0 || box.size() < 3 || !(box.area2() > 0)) return ret;
 const auto rt= power_diagram_internal::build_rt(ps, ws);
 Affine<R> back;
 const auto bes= box.edges();
 R box_a2= 0;
 for(size_t k= 0; k < box.size(); ++k) {
  const P a= box[k] - box[0], b= box[(k + 1) % box.size()] - box[0];
  box_a2+= a.x * b.y - a.y * b.x;
 }
 if(box_a2 < 0) box_a2= -box_a2;
 const R tol= 1e-12 * box_a2;
 for(int i= 0; i < n; ++i) {
  if(!rt.visible[i]) continue;
  const P pi{(R)(long long)ps[i].x, (R)(long long)ps[i].y};
  std::vector<Line<R>> ls;
  ls.reserve(rt.adj[i].size() + bes.size());
  for(const int j : rt.adj[i]) {
   const long long dx= (long long)ps[j].x - (long long)ps[i].x;
   const long long dy= (long long)ps[j].y - (long long)ps[i].y;
   const i128 dd= (i128)dx * dx + (i128)dy * dy;
   const i128 c= dd - (i128)(long long)ws[j] + (i128)(long long)ws[i];
   const P d0{(R)dx, (R)dy};
   ls.emplace_back(d0 * ((R)c / (2 * (R)dd)), !d0);
  }
  for(const auto& e: bes) ls.emplace_back(e.p - pi, e.q - e.p);
  const Convex<R> cell= half_plane_intersection(std::move(ls));
  if(cell.size() < 3) continue;
  R a2= 0;
  for(int k= 0; k < (int)cell.size(); ++k) {
   const P a= cell[k] - cell[0], b= cell[(k + 1) % cell.size()] - cell[0];
   a2+= a.x * b.y - a.y * b.x;
  }
  if(a2 > -tol && a2 < tol) continue;
  back.b= pi;
  ret[i]= back(cell);
 }
 return ret;
}
