#pragma once
#include <utility>
#include <vector>
#include "neo/algo/compute/geo/half_plane_intersection.hpp"
#include "neo/base/core/geo/Convex.hpp"
#include "neo/base/core/geo/Line.hpp"
#include "neo/base/core/geo/Point.hpp"
// パワーダイアグラム。点 p_i と重み w_i から、セル V_i = {x : |x - p_i|^2 - w_i <= |x - p_j|^2 - w_j
// (すべての j)} を box で切った凸多角形を作り、入力の添字の順に返す。重みがすべて 0 なら Voronoi 図。
// セルは反時計回りの Convex<R> で、空のセル (隠れた点) は空の Convex<R> にする。
// 壁は p_i を引いた相対座標 y = x - p_i で 2 y . d <= |d|^2 - w_j + w_i (d = p_j - p_i) と作り、
// 最後に p_i を足して戻す。こうすると壁の定数が p_i の大きさに依らず、座標が大きくても桁が落ちない。
// 半平面交差に渡す点の相対座標は、sgn の絶対値の EPS 1e-9 が 1 点に集まる壁の頂点のずれに負けないよう、
// 2^16 倍する (向きは倍率を掛けない。向きまで倍率を掛けると、平行な壁の向きの外積に残る丸めが EPS を
// 超えて、同じ向きの壁がまとまらない)。倍率は 2 の累乗なので座標の丸めは増えない。
// R は浮動小数。1 セルあたり N-1 本と box の辺の半平面を半平面交差で解くので O(N^2 log N)。
// 同じ点で同じ重みの点は、いちばん小さい添字の 1 つだけがセルを持つ。同じ点で重みが違う点は、
// 重みの大きい方がセルを持ち、小さい方はセルが空になる。
template <class R> std::vector<Convex<R>> power_diagram(const std::vector<Point<R>>& ps, const std::vector<R>& ws, const Convex<R>& box) {
 using P= Point<R>;
 const int n= (int)ps.size();
 std::vector<Convex<R>> ret(n);
 if(n == 0 || box.size() < 3 || !(box.area2() > 0)) return ret;
 constexpr int shift= 16;
 const R scale= (R)(1ULL << shift), inv_scale= 1 / scale;
 Affine<R> back;
 back.a00= back.a11= inv_scale;
 const auto bes= box.edges();
 // box の 2 倍の面積 (box[0] を引いた座標で計算する)。
 R box_a2= 0;
 for(size_t k= 0; k < box.size(); ++k) {
  const P a= box[k] - box[0], b= box[(k + 1) % box.size()] - box[0];
  box_a2+= a.x * b.y - a.y * b.x;
 }
 if(box_a2 < 0) box_a2= -box_a2;
 // 面積が box の 1e-12 倍以下のセル (0 面積の点・線分になる退化のセル) は空にする。
 const R tol= 1e-12 * box_a2 * scale * scale;
 for(int i= 0; i < n; ++i) {
  bool hidden= false;
  std::vector<Line<R>> ls;
  ls.reserve(n - 1 + bes.size());
  const P pi= ps[i];
  for(int j= 0; j < n; ++j) {
   if(j == i) continue;
   // 同じ点の点。重みが大きい方が勝ち、重みも同じなら添字の小さい方が勝つ。
   if(ps[j] == pi) {
    if(ws[j] > ws[i] || (ws[j] == ws[i] && j < i)) {
     hidden= true;
     break;
    }
    continue;
   }
   const P d0= ps[j] - pi;
   const R dd= (R)norm2(d0);
   const R c= dd - ws[j] + ws[i];
   // 点は scale 倍、向きはそのまま。cross(!d0, Y - p0) = scale * (c / 2 - d0 . (Y / scale)) >= 0
   // が 2 Y . d0 <= scale c と同じ (Y は scale 倍した相対座標)。
   ls.emplace_back(d0 * (scale * c / (2 * dd)), !d0);
  }
  if(hidden) continue;
  for(const auto& e: bes) ls.emplace_back((e.p - pi) * scale, e.q - e.p);
  const Convex<R> cell= half_plane_intersection(std::move(ls));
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
