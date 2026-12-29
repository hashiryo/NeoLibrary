#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/geo/Point3D.hpp"
#include "neo/base/core/util/splitmix64.hpp"
// 3 次元凸包 (面ごとに見える点の一覧 (競合の一覧) を持つ乱択の逐次添加、Clarkson–Shor)。
// 整数の座標だけを受け、向きの判定は orient3d の符号で exact に行う (int 以下の座標は、絶対値が 10^9 以下なら exact)。
// 返すのは凸包の表面の三角形の面で、頂点は入力の添字、外から見て反時計回り (外向き)。
// 同じ点は 1 つにまとめ、その座標の点のうち入力の添字がいちばん小さいものを代表にする。
// 全部の点が同一平面か同一直線か、異なる点が 3 個以下なら空を返す。面の中や辺の上にある点は
// 凸包の頂点にしない。4 点以上が同一平面の面は三角形に分けたまま返し、分け方は決めない。
// 点を混ぜる乱数は splitmix64 で、種は固定 (shuffle_seed) なので、同じ入力には同じ面を返す。
// さいごに共平面の面をまとめて、共平面の点の 2 次元凸包で三角形に分け直し、面の中や辺の上の
// 点を頂点から外す。期待計算量は O(N log N)、返す面の数は O(N)、作業領域も O(N) (期待)。
namespace convex_hull_3d_internal {
using u64= unsigned long long;
inline constexpr u64 shuffle_seed= 0x9E3779B97F4A7C15ULL;
template <class T> void shuffle(std::vector<T>& a, u64 seed= shuffle_seed) {
 if(a.size() <= 1) return;
 splitmix64_internal::SplitMix64 rng(seed);
 for(int i= (int)a.size() - 1; i >= 1; --i) {
  const u64 r= rng.next();
  const int j= (int)(r % (u64)(i + 1));
  if(i != j) std::swap(a[i], a[j]);
 }
}
inline constexpr u64 make_handle(int id, int gen) { return (u64((unsigned)gen) << 32) | u64((unsigned)id); }
inline constexpr int handle_id(u64 h) { return (int)(unsigned)h; }
inline constexpr int handle_gen(u64 h) { return (int)(unsigned)(h >> 32); }
// orient3d の符号を持つ値 (呼ぶ側は 0 との大小だけを見る)。int 以下の座標では値が wide_t<K> (long long) に収まらないので、法線は long long、内積は __int128 で計算する。
// 座標の絶対値が 10^9 以下なら、差は 2 × 10^9 以下で、法線の成分は 8 × 10^18 以下。
// narrow は座標の絶対値がすべて NARROW 以下の印で、そのときは値が long long に収まる (48 B^3 以下) ので orient3d をそのまま使う。
inline constexpr long long NARROW= 500000;
template <class K> [[gnu::always_inline]] inline auto orient(bool narrow, const Point3D<K>& a, const Point3D<K>& b, const Point3D<K>& c, const Point3D<K>& d) {
 if constexpr(std::is_integral_v<K> && (sizeof(K) <= 4)) {
  if(narrow) {
   const auto v= orient3d(a, b, c, d);
   return (v > 0) - (v < 0);
  }
  using L= long long;
  const L abx= L(b.x) - a.x, aby= L(b.y) - a.y, abz= L(b.z) - a.z;
  const L acx= L(c.x) - a.x, acy= L(c.y) - a.y, acz= L(c.z) - a.z;
  const L nx= aby * acz - abz * acy, ny= abz * acx - abx * acz, nz= abx * acy - aby * acx;
  const __int128 v= __int128(nx) * (L(d.x) - a.x) + __int128(ny) * (L(d.y) - a.y) + __int128(nz) * (L(d.z) - a.z);
  return (v > 0) - (v < 0);
 } else return orient3d(a, b, c, d);  // 値をそのまま返し、呼ぶ側の比較を直接の orient3d と同じ命令にする
}
// 境界の辺 (u, v) の向きは、可視の面が持つ向きと同じ。外の面は (v, u) を持つ。
struct HorizonEdge {
 int u, v;
 u64 g;
 int r;
};
template <class K> struct Builder {
 using P= Point3D<K>;
 using W= wide_t<K>;
 struct Face {
  int v[3]= {0, 0, 0};
  // nb[e] は辺 (v[e], v[e + 1]) を逆向きの辺として共有する隣の面。handle (id, gen) で持つ。
  u64 nb[3]= {0, 0, 0};
  std::vector<int> conf;
  int gen= 0;
  bool alive= false;
 };
 const std::vector<P>& src;
 std::vector<P> pts;
 std::vector<int> orig;
 std::vector<Face> faces;
 std::vector<int> free_slots;
 std::vector<int> del_stamp;
 std::vector<std::vector<u64>> pconf;
 std::vector<char> done;
 std::vector<int> order;
 std::vector<int> ins;
 std::vector<int> vis, touched, hor_start, seen_stamp;
 std::vector<HorizonEdge> hor;
 std::vector<int> cyc, new_ids;
 bool narrow= false;  // 座標の絶対値がすべて NARROW 以下 (int 以下の型のときだけ使う)
 explicit Builder(const std::vector<P>& src): src(src) {}
 int add_face(int u, int v, int w) {
  int id;
  if(!free_slots.empty()) id= free_slots.back(), free_slots.pop_back();
  else id= (int)faces.size(), faces.emplace_back(), del_stamp.push_back(0);
  Face& f= faces[id];
  ++f.gen;
  f.v[0]= u, f.v[1]= v, f.v[2]= w;
  f.nb[0]= f.nb[1]= f.nb[2]= 0;
  f.conf.clear();
  f.alive= true;
  return id;
 }
 bool cross_is_zero(int a, int b, int c) const {
  const W ux= W(pts[b].x) - pts[a].x, uy= W(pts[b].y) - pts[a].y, uz= W(pts[b].z) - pts[a].z;
  const W vx= W(pts[c].x) - pts[a].x, vy= W(pts[c].y) - pts[a].y, vz= W(pts[c].z) - pts[a].z;
  return uy * vz - uz * vy == 0 && uz * vx - ux * vz == 0 && ux * vy - uy * vx == 0;
 }
 std::vector<std::array<int, 3>> run() {
  const int n= (int)src.size();
  std::vector<int> idx(n);
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(), [&](int i, int j) {
   if(src[i] < src[j]) return true;
   if(src[j] < src[i]) return false;
   return i < j;
  });
  pts.reserve(n), orig.reserve(n);
  for(int i: idx) {
   if(pts.empty() || !(pts.back() == src[i])) {
    pts.push_back(src[i]);
    orig.push_back(i);
   }
  }
  const int m= (int)pts.size();
  if(m < 4) return {};
  if constexpr(std::is_integral_v<K> && (sizeof(K) <= 4)) {
   narrow= true;
   for(const P& p: pts)
    for(const long long x: {(long long)p.x, (long long)p.y, (long long)p.z}) narrow&= -NARROW <= x && x <= NARROW;
  }
  order.resize(m);
  std::iota(order.begin(), order.end(), 0);
  shuffle(order);
  const int ia= order[0], ib= order[1];
  int ic_pos= -1;
  for(int t= 2; t < m; ++t) {
   if(!cross_is_zero(ia, ib, order[t])) {
    ic_pos= t;
    break;
   }
  }
  if(ic_pos < 0) return {};
  const int ic= order[ic_pos];
  int id_pos= -1;
  for(int t= ic_pos + 1; t < m; ++t) {
   if(orient(narrow, pts[ia], pts[ib], pts[ic], pts[order[t]]) != 0) {
    id_pos= t;
    break;
   }
  }
  if(id_pos < 0) return {};
  const int idd= order[id_pos];
  auto orient_out= [&](int a, int b, int c, int opp) {
   std::array<int, 3> f= {a, b, c};
   if(orient(narrow, pts[a], pts[b], pts[c], pts[opp]) > 0) std::swap(f[1], f[2]);
   return f;
  };
  const std::array<int, 3> init[4]= {
   orient_out(ia, ib, ic, idd),
   orient_out(ia, ib, idd, ic),
   orient_out(ia, ic, idd, ib),
   orient_out(ib, ic, idd, ia),
  };
  int init_id[4];
  for(int i= 0; i < 4; ++i) init_id[i]= add_face(init[i][0], init[i][1], init[i][2]);
  for(int a= 0; a < 4; ++a) {
   for(int e= 0; e < 3; ++e) {
    const int u= faces[init_id[a]].v[e], v= faces[init_id[a]].v[(e + 1) % 3];
    for(int b= 0; b < 4; ++b) {
     if(b == a) continue;
     for(int e2= 0; e2 < 3; ++e2) {
      if(faces[init_id[b]].v[e2] == v && faces[init_id[b]].v[(e2 + 1) % 3] == u) {
       faces[init_id[a]].nb[e]= make_handle(init_id[b], faces[init_id[b]].gen);
      }
     }
    }
   }
  }
  ins.reserve(m - 4);
  for(int q : order) {
   if(q != ia && q != ib && q != ic && q != idd) ins.push_back(q);
  }
  del_stamp.resize(faces.size(), 0);
  pconf.resize(m);
  seen_stamp.assign(m, 0);
  hor_start.assign(m, -1);
  done.assign(m, 0);
  done[ia]= done[ib]= done[ic]= done[idd]= 1;
  for(int q : ins) {
   for(int i= 0; i < 4; ++i) {
    const Face& f= faces[init_id[i]];
    if(orient(narrow, pts[f.v[0]], pts[f.v[1]], pts[f.v[2]], pts[q]) > 0) {
     faces[init_id[i]].conf.push_back(q);
     pconf[q].push_back(make_handle(init_id[i], f.gen));
    }
   }
  }
  int stamp= 0, cstamp= 0;
  // 消えた面への古い handle が点の一覧に溜まらないよう、16 個たまるごとに生きている面だけに
  // 詰め直して、余分な容量も放す。
  std::vector<size_t> pconf_limit(m, 16);
  auto add_pconf= [&](int q, u64 h) {
   std::vector<u64>& v= pconf[q];
   if(v.size() >= pconf_limit[q]) {
    size_t w= 0;
    for(const u64 x : v) {
     const int hid= handle_id(x), hgen= handle_gen(x);
     if(hid >= 0 && hid < (int)faces.size() && faces[hid].alive && faces[hid].gen == hgen) v[w++]= x;
    }
    if(w < v.size()) {
     std::vector<u64> tmp(v.begin(), v.begin() + w);
     v.swap(tmp);
    } else v.resize(w);
    pconf_limit[q]= w * 2 > 16 ? w * 2 : 16;
   }
   v.push_back(h);
  };
  for(int p : ins) {
   done[p]= 1;
   vis.clear();
   for(const u64 h : pconf[p]) {
    const int id= handle_id(h), g= handle_gen(h);
    if(id < (int)faces.size() && faces[id].alive && faces[id].gen == g) vis.push_back(id);
   }
   std::vector<u64>().swap(pconf[p]);
   if(vis.empty()) continue;
   ++stamp;
   for(const int id : vis) del_stamp[id]= stamp;
   hor.clear();
   for(const int id : vis) {
    const Face& f= faces[id];
    for(int e= 0; e < 3; ++e) {
     const int u= f.v[e], v= f.v[(e + 1) % 3];
     const u64 gh= f.nb[e];
     const int gid= handle_id(gh), ggen= handle_gen(gh);
     const bool gvis= gid < (int)faces.size() && faces[gid].alive && faces[gid].gen == ggen && del_stamp[gid] == stamp;
     if(!gvis) hor.push_back({u, v, gh, id});
    }
   }
   const int k= (int)hor.size();
   touched.clear();
   for(int i= 0; i < k; ++i) hor_start[hor[i].u]= i, touched.push_back(hor[i].u);
   cyc.clear();
   int cur= 0;
   for(int t= 0; t < k; ++t) {
    cyc.push_back(cur);
    cur= hor_start[hor[cur].v];
   }
   for(const int x : touched) hor_start[x]= -1;
   new_ids.resize(k);
   for(int i= 0; i < k; ++i) {
    const HorizonEdge& h= hor[cyc[i]];
    new_ids[i]= add_face(h.u, h.v, p);
   }
   for(int i= 0; i < k; ++i) {
    const HorizonEdge& h= hor[cyc[i]];
    const int id= new_ids[i];
    Face& f= faces[id];
    f.nb[0]= h.g;
    Face& g= faces[handle_id(h.g)];
    for(int e= 0; e < 3; ++e) {
     if(g.v[e] == h.v && g.v[(e + 1) % 3] == h.u) g.nb[e]= make_handle(id, f.gen);
    }
    const int j= (i + 1 == k) ? 0 : i + 1, jp= (i == 0) ? k - 1 : i - 1;
    f.nb[1]= make_handle(new_ids[j], faces[new_ids[j]].gen);
    f.nb[2]= make_handle(new_ids[jp], faces[new_ids[jp]].gen);
   }
   // 新しい面 (u, v, p) の競合の一覧は、消す面 r と、辺 (u, v) を共有する残る面 g の
   // 一覧をまとめて、新しい面の外側にある点だけを残す (q が新しい面を見るなら、r か g の
   // どちらかを見ている)。
   for(int i= 0; i < k; ++i) {
    const HorizonEdge& h= hor[cyc[i]];
    const int id= new_ids[i];
    Face& f= faces[id];
    const int srcs[2]= {h.r, handle_id(h.g)};
    ++cstamp;
    for(int s= 0; s < 2; ++s) {
     const std::vector<int>& from= faces[srcs[s]].conf;
     for(const int q : from) {
      if(done[q] || seen_stamp[q] == cstamp) continue;
      seen_stamp[q]= cstamp;
      if(orient(narrow, pts[f.v[0]], pts[f.v[1]], pts[f.v[2]], pts[q]) > 0) {
       f.conf.push_back(q);
       add_pconf(q, make_handle(id, f.gen));
      }
     }
    }
   }
   for(const int id : vis) {
    faces[id].alive= false;
    std::vector<int>().swap(faces[id].conf);
    free_slots.push_back(id);
   }
  }
  // 残った面を平面ごとにまとめ、共平面の点の 2 次元凸包で三角形に分け直す。逐次添加の途中で
  // 頂点になった点のうち、あとから面の中や辺の上に来た点をここで頂点から外す。
  std::vector<char> used(faces.size(), 0);
  std::vector<int> stack, verts, mark(m, 0), order2;
  int mstamp= 0;
  std::vector<std::array<int, 3>> res;
  res.reserve(faces.size());
  for(int fid= 0; fid < (int)faces.size(); ++fid) {
   if(!faces[fid].alive || used[fid]) continue;
   const int sa= faces[fid].v[0], sb= faces[fid].v[1], sc= faces[fid].v[2];
   used[fid]= 1;
   stack.clear(), stack.push_back(fid);
   verts.clear();
   ++mstamp;
   while(!stack.empty()) {
    const int id= stack.back();
    stack.pop_back();
    for(int e= 0; e < 3; ++e) {
     const int vv= faces[id].v[e];
     if(mark[vv] != mstamp) mark[vv]= mstamp, verts.push_back(vv);
    }
    for(int e= 0; e < 3; ++e) {
     const u64 gh= faces[id].nb[e];
     const int nid= handle_id(gh), ngen= handle_gen(gh);
     if(nid < 0 || nid >= (int)faces.size() || !faces[nid].alive || faces[nid].gen != ngen || used[nid]) continue;
     const Face& nf= faces[nid];
     if(orient(narrow, pts[sa], pts[sb], pts[sc], pts[nf.v[0]]) == 0 && orient(narrow, pts[sa], pts[sb], pts[sc], pts[nf.v[1]]) == 0 &&
        orient(narrow, pts[sa], pts[sb], pts[sc], pts[nf.v[2]]) == 0) {
      used[nid]= 1;
      stack.push_back(nid);
     }
    }
   }
   const W ux= W(pts[sb].x) - pts[sa].x, uy= W(pts[sb].y) - pts[sa].y, uz= W(pts[sb].z) - pts[sa].z;
   const W vx= W(pts[sc].x) - pts[sa].x, vy= W(pts[sc].y) - pts[sa].y, vz= W(pts[sc].z) - pts[sa].z;
   const W nx= uy * vz - uz * vy, ny= uz * vx - ux * vz, nz= ux * vy - uy * vx;
   auto absW= [](W x) { return x < 0 ? -x : x; };
   int axis;
   if(absW(nx) >= absW(ny) && absW(nx) >= absW(nz)) axis= 0;
   else if(absW(ny) >= absW(nz)) axis= 1;
   else axis= 2;
   const W sign= axis == 0 ? nx : axis == 1 ? ny : nz;
   auto proj= [&](int v) -> std::pair<K, K> {
    if(axis == 0) return {pts[v].y, pts[v].z};
    if(axis == 1) return {pts[v].z, pts[v].x};
    return {pts[v].x, pts[v].y};
   };
   order2= verts;
   std::sort(order2.begin(), order2.end(), [&](int a, int b) {
    const auto pa= proj(a), pb= proj(b);
    if(pa != pb) return pa < pb;
    return a < b;
   });
   auto cr= [&](int o, int a, int b) -> W {
    const auto po= proj(o), pa= proj(a), pb= proj(b);
    const W val= (W(pa.first) - po.first) * (W(pb.second) - po.second) - (W(pa.second) - po.second) * (W(pb.first) - po.first);
    return sign > 0 ? val : -val;
   };
   std::vector<int> h(2 * order2.size());
   int hk= 0;
   for(const int id : order2) {
    while(hk >= 2 && cr(h[hk - 2], h[hk - 1], id) <= 0) --hk;
    h[hk++]= id;
   }
   for(int t= (int)order2.size() - 2, lim= hk + 1; t >= 0; --t) {
    const int id= order2[t];
    while(hk >= lim && cr(h[hk - 2], h[hk - 1], id) <= 0) --hk;
    h[hk++]= id;
   }
   h.resize(hk - 1);
   if(h.size() < 3) continue;
   for(size_t t= 1; t + 1 < h.size(); ++t) res.push_back({orig[h[0]], orig[h[t]], orig[h[t + 1]]});
  }
  return res;
 }
};
}
template <class K> std::vector<std::array<int, 3>> convex_hull_3d(const std::vector<Point3D<K>>& ps) {
 static_assert(std::is_integral_v<K> && std::is_signed_v<K>, "convex_hull_3d は符号付き整数の座標だけを受ける");
 return convex_hull_3d_internal::Builder<K>(ps).run();
}
// 凸包の体積の 6 倍。面が外向きの閉じた曲面なら、面ごとの原点との向きの和 a . (b x c) になる。
template <class K> wide_t<K> convex_hull_3d_volume6(const std::vector<Point3D<K>>& ps, const std::vector<std::array<int, 3>>& faces) {
 static_assert(std::is_integral_v<K> && std::is_signed_v<K>, "convex_hull_3d_volume6 は符号付き整数の座標だけを受ける");
 using W= wide_t<K>;
 W sum= 0;
 for(const auto& f : faces) {
  const Point3D<K>& a= ps[f[0]];
  const Point3D<K>& b= ps[f[1]];
  const Point3D<K>& c= ps[f[2]];
  sum+= W(a.x) * (W(b.y) * c.z - W(b.z) * c.y) - W(a.y) * (W(b.x) * c.z - W(b.z) * c.x) + W(a.z) * (W(b.x) * c.y - W(b.y) * c.x);
 }
 return sum;
}
// 凸包の表面積 (long double)。
template <class K> long double convex_hull_3d_surface_area(const std::vector<Point3D<K>>& ps, const std::vector<std::array<int, 3>>& faces) {
 static_assert(std::is_integral_v<K> && std::is_signed_v<K>, "convex_hull_3d_surface_area は符号付き整数の座標だけを受ける");
 using W= wide_t<K>;
 long double sum= 0;
 for(const auto& f : faces) {
  const Point3D<K>& a= ps[f[0]];
  const Point3D<K>& b= ps[f[1]];
  const Point3D<K>& c= ps[f[2]];
  const W ux= W(b.x) - a.x, uy= W(b.y) - a.y, uz= W(b.z) - a.z;
  const W vx= W(c.x) - a.x, vy= W(c.y) - a.y, vz= W(c.z) - a.z;
  const W nx= uy * vz - uz * vy, ny= uz * vx - ux * vz, nz= ux * vy - uy * vx;
  const long double x= (long double)nx, y= (long double)ny, z= (long double)nz;
  sum+= std::sqrt(x * x + y * y + z * z) / 2;
 }
 return sum;
}
