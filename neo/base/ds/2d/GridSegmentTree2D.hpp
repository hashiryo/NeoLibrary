#pragma once
// H 行 W 列の格子の全部のマスに値を置く、密な 2 次元セグメント木。M は可換なモノイド (using T、static T ti()、static T op(T, T))。
//   GridSegmentTree2D<M> t(h, w);       // 全部のマスが ti()
//   GridSegmentTree2D<M> t(h, w, f);    // マス (i, j) の値が f(i, j)
//   GridSegmentTree2D<M> t(a);          // マス (i, j) の値が a[i][j]
//   t.set(i, j, x);  t.mul(i, j, x);  t.get(i, j);
//   t.prod(u, l, d, r);             // 行 [u, d)、列 [l, r) の長方形の積
//   t.all_prod();                   // 全体の積
// 行のセグメント木の節ごとに、列のセグメント木を 1 本の配列で持つ (値は 4 H W 個)。長方形の列を覆う節の番号は、どの行の節でも
// 同じなので、行と列を覆う節の番号を先に集めて、2 重のループで畳む。1 点の更新は、行の節を上がりながら、列の木の道を作り直す。
// 構築 O(HW)、更新と積は O(log H log W)。点を先に決めて圧縮する形は PointSegmentTree2D (PointSegmentTree2D.hpp)。
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

template <class M> class GridSegmentTree2D {
 using T= typename M::T;
 int h, w;
 std::vector<T> d;  // 行の節 r と列の節 c の値が d[r * 2w + c]。葉は r = i + h、c = j + w
 T* row(int r) { return d.data() + std::size_t(r) * 2 * w; }
 const T* row(int r) const { return d.data() + std::size_t(r) * 2 * w; }
 // 大きさ n の木で [l, r) を覆う節の番号を a に並べ、その数を返す。
 static int cover(int n, int l, int r, int* a) {
  int k= 0;
  for(l+= n, r+= n; l < r; l>>= 1, r>>= 1) {
   if(l & 1) a[k++]= l++;
   if(r & 1) a[k++]= --r;
  }
  return k;
 }

public:
 explicit GridSegmentTree2D(int h= 0, int w= 0): h(h), w(w), d(std::size_t(h) * w * 4, M::ti()) {}
 template <class F, std::enable_if_t<std::is_invocable_r_v<T, const F&, int, int>, int> = 0> GridSegmentTree2D(int h, int w, const F& f): GridSegmentTree2D(h, w) {
  if(d.empty()) return;
  for(int i= 0; i < h; ++i) {
   T* a= row(i + h);
   for(int j= 0; j < w; ++j) a[j + w]= f(i, j);
   for(int k= w; --k > 0;) a[k]= M::op(a[2 * k], a[2 * k + 1]);
  }
  for(int r= h; --r > 0;) {
   T* a= row(r);
   const T *x= row(2 * r), *y= row(2 * r + 1);
   for(int k= 1; k < 2 * w; ++k) a[k]= M::op(x[k], y[k]);
  }
 }
 explicit GridSegmentTree2D(const std::vector<std::vector<T>>& a): GridSegmentTree2D(int(a.size()), a.empty() ? 0 : int(a[0].size()), [&](int i, int j) { return a[i][j]; }) {}
 int height() const { return h; }
 int width() const { return w; }
 T get(int i, int j) const { return row(i + h)[j + w]; }
 void set(int i, int j, T x) {
  assert(0 <= i && i < h && 0 <= j && j < w);
  T* a= row(i+= h);
  a[j+= w]= std::move(x);
  for(int k= j >> 1; k; k>>= 1) a[k]= M::op(a[2 * k], a[2 * k + 1]);
  while(i>>= 1) {
   T* b= row(i);
   const T *p= row(2 * i), *q= row(2 * i + 1);
   for(int k= j; k; k>>= 1) b[k]= M::op(p[k], q[k]);
  }
 }
 void mul(int i, int j, T x) { set(i, j, M::op(get(i, j), std::move(x))); }
 // 行 [u, d)、列 [l, r) の長方形の積。空なら ti()。
 T prod(int u, int l, int d, int r) const {
  assert(0 <= u && u <= h && 0 <= d && d <= h && 0 <= l && l <= w && 0 <= r && r <= w);
  int a[64], b[64];
  const int n= cover(h, u, d, a), m= cover(w, l, r, b);
  T s= M::ti();
  for(int i= 0; i < n; ++i) {
   const T* p= row(a[i]);
   for(int j= 0; j < m; ++j) s= M::op(s, p[b[j]]);
  }
  return s;
 }
 T all_prod() const { return d.empty() ? M::ti() : row(1)[1]; }
};
