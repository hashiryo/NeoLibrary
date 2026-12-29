#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
// 2 次元の Fenwick 木。h 行 w 列の格子の 1 点の加算と、長方形の和を O(log h log w) で行う。
//   Fenwick2D<W> fw(h, w);           // 全部 W()
//   Fenwick2D<W> fw(h, w, a);        // a は行を連ねた h w 個の列。O(h w)
//   fw.add(i, j, x);                 // (i, j) に x を足す
//   fw.sum(top, left, bottom, right) // [top, bottom) × [left, right) の和
//   fw.sum(bottom, right)            // [0, bottom) × [0, right) の和
//   fw.get(i, j)、fw.set(i, j, x)
// W は既定の構築 (0)、+=、-= を持つ可換な群の型 (整数、ZMod、いくつかの和を組にした型など)。
//
// 区間 [l, r) の和は、r から下の bit を落としながら足し、l から落としながら引く。2 つが同じ番号になった所から先は打ち消し合うので
// 見ない。長方形が小さいほど触る節が減る。格子を全部持つので、点が少ないときは PointAddRectangleSum か PointSegmentTree2D を使う。
template <class W> class Fenwick2D {
 int h_= 0, w_= 0;
 std::vector<W> d_;  // 節 (i, j) (1 始まり) を (i - 1) w + (j - 1) に置く
 const W* row(int i) const { return d_.data() + std::size_t(i) * w_; }
 static W range(const W* p, int l, int r) {
  W s{};
  for(; r > l; r&= r - 1) s+= p[r - 1];
  for(; l > r; l&= l - 1) s-= p[l - 1];
  return s;
 }
public:
 Fenwick2D()= default;
 Fenwick2D(int h, int w): h_(h), w_(w), d_(std::size_t(h) * w) {}
 Fenwick2D(int h, int w, std::vector<W> a): h_(h), w_(w), d_(std::move(a)) {
  assert(d_.size() == std::size_t(h) * w);
  for(int i= 1; i <= h; ++i) {
   W* const p= d_.data() + std::size_t(i - 1) * w;
   for(int j= 1; j <= w; ++j)
    if(const int k= j + (j & -j); k <= w) p[k - 1]+= p[j - 1];
  }
  for(int i= 1; i <= h; ++i)
   if(const int k= i + (i & -i); k <= h) {
    const W* const p= row(i - 1);
    W* const q= d_.data() + std::size_t(k - 1) * w;
    for(int j= 0; j < w; ++j) q[j]+= p[j];
   }
 }
 int height() const { return h_; }
 int width() const { return w_; }
 void add(int i, int j, const W& x) {
  assert(0 <= i && i < h_ && 0 <= j && j < w_);
  for(++i; i <= h_; i+= i & -i) {
   W* const p= d_.data() + std::size_t(i - 1) * w_;
   for(int k= j + 1; k <= w_; k+= k & -k) p[k - 1]+= x;
  }
 }
 W sum(int top, int left, int bottom, int right) const {
  assert(0 <= top && top <= bottom && bottom <= h_ && 0 <= left && left <= right && right <= w_);
  W s{};
  for(; bottom > top; bottom&= bottom - 1) s+= range(row(bottom - 1), left, right);
  for(; top > bottom; top&= top - 1) s-= range(row(top - 1), left, right);
  return s;
 }
 W sum(int bottom, int right) const { return sum(0, 0, bottom, right); }
 W get(int i, int j) const { return sum(i, j, i + 1, j + 1); }
 void set(int i, int j, W x) { x-= get(i, j), add(i, j, x); }
};
