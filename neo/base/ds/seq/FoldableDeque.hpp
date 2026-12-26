#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <new>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
// 両端に足し、両端から消し、列の全体の積を返す両端キュー (両端のスライド窓の集約)。構造体 M は SegmentTree と同じモノイド
// (using T、static T ti()、static T op(T a, T b)) で、可換でなくてよい。
// 1 本の配列の [hd, tl) に列を持ち、境 md の前の [hd, md) には各位置から md までの積を、後ろの [md, tl) には md から各位置
// までの積を、値と並べて置く (2 本のスタックを向かい合わせに置いた形)。片方が空のときにそちらから消すと、境を列の真ん中へ
// 移して両方の積をその場で数え直す (2 本のスタックで半分を移す形と同じで、ならして O(1)。値を別の配列へ写さない)。
namespace foldable_deque_internal {
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
}  // namespace foldable_deque_internal
template <class M> class FoldableDeque {
 using T= typename M::T;
 struct Node {
  T x, s;
 };
 std::vector<Node, alloc_internal::Alloc<Node>> a;
 int hd= 0, md= 0, tl= 0;
 // 境を m に移し、前と後ろの積を数え直す。
 void rebuild(int m) {
  md= m;
  if(hd < md) {
   a[md - 1].s= a[md - 1].x;
   for(int i= md - 1; --i >= hd;) a[i].s= M::op(a[i].x, a[i + 1].s);
  }
  if(md < tl) {
   a[md].s= a[md].x;
   for(int i= md + 1; i < tl; ++i) a[i].s= M::op(a[i - 1].s, a[i].x);
  }
 }
 // 端に空きが無いとき。生きている要素が半分以下なら同じ配列の真ん中へ、そうでなければ倍の配列の真ん中へ移す。
 void recenter() {
  const int k= tl - hd, c= a.size(), nc= c && 2 * k <= c ? c : std::max(16, 2 * c), nh= (nc - k) / 2;
  if(nc == c) {
   if(nh < hd) std::move(a.begin() + hd, a.begin() + tl, a.begin() + nh);
   else std::move_backward(a.begin() + hd, a.begin() + tl, a.begin() + nh + k);
  } else {
   std::vector<Node, alloc_internal::Alloc<Node>> b(nc);
   std::move(a.begin() + hd, a.begin() + tl, b.begin() + nh);
   a.swap(b);
  }
  md+= nh - hd, tl+= nh - hd, hd= nh;
 }
public:
 FoldableDeque()= default;
 // 列が n 個までなら、どちらの端に足しても配列を伸ばさないよう、先に 2n 個ぶん取って列を真ん中に置く。伸ばすたびに倍の配列を
 // 初めて触って要素を写す分を、先に済ませる (Intel では、列が大きく伸びると swag の 1.2 倍かかっていたのが、これで下回った)。
 void reserve(int n) {
  const int k= tl - hd, c= 2 * std::max(n, k) + 16;
  if(int(a.size()) >= c) return;
  std::vector<Node, alloc_internal::Alloc<Node>> b(c);
  const int nh= (c - k) / 2;
  std::move(a.begin() + hd, a.begin() + tl, b.begin() + nh);
  a.swap(b);
  md+= nh - hd, tl+= nh - hd, hd= nh;
 }
 int size() const { return tl - hd; }
 bool empty() const { return hd == tl; }
 void clear() { hd= md= tl= int(a.size()) / 2; }
 // x は front() や back() や operator[] が返す、中の要素への参照でもよい。
 void push_front(const T& x) {
  if(hd == 0) {
   const T y= x;  // recenter で要素が動くので、先に写す
   return recenter(), push_front(y);
  }
  --hd;
  a[hd].x= x, a[hd].s= hd + 1 == md ? x : M::op(x, a[hd + 1].s);
 }
 void push_back(const T& x) {
  if(tl == int(a.size())) {
   const T y= x;
   return recenter(), push_back(y);
  }
  a[tl].x= x, a[tl].s= tl == md ? x : M::op(a[tl - 1].s, x);
  ++tl;
 }
 void pop_front() {
  assert(hd < tl);
  if(hd == md) rebuild(hd + (tl - hd + 1) / 2);
  ++hd;
 }
 void pop_back() {
  assert(hd < tl);
  if(md == tl) rebuild(hd + (tl - hd) / 2);
  --tl;
 }
 const T& front() const { return a[hd].x; }
 const T& back() const { return a[tl - 1].x; }
 const T& operator[](int i) const { return a[hd + i].x; }
 // op(先頭, ..., 末尾)。空なら ti()。
 T all_prod() const {
  if(hd == md) return md == tl ? M::ti() : a[tl - 1].s;
  return md == tl ? a[hd].s : M::op(a[hd].s, a[tl - 1].s);
 }
};
