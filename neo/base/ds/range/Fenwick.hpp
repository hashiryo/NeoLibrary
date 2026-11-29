#pragma once
#include <bit>
#include <cassert>
#include <vector>
// 1 点の更新と接頭辞の積を O(log n) で行う。M はセグメント木と同じモノイド
// (using T、static T ti()、static T op(T a, T b))。和にも最大にも使える。
// 逆元の要らないモノイド (最大、最小、gcd など) をそのまま渡せる。
template <class M> struct Fenwick {
 using T= typename M::T;
 int n;
 std::vector<T> dat;
 explicit Fenwick(int n= 0): n(n), dat(n, M::ti()) {}
 // 列 a から、各 i に a[i] を置いた状態を O(n) で作る。1 つずつ add すると O(n log n)。
 explicit Fenwick(const std::vector<T>& a): n(a.size()), dat(a) {
  for(int i= 1, e= n + 1, j; i < e; ++i)
   if((j= i + (i & -i)) < e) dat[j - 1]= M::op(dat[j - 1], dat[i - 1]);
 }
 // i 番目 (0 始まり) の値を、M::op で x と合わせる。
 void add(int i, const T& x) {
  for(++i; i <= n; i+= i & -i) dat[i - 1]= M::op(dat[i - 1], x);
 }
 // [0, r) の積。
 T prod(int r) const {
  T s= M::ti();
  for(; r > 0; r-= r & -r) s= M::op(s, dat[r - 1]);
  return s;
 }
 // check(prod(r)) が真になる最大の r (0 ≤ r ≤ n)。前提は SegmentTree の max_right と同じで、
 // check(M::ti()) が真、check(prod(r)) が r について単調なこと。木を上の bit から降りて O(log n)。
 template <class C> int max_right(const C& check) const {
  assert(check(M::ti()));
  T s= M::ti();
  int r= 0;
  for (int p= std::bit_floor(unsigned(n)); p; p>>= 1)
   if (r + p <= n) {
    T t= M::op(s, dat[r + p - 1]);
    if (check(t)) s= t, r+= p;
   }
  return r;
 }
};
