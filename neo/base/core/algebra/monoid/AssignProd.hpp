#pragma once
// 区間代入と区間の積のモノイド monoid::AssignProd<M>。M は SegmentTree と同じモノイド (T、ti、op) で、
// 可換でなくてよい。作用は T の値の代入。
// 速い木は neo/base/ds/range/segtree/AssignProd.hpp にあり、このヘッダは読まない。
namespace monoid {
template <class M> struct AssignProd {
 using T= typename M::T;
 using E= T;
 static T ti() { return M::ti(); }
 static T op(const T& a, const T& b) { return M::op(a, b); }
 // 汎用の形で使うときの作用 (x を len 個並べた積を二分累乗で)。SegmentTree はこの構造体を受けると下の形に替わる。
 static void mp(T& v, const E& x, int len) {
  T r= M::ti(), b= x;
  for(; len; len>>= 1, b= M::op(b, b))
   if(len & 1) r= M::op(r, b);
  v= r;
 }
 static void cp(E& pre, const E& suf) { pre= suf; }
};
}
