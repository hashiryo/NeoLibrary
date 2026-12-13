#pragma once
#include <algorithm>
#include <bit>
#include <cstdio>
#include <cassert>
#include <limits>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/monoid/AddChminChmaxHistory.hpp"
#include "neo/base/ds/range/SegmentTree.hpp"
// 区間加算、区間 chmin、区間 chmax と、区間の和、最大、最小、区間の歴史最大を取る Segment Tree Beats。
// monoid::AddChminChmaxHistory<V> の速い木で、V は 64 bit 以下の符号付き整数。値は絶対値 2^61 未満で使う。
// SegmentTree に渡すと、この操作に特化した Beats になる (procon-judge の luogu-P6242 と P4314)。
// 歴史最大は、値を書き換える apply のたびに各位置の値を max で重ねたもの。はじめの値も含む。
// 節は最大と 2 番目の最大、最小と 2 番目の最小、和、歴史最大、最大と最小の個数を持ち、作用はまだ配っていない
// 最大側 (最も大きい値の要素) と最小側 (最も小さい値の要素) と真ん中の 3 組に分けて持つ。chmin は最大側だけを、
// chmax は最小側だけを動かせば済む節で止める。配るときは子の値を親の 3 組の値と比べて、どの組の履歴を重ねるかを決める。
// 作用は 1 回に 1 つ (add、chmin、chmax のどれか) を渡す。合成した作用は履歴の意味が変わるので受けない。
namespace segtree_achh_internal {
using i64= long long;
template <class V> class Beats {
 using M= monoid::AddChminChmaxHistory<V>;
 using T= typename M::T;
 using E= typename M::E;
 static constexpr i64 NEG= std::numeric_limits<i64>::lowest() / 4, POS= std::numeric_limits<i64>::max() / 4;
 struct Node {
  i64 sum, mx, mx2, mn, mn2;
  i64 hmax;                    // クエリで返す歴史最大 (絶対)
  i64 vM0, hM, vm0, hm;        // 作用の生存期間の、最大側と最小側の始まりの値と歴史最大
  i64 add, hadd;               // 真ん中への加算の累計と、その途中の最大
  int mxc, mnc;
  bool tg;
 };
 int n= 0, lg= 0, sz= 1;
 segment_tree_internal::Vec<Node> t;
 static Node leaf(i64 x) { return {x, x, NEG, x, POS, x, x, x, x, x, 0, 0, 1, 1, false}; }
 static Node null_node() { return {0, NEG, NEG, POS, POS, NEG, NEG, NEG, POS, POS, 0, 0, 0, 0, false}; }
 // 作用の生存期間を、今の値から始める。
 void start_tag(int k) {
  Node& X= t[k];
  X.tg= true, X.vM0= X.hM= X.mx, X.vm0= X.hm= X.mn, X.add= 0, X.hadd= 0;
 }
 void pull(int k) {
  const Node &L= t[k << 1], &R= t[k << 1 | 1];
  Node& X= t[k];
  X.sum= L.sum + R.sum;
  if(L.mx > R.mx) X.mx= L.mx, X.mxc= L.mxc, X.mx2= std::max(L.mx2, R.mx);
  else if(L.mx < R.mx) X.mx= R.mx, X.mxc= R.mxc, X.mx2= std::max(L.mx, R.mx2);
  else X.mx= L.mx, X.mxc= L.mxc + R.mxc, X.mx2= std::max(L.mx2, R.mx2);
  if(L.mn < R.mn) X.mn= L.mn, X.mnc= L.mnc, X.mn2= std::min(L.mn2, R.mn);
  else if(L.mn > R.mn) X.mn= R.mn, X.mnc= R.mnc, X.mn2= std::min(L.mn, R.mn2);
  else X.mn= L.mn, X.mnc= L.mnc + R.mnc, X.mn2= std::min(L.mn2, R.mn2);
  X.hmax= std::max(L.hmax, R.hmax), X.tg= false;
 }
 T val(int k) const { return t[k].mxc ? T{t[k].sum, V(t[k].mx), V(t[k].mn), V(t[k].hmax)} : M::ti(); }
 void apply_add(int k, int len, i64 x) {
  Node& X= t[k];
  if(!X.mxc) return;
  if(!X.tg) start_tag(k);
  X.sum+= x * len, X.mx+= x, X.mn+= x;
  if(X.mx2 != NEG) X.mx2+= x;
  if(X.mn2 != POS) X.mn2+= x;
  X.hmax= std::max(X.hmax, X.mx), X.hM= std::max(X.hM, X.mx), X.hm= std::max(X.hm, X.mn);
  X.add+= x, X.hadd= std::max(X.hadd, X.add);
 }
 // 最大側 (値が 1 種類なら全体) を x にする。X.mx2 < x < X.mx のときだけ呼ぶ。
 void apply_chmin(int k, i64 x) {
  Node& X= t[k];
  if(!X.tg) start_tag(k);
  const bool all= X.mx2 == NEG;
  X.sum-= (X.mx - x) * X.mxc;
  if(all) X.mn= x;
  else if(X.mn2 == X.mx) X.mn2= x;  // 値が 2 種類のとき、2 番目の最小は最大と同じ値
  X.mx= x;
  X.hmax= std::max(X.hmax, x), X.hM= std::max(X.hM, x);
  if(all) X.hm= std::max(X.hm, x);
 }
 // 最小側 (値が 1 種類なら全体) を x にする。X.mn < x < X.mn2 のときだけ呼ぶ。
 void apply_chmax(int k, i64 x) {
  Node& X= t[k];
  if(!X.tg) start_tag(k);
  const bool all= X.mn2 == POS;
  X.sum+= (x - X.mn) * X.mnc;
  if(all) X.mx= x, X.hmax= std::max(X.hmax, x), X.hM= std::max(X.hM, x);
  else if(X.mx2 == X.mn) X.mx2= x;  // 値が 2 種類のとき、2 番目の最大は最小と同じ値
  X.mn= x, X.hm= std::max(X.hm, x);
 }
 // 親の作用を子 1 つに配る。子の値が親の作用の始まりの最大側 (vM0) なら最大側の履歴を、
 // 最小側 (vm0) なら最小側の履歴を、どちらでもなければ真ん中の加算を重ねる。
 void push_child(int c, int len, i64 pmx, i64 pmn, i64 vM0, i64 vm0, i64 hM, i64 hm, i64 A, i64 H) {
  Node& C= t[c];
  if(!C.mxc) return;
  const i64 cmx= C.mx, cmn= C.mn;
  if(!C.tg) start_tag(c);
  if(cmx == cmn) {
   // 子の値は 1 種類。その値の組の履歴を重ね、両方の履歴を同じにする。
   C.sum+= ((cmx == vM0 ? pmx : cmx == vm0 ? pmn : cmx + A) - cmx) * C.mxc;
   if(cmx == vM0) C.mx= C.mn= pmx, C.hmax= std::max(C.hmax, hM), C.hM= std::max(C.hM, hM), C.hm= std::max(C.hm, hM);
   else if(cmx == vm0) C.mx= C.mn= pmn, C.hmax= std::max(C.hmax, hm), C.hM= std::max(C.hM, hm), C.hm= std::max(C.hm, hm);
   else C.mx= C.mn= cmx + A, C.hmax= std::max(C.hmax, cmx + H), C.hM= std::max(C.hM, cmx + H), C.hm= std::max(C.hm, cmx + H);
   return;
  }
  const bool in_M= cmx == vM0, in_m= cmn == vm0, two= C.mx2 == cmn;
  const i64 nmx= in_M ? pmx : cmx + A, nmn= in_m ? pmn : cmn + A;
  const i64 nmx2= two ? nmn : C.mx2 + A, nmn2= two ? nmx : C.mn2 + A;
  C.sum+= (nmx - cmx) * C.mxc + (nmn - cmn) * C.mnc + A * (len - C.mxc - C.mnc);
  C.mx= nmx, C.mx2= nmx2, C.mn= nmn, C.mn2= nmn2;
  C.hmax= std::max(C.hmax, in_M ? hM : cmx + H);
  C.hM= std::max(C.hM, in_M ? hM : cmx + H);
  C.hm= std::max(C.hm, in_m ? hm : cmn + H);
  C.hadd= std::max(C.hadd, C.add + H), C.add+= A;
 }
 void push(int k, int len) {
  Node& X= t[k];
  if(!X.tg) return;
  const i64 pmx= X.mx, pmn= X.mn, vM0= X.vM0, vm0= X.vm0, hM= X.hM, hm= X.hm, A= X.add, H= X.hadd;
  push_child(k << 1, len >> 1, pmx, pmn, vM0, vm0, hM, hm, A, H);
  push_child(k << 1 | 1, len >> 1, pmx, pmn, vM0, vm0, hM, hm, A, H);
  X.tg= false;
 }
 void push_path(int p) {
  for(int j= lg; j >= 1; --j) push(p >> j, 1 << j);
 }
 void chmin_rec(int k, int nl, int nr, int l, int r, i64 x) {
  if(r <= nl || nr <= l || t[k].mx <= x) return;
  if(l <= nl && nr <= r && t[k].mx2 < x) return apply_chmin(k, x);
  push(k, nr - nl);
  const int m= (nl + nr) >> 1;
  chmin_rec(k << 1, nl, m, l, r, x), chmin_rec(k << 1 | 1, m, nr, l, r, x);
  pull(k);
 }
 void chmax_rec(int k, int nl, int nr, int l, int r, i64 x) {
  if(r <= nl || nr <= l || t[k].mn >= x) return;
  if(l <= nl && nr <= r && t[k].mn2 > x) return apply_chmax(k, x);
  push(k, nr - nl);
  const int m= (nl + nr) >> 1;
  chmax_rec(k << 1, nl, m, l, r, x), chmax_rec(k << 1 | 1, m, nr, l, r, x);
  pull(k);
 }
 void add_rec(int k, int nl, int nr, int l, int r, i64 x) {
  if(r <= nl || nr <= l) return;
  if(l <= nl && nr <= r) return apply_add(k, nr - nl, x);
  push(k, nr - nl);
  const int m= (nl + nr) >> 1;
  add_rec(k << 1, nl, m, l, r, x), add_rec(k << 1 | 1, m, nr, l, r, x);
  pull(k);
 }
 T prod_rec(int k, int nl, int nr, int l, int r) {
  if(r <= nl || nr <= l || !t[k].mxc) return M::ti();
  if(l <= nl && nr <= r) return val(k);
  push(k, nr - nl);
  const int m= (nl + nr) >> 1;
  if(r <= m) return prod_rec(k << 1, nl, m, l, r);
  if(m <= l) return prod_rec(k << 1 | 1, m, nr, l, r);
  return M::op(prod_rec(k << 1, nl, m, l, r), prod_rec(k << 1 | 1, m, nr, l, r));
 }
 template <class F> void build(const F& init) {
  sz= std::bit_ceil(unsigned(std::max(n, 1))), lg= std::countr_zero(unsigned(sz));
  t.assign(2 * sz, null_node());
  for(int i= 0; i < n; ++i) t[sz + i]= leaf(i64(T(init(i)).sum));
  for(int k= sz - 1; k >= 1; --k) pull(k);
 }
public:
 Beats()= default;
 explicit Beats(int n): n(n) {
  build([](int) { return T(V(0)); });
 }
 Beats(int n, T x): n(n) {
  build([&](int) { return x; });
 }
 Beats(const std::vector<T>& a): n(a.size()) {
  build([&](int i) { return a[i]; });
 }
 template <class F, std::enable_if_t<std::is_invocable_r_v<T, const F&, int>, int> = 0> Beats(int n, const F& init): n(n) { build(init); }
 int size() const { return n; }
 T get(int i) {
  const int p= sz + i;
  push_path(p);
  return val(p);
 }
 T operator[](int i) { return get(i); }
 T prod(int l, int r) { return l < r ? prod_rec(1, 0, sz, l, r) : M::ti(); }
 T all_prod() const { return n ? val(1) : M::ti(); }
 void debug_dump(int k, int nl, int nr, int d) const {
  const Node& X= t[k];
  for(int i=0;i<d;++i) printf("  ");
  printf("[%d,%d) sum %lld mx %lld mx2 %lld mxc %d mn %lld mn2 %lld mnc %d hmax %lld", nl, nr, X.sum, X.mx, X.mx2, X.mxc, X.mn, X.mn2, X.mnc, X.hmax);
  if(X.tg) printf(" tag vM0 %lld hM %lld vm0 %lld hm %lld add %lld hadd %lld tg", X.vM0, X.hM, X.vm0, X.hm, X.add, X.hadd);
  printf("\n");
  if(nr - nl == 1) return;
  const int m= (nl + nr) >> 1;
  debug_dump(k << 1, nl, m, d + 1), debug_dump(k << 1 | 1, m, nr, d + 1);
 }
 void debug_dump() const { debug_dump(1, 0, sz, 0); }
 bool debug_valid(int k, int nl, int nr) const {
  const Node& X= t[k];
  if(nr - nl == 1) {
   if(nl >= n) return !X.mxc;
   return X.mxc == 1 && X.mnc == 1 && X.mx == X.mn && X.sum == X.mx && X.mx2 == NEG && X.mn2 == POS && X.hmax >= X.mx;
  }
  if(X.tg) return true;  // 作用を配っていない間は子が古い
  const Node &L= t[k << 1], &R= t[k << 1 | 1];
  i64 mx= std::max(L.mx, R.mx), mn= std::min(L.mn, R.mn);
  int mxc= (L.mx == mx ? L.mxc : 0) + (R.mx == mx ? R.mxc : 0);
  int mnc= (L.mn == mn ? L.mnc : 0) + (R.mn == mn ? R.mnc : 0);
  i64 mx2= std::max(L.mx == mx ? L.mx2 : L.mx, R.mx == mx ? R.mx2 : R.mx);
  i64 mn2= std::min(L.mn == mn ? L.mn2 : L.mn, R.mn == mn ? R.mn2 : R.mn);
  if(X.mx != mx || X.mxc != mxc || X.mx2 != mx2 || X.mn != mn || X.mnc != mnc || X.mn2 != mn2 || X.sum != L.sum + R.sum || X.hmax != std::max(L.hmax, R.hmax)) {
   printf("invalid node [%d,%d): mx %lld/%lld mx2 %lld/%lld mxc %d/%d mn %lld/%lld mn2 %lld/%lld mnc %d/%d sum %lld/%lld hmax %lld/%lld\n",
          nl, nr, X.mx, mx, X.mx2, mx2, X.mxc, mxc, X.mn, mn, X.mn2, mn2, X.mnc, mnc, X.sum, L.sum + R.sum, X.hmax, std::max(L.hmax, R.hmax));
   return false;
  }
  return debug_valid(k << 1, nl, (nl + nr) >> 1) && debug_valid(k << 1 | 1, (nl + nr) >> 1, nr);
 }
 bool debug_valid() const { return debug_valid(1, 0, sz); }
 // a[l..r) に作用 f (add、chmin、chmax のどれか 1 つ) を当てる。
 void apply(int l, int r, const E& f) {
  if(l >= r) return;
  if(f.lb != std::numeric_limits<V>::lowest()) chmax_rec(1, 0, sz, l, r, i64(f.lb));
  if(f.ub != std::numeric_limits<V>::max()) chmin_rec(1, 0, sz, l, r, i64(f.ub));
  if(f.add) add_rec(1, 0, sz, l, r, i64(f.add));
 }
};
}  // namespace segtree_achh_internal
template <class V> class SegmentTree<monoid::AddChminChmaxHistory<V>>: public segtree_achh_internal::Beats<V> {
public:
 using segtree_achh_internal::Beats<V>::Beats;
};
// 実装の名前。構造体 monoid::AddChminChmaxHistory<V> の速い木を、SegmentTree を通さずに名指しで使う。
template <class V> using ChminChmaxAddHistoryTree= segtree_achh_internal::Beats<V>;
