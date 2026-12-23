#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/ds/range/SegmentTree.hpp"
// 永続遅延セグメント木。構造体 M でモノイドと作用を渡す (SegmentTree と同じ決まり)。
//   using T、static T ti()、static T op(T a, T b)
//   using E、static void mp(T& v, E x) か mp(T& v, E x, int len)、static void cp(E& pre, E suf)
// apply(l, r, x) と copy_range(l, r, src) が新しい版を返す。版の写しは根への辺 1 本 (O(1))。prod / get はその版の値を読む。
// copy_range は、src の [l, r) をこの版の [l, r) に写す。Library Checker の persistent_range_affine_range_sum
// (範囲コピーつき) を解くために要る。
// 遅延は節ではなく、親から子への辺に持つ (節は子ごとに作用を持つ。版は根への辺を持つ)。下りるときは辺の作用を合成して
// 渡すだけで節を写さないので、apply と copy_range が増やすのは範囲の端を通る道の節だけで、1 回 2 log n 個までになる。
// 節の値は、自分の子への辺の作用を当てた値の積で、自分への辺の作用は当てていない。
// 節は型ごとに 1 本の置き場に取り、0 番を空の節 (子が自分、値は ti()、作用なし) にする。pool_empty() が真を返したら、
// 生きている版を渡して gc を呼ぶ。
namespace persistent_lazy_segment_tree_internal {
template <class M> struct Node {
 int c[2];             // 子
 typename M::E lz[2];  // 子への辺の作用 (has の bit が立つときだけ意味がある)
 typename M::T v;      // 子への辺の作用を当てた子の値の積
 unsigned char has;    // bit k が立つと、子 k への辺に作用がある
};
}
template <class M> class PersistentLazySegmentTree {
 static_assert(Monoid<M>, "M にはモノイド (T, ti, op) が要る");
 static_assert(Action<M>, "M には作用 (T, E, mp, cp) が要る");
 static_assert(!std::is_invocable_r_v<bool, decltype(M::mp), typename M::T&, const typename M::E&, int> && !std::is_invocable_r_v<bool, decltype(M::mp), typename M::T&, const typename M::E&>, "永続 lazy は Beats の作用 (bool を返す mp) に未対応");
 using T= typename M::T;
 using E= typename M::E;
 using Node= persistent_lazy_segment_tree_internal::Node<M>;
 using Pool= std::vector<Node, segment_tree_internal::Alloc<Node>>;
 // 節への辺。has なら、節の下の値に x を当てる。
 struct Edge {
  int p;
  E x;
  bool has;
 };
 static inline Pool pool_= [] {
  Pool p;
  p.push_back(Node{{0, 0}, {E{}, E{}}, M::ti(), 0});
  return p;
 }();
 static inline std::size_t gc_at_= std::size_t(1) << 22;
 int n_= 0, sz_= 1, root_= 0;
 bool has_= false;  // 根への辺の作用
 E lz_{};
 static int new_node(const Node& x) {
  const int i= pool_.size();
  pool_.push_back(x);
  return i;
 }
 // mp の 2 つの形をそろえる。Beats の bool を返す形は受けない (static_assert)。
 static void map(T& v, const E& x, int len) { apply_action<M>(v, x, len); }
 // 辺 e の下の値 (節の下の長さ len)。
 static T value(const Edge& e, int len) {
  T v= pool_[e.p].v;
  if(e.has) map(v, e.x, len);
  return v;
 }
 // 辺 e の上に作用 x を重ねる。
 static void over(Edge& e, const E& x) {
  if(e.has) M::cp(e.x, x);
  else e.x= x, e.has= true;
 }
 // e の下の節の子 k への辺に、e の作用を重ねたもの。
 static Edge child(const Edge& e, int k) {
  const Node& n= pool_[e.p];
  Edge c{n.c[k], n.lz[k], bool(n.has >> k & 1)};
  if(e.has) over(c, e.x);
  return c;
 }
 // 子への辺 a、b を持つ節への、作用の無い辺を作る。a と b の下の長さは la と lb。
 static Edge join(const Edge& a, const Edge& b, int la, int lb) {
  const Node x{{a.p, b.p}, {a.x, b.x}, M::op(value(a, la), value(b, lb)), static_cast<unsigned char>(a.has | b.has << 1)};
  return {new_node(x), E{}, false};
 }
 static int build_rec(int l, int r, const std::vector<T>& a, int n) {
  if(r - l == 1) return new_node(Node{{0, 0}, {E{}, E{}}, l < n ? a[l] : M::ti(), 0});
  const int m= (l + r) >> 1;
  const int lc= build_rec(l, m, a, n), rc= build_rec(m, r, a, n);
  return new_node(Node{{lc, rc}, {E{}, E{}}, M::op(pool_[lc].v, pool_[rc].v), 0});
 }
 static Edge apply_rec(Edge e, int nl, int nr, int ql, int qr, const E& x) {
  if(ql <= nl && nr <= qr) {
   over(e, x);
   return e;
  }
  const int m= (nl + nr) >> 1;
  Edge a= child(e, 0), b= child(e, 1);
  if(ql < m) a= apply_rec(a, nl, m, ql, qr, x);
  if(m < qr) b= apply_rec(b, m, nr, ql, qr, x);
  return join(a, b, m - nl, nr - m);
 }
 static Edge copy_rec(const Edge& t, const Edge& s, int nl, int nr, int ql, int qr) {
  if(ql <= nl && nr <= qr) return s;
  if(t.p == s.p && !t.has && !s.has) return t;  // 同じ部分木なら写すものが無い
  const int m= (nl + nr) >> 1;
  Edge a= child(t, 0), b= child(t, 1);
  if(ql < m) a= copy_rec(a, child(s, 0), nl, m, ql, qr);
  if(m < qr) b= copy_rec(b, child(s, 1), m, nr, ql, qr);
  return join(a, b, m - nl, nr - m);
 }
 static T prod_rec(const Edge& e, int nl, int nr, int ql, int qr) {
  if(ql <= nl && nr <= qr) return value(e, nr - nl);
  const int m= (nl + nr) >> 1;
  if(qr <= m) return prod_rec(child(e, 0), nl, m, ql, qr);
  if(m <= ql) return prod_rec(child(e, 1), m, nr, ql, qr);
  return M::op(prod_rec(child(e, 0), nl, m, ql, qr), prod_rec(child(e, 1), m, nr, ql, qr));
 }
 static void gc_roots(const std::vector<int*>& roots) {
  const std::size_t before= pool_.size();
  std::vector<char> alive(before, 0);
  std::vector<int> st;
  for(int* r: roots) st.push_back(*r);
  while(!st.empty()) {
   const int c= st.back();
   st.pop_back();
   if(c == 0 || alive[c]) continue;
   alive[c]= 1;
   st.push_back(pool_[c].c[0]);
   st.push_back(pool_[c].c[1]);
  }
  std::vector<int> map(before, 0);
  int k= 1;
  for(std::size_t i= 1; i < before; ++i)
   if(alive[i]) map[i]= k++;
  for(std::size_t i= 1; i < before; ++i)
   if(alive[i]) {
    Node x= pool_[i];
    x.c[0]= map[x.c[0]], x.c[1]= map[x.c[1]];
    pool_[map[i]]= x;
   }
  pool_.erase(pool_.begin() + k, pool_.end());
  for(int* r: roots) *r= map[*r];
  const std::size_t live= k;
  gc_at_= std::max<std::size_t>(std::size_t(1) << 22, (2 * live > before ? 4 : 2) * live);
 }
 Edge top() const { return {root_, lz_, has_}; }
 PersistentLazySegmentTree with(const Edge& e) const {
  PersistentLazySegmentTree res= *this;
  res.root_= e.p, res.lz_= e.x, res.has_= e.has;
  return res;
 }
public:
 PersistentLazySegmentTree()= default;
 explicit PersistentLazySegmentTree(int n): n_(n), sz_(std::bit_ceil(unsigned(std::max(n, 1)))) {}
 explicit PersistentLazySegmentTree(const std::vector<T>& a): n_(a.size()), sz_(std::bit_ceil(unsigned(std::max<std::size_t>(a.size(), 1)))) {
  if(n_) root_= build_rec(0, sz_, a, n_);
 }
 int size() const { return n_; }
 T get(int i) const {
  Edge e= top();
  for(int l= 0, r= sz_; r - l > 1;) {
   const int m= (l + r) >> 1;
   if(i < m) e= child(e, 0), r= m;
   else e= child(e, 1), l= m;
  }
  return value(e, 1);
 }
 T prod(int l, int r) const { return l < r ? prod_rec(top(), 0, sz_, l, r) : M::ti(); }
 T all_prod() const { return value(top(), sz_); }
 PersistentLazySegmentTree apply(int l, int r, E x) const { return l < r ? with(apply_rec(top(), 0, sz_, l, r, x)) : *this; }
 PersistentLazySegmentTree copy_range(int l, int r, const PersistentLazySegmentTree& src) const {
  assert(sz_ == src.sz_);
  return l < r ? with(copy_rec(top(), src.top(), 0, sz_, l, r)) : *this;
 }
 static void reserve(std::size_t n) {
  if(pool_.capacity() < n + 1) pool_.reserve(std::max(n + 1, 2 * pool_.capacity()));
 }
 static bool pool_empty() { return pool_.size() >= gc_at_; }
 static void gc(std::vector<PersistentLazySegmentTree>& vs) {
  std::vector<int*> roots;
  roots.reserve(vs.size());
  for(auto& v: vs) roots.push_back(&v.root_);
  gc_roots(roots);
 }
 template <class... Ps> static void gc(PersistentLazySegmentTree& v, Ps&... vs) {
  std::vector<int*> roots{&v.root_, &vs.root_...};
  gc_roots(roots);
 }
};
