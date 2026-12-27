#pragma once
// 自己調整 top tree (nandhagk の 337329 の形)。森の辺を切り貼りしながら、部分木への作用と部分木の積、
// 道への作用と道の積を O(log N) で扱う。道の splay (l, r) と rake の splay (h) を 1 つの節で持ち、
// len/sum が道、cap/sub が部分木 (rake の道も含む)。lzy は道へ、hzy は部分木へ。
// expose で x を根のクラスタにし、x->h が x の子の部分木 (rake) になる。
// M は可換モノイド (using T、static T ti()、static T op(T, T)、using commute) で、作用 (using E、mp(T&, E) か
// mp(T&, E, int)、cp(E&, E)) があれば作用も使える。作用の逆元は要らない (構造を変える前に遅延を降ろすため)。
// 可換でないモノイドは commute を書かずに rake(T, T) を足す。道の向きは、節が前向きの積と後ろ向きの積を
// 両方持つことで扱う (反転はその 2 つを入れ替えるだけ)。rake は同じ頂点にぶら下がる独立な 2 つの部分を
// 合わせる演算で、和の側を足し、道の積の側は ti() の値にする。作用は可換のときだけ受ける。
// 記録は algo-notes の notes/heavy-algorithms.md。
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <deque>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"

// 可換でない TopTree が受けるモノイド (Monoid に rake を足したもの)。
template <class M>
concept RakeMonoid= Monoid<M> && requires { &M::rake; };

template <class M>
class TopTree {
 using T = typename M::T;
 static constexpr bool CMT= Commutative<M>;
 static constexpr bool ACT= CMT && Action<M>;
 using E = std::conditional_t<ACT, typename ActionOf<M>::type, char>;
 static_assert(Monoid<M>, "TopTree requires a monoid (using T, static T ti(), static T op(T, T))");
 static_assert(CMT || RakeMonoid<M>, "TopTree requires commute, or rake for a non-commutative monoid");
 static_assert(!ActionMayFail<M>, "TopTree does not take an action whose mp returns bool (Segment Tree Beats)");

 // 可換でないときだけ持つ値 (前向きと後ろ向きの道の積と、クラスタ全体の和)。可換のときは空にして、
 // 節の大きさと並びを変えない (可換の道の機械語を変えないため)。
 struct ExtraNone {
  ExtraNone()= default;
  explicit ExtraNone(const T &) {}
 };
 struct ExtraNoncommute {
  T rsum= M::ti(), whole= M::ti(), rwhole= M::ti();
  ExtraNoncommute()= default;
  explicit ExtraNoncommute(const T &x): rsum(x), whole(x), rwhole(x) {}
 };
 using Extra= std::conditional_t<CMT, ExtraNone, ExtraNoncommute>;

 struct Node: Extra {
  Node *l = nullptr, *r = nullptr, *h = nullptr, *p = nullptr;
  T val = M::ti(), sum = M::ti(), sub = M::ti();
  E lz{}, hzy{};
  bool lazf = false, hzyf = false;
  std::uint32_t len = 0, cap = 0;
  bool rev = false;
  Node() = default;
  explicit Node(T x): Extra(x), val(x), sum(x), len(1) {}
  bool is_root() const { return !p || (p->l != this && p->r != this); }
 };

 std::deque<Node> buf;
 std::vector<Node *> fre;
 int n;

 static std::uint32_t len_(const Node *x) { return x ? x->len : 0; }
 static std::uint32_t cap_(const Node *x) { return x ? x->cap : 0; }
 static const T &sum_(const Node *x) { return x ? x->sum : ti_; }
 static const T &sub_(const Node *x) { return x ? x->sub : ti_; }
 static const T &rs_(const Node *x) { return x ? x->rsum : ti_; }
 static const T &wh_(const Node *x) { return x ? x->whole : ti_; }
 static const T &rw_(const Node *x) { return x ? x->rwhole : ti_; }
 static inline T ti_ = M::ti();

 static void setl(Node *x, Node *y) {
  if ((x->l = y)) y->p = x;
 }
 static void setr(Node *x, Node *y) {
  if ((x->r = y)) y->p = x;
 }
 static void seth(Node *x, Node *y) {
  if ((x->h = y)) y->p = x;
 }

 template <bool F>
 static void pull(Node *x) {
  if (!x) return;
  if constexpr (!F) {
   x->len = len_(x->l) + 1 + len_(x->r);
   x->sum = M::op(M::op(sum_(x->l), x->val), sum_(x->r));
   if constexpr (CMT) {
    x->cap = cap_(x->l) + cap_(x->r) + cap_(x->h);
    x->sub = M::op(M::op(sub_(x->l), sub_(x->r)), sub_(x->h));
   } else {
    // 全体の和は、左のクラスタ、自分の値、自分の rake、右のクラスタの順に並べたもの。rake の値の積は
    // ti() の値なので、op の掛ける側 (左の積) は道の積のままになる。
    x->rsum = M::op(M::op(rs_(x->r), x->val), rs_(x->l));
    x->whole = M::op(M::op(M::op(wh_(x->l), x->val), sub_(x->h)), wh_(x->r));
    x->rwhole = M::op(M::op(M::op(rw_(x->r), x->val), sub_(x->h)), rw_(x->l));
   }
  } else {
   if constexpr (CMT) {
    x->cap = cap_(x->l) + cap_(x->r) + cap_(x->h) + len_(x->h);
    x->sub = M::op(M::op(sub_(x->l), sub_(x->r)), M::op(sub_(x->h), sum_(x->h)));
   } else {
    // rake の節の和は、左右の rake と、道の子 (左端がぶら下がる頂点の隣) の全体の和。
    x->sub = M::rake(M::rake(sub_(x->l), sub_(x->r)), wh_(x->h));
   }
  }
 }
 static void apply_at(Node *x, const E &e) {
  if (x->lazf) M::cp(x->lz, e);
  else x->lz = e, x->lazf = true;
  apply_action<M>(x->val, e, 1);
  apply_action<M>(x->sum, e, x->len);
 }
 static void apply_sub(Node *x, const E &e) {
  if (x->hzyf) M::cp(x->hzy, e);
  else x->hzy = e, x->hzyf = true;
  apply_action_nonempty<M>(x->sub, e, x->cap);
 }
 static void flip(Node *x) {
  std::swap(x->l, x->r);
  if constexpr (!CMT) {
   std::swap(x->sum, x->rsum);
   std::swap(x->whole, x->rwhole);
  }
  x->rev ^= true;
 }
 template <bool F>
 static void push(Node *x) {
  if (!x) return;
  if constexpr (!F) {
   if (x->rev) {
    if (x->l) flip(x->l);
    if (x->r) flip(x->r);
    x->rev = false;
   }
   if constexpr (ACT) {
    if (x->lazf) {
     if (x->l) apply_at(x->l, x->lz);
     if (x->r) apply_at(x->r, x->lz);
     x->lazf = false;
    }
    if (x->hzyf) {
     if (x->l) apply_sub(x->l, x->hzy);
     if (x->r) apply_sub(x->r, x->hzy);
     if (x->h) apply_sub(x->h, x->hzy);
     x->hzyf = false;
    }
   }
  } else {
   if constexpr (ACT) {
    if (x->hzyf) {
     if (x->l) apply_sub(x->l, x->hzy);
     if (x->r) apply_sub(x->r, x->hzy);
     if (x->h) {
      apply_sub(x->h, x->hzy);
      apply_at(x->h, x->hzy);
     }
     x->hzyf = false;
    }
   }
  }
 }

 // x を親の上へ回し、親の集約だけを作り直す。x の集約は、回し終わってから 1 度だけ作る。
 template <bool F>
 static void lift(Node *x) {
  Node *p = x->p, *g = p->p;
  if (g) {
   if (g->h == p) g->h = x;
   else if (g->r == p) g->r = x;
   else g->l = x;
  }
  if (p->r == x) {
   setr(p, x->l);
   setl(x, p);
  } else {
   setl(p, x->r);
   setr(x, p);
  }
  x->p = g;
  pull<F>(p);
 }
 // x を splay 木の根か、その中の節 g のすぐ下まで上げる。遅延は、上がりながら 3 節ずつ配る (上の節に残った遅延は、
 // その下の全体に掛かるので、下の回転の前に配らなくてよい)。
 template <bool F>
 static void splay(Node *x, Node *g = nullptr) {
  push<F>(x);
  if (x->is_root() || x->p == g) return;
  do {
   Node *p = x->p, *q = p->p;
   if (p->is_root() || q == g) {
    push<F>(p), push<F>(x), lift<F>(x);
    break;
   }
   push<F>(q), push<F>(p), push<F>(x);
   lift<F>(((p == q->l) ^ (x == p->l)) ? x : p), lift<F>(x);
  } while (!x->is_root() && x->p != g);
  pull<F>(x);
 }
 static void splay_rightmost(Node *x) {
  Node *g = x->p;
  for (; x->r; x = x->r) push<true>(x);
  splay<true>(x, g);
 }

 Node *create() {
  Node *v;
  if (fre.empty()) {
   buf.emplace_back();
   v = &buf.back();
  } else {
   v = fre.back();
   fre.pop_back();
  }
  v->len = 1;
  return v;
 }
 void del(Node *x) {
  fre.push_back(x);
  *x = Node();
 }

 void splice(Node *x) {
  splay<true>(x), x = x->p, splay<false>(x);
  Node *y = x->h;
  push<true>(y);
  if (x->r) {
   std::swap(x->r->p, y->h->p);
   std::swap(x->r, y->h);
  } else {
   setr(x, y->h);
   if (y->l) {
    splay_rightmost(y->l);
    setr(y->l, y->r);
    x->h = y->l;
   } else {
    push<true>(y->r);
    x->h = y->r;
   }
   del(y);
   if ((y = x->h)) y->p = x;
  }
  pull<true>(y), pull<false>(x);
  Node *z = x->r;
  push<false>(z), lift<false>(z), pull<false>(z);
 }

 void expose_(Node *x) {
  splay<false>(x);
  if (x->r) {
   Node *y = create();
   setl(y, x->h);
   seth(y, x->r);
   pull<true>(y);
   x->r = nullptr;
   seth(x, y);
   pull<false>(x);
  }
  while (x->p) splice(x->p);
 }
 void evert_(Node *x) {
  expose_(x);
  flip(x);
 }
 void link_(Node *x, Node *y) {
  evert_(y), expose_(x);
  setr(x, y);
  pull<false>(x);
 }
 void cut_(Node *x) {
  expose_(x);
  push<false>(x);
  if (x->l) {
   x->l->p = nullptr;
   x->l = nullptr;
   pull<false>(x);
  }
 }
 void apply_subtree_(Node *x, const E &e) {
  expose_(x);
  apply_action<M>(x->val, e, 1);
  // 部分木の側を先に足してから pull する。逆にすると pull が古い sub(x->h) を読んで、
  // 根の節の sub が作用のぶんだけずれたまま残る。
  if (x->h) apply_sub(x->h, e);
  pull<false>(x);
 }
 T fold_subtree_(Node *x) {
  expose_(x);
  return M::op(x->val, sub_(x->h));
 }
 void apply_path_(Node *x, const E &e) {
  expose_(x);
  apply_at(x, e);
 }
 T fold_path_(Node *x) {
  expose_(x);
  return x->sum;
 }
 // 可換でないときの木全体の積。可換のときは rwhole が無いので、使う側で呼び分ける。
 T prod_all_nc_(Node *x) {
  // expose した x は道の右端になるので、後ろ向きの全体の積が x からの全体になる。
  expose_(x);
  return x->rwhole;
 }

 public:
 // 節どうしをポインタで結んでいるので、写したあとは自分の節を指すように張り直す。
 TopTree(const TopTree &o): buf(o.buf), fre(o.fre), n(o.n) {
  std::unordered_map<const Node *, Node *> to;
  to.reserve(buf.size());
  for (std::size_t i = 0; i < buf.size(); ++i) to[&o.buf[i]] = &buf[i];
  const auto fix = [&](Node *&p) {
   if (p) p = to.at(p);
  };
  for (Node &x : buf) fix(x.l), fix(x.r), fix(x.h), fix(x.p);
  for (Node *&x : fre) fix(x);
 }
 TopTree(TopTree &&) = default;
 TopTree &operator=(const TopTree &o) { return *this = TopTree(o); }
 TopTree &operator=(TopTree &&) = default;
 explicit TopTree(const std::vector<T> &a): n((int)a.size()) {
  buf.resize(n);
  for (int i = 0; i < n; ++i) buf[i] = Node(a[i]);
 }
 int size() const { return n; }
 // u と v が同じ木にあるか。u を根のクラスタにしたあとに v を根のクラスタにすると、同じ木なら u に親ができる。
 bool connected(int u, int v) {
  if (u == v) return true;
  expose_(&buf[u]), expose_(&buf[v]);
  return buf[u].p != nullptr;
 }
 // 辺 (u, v) を張る。u と v は別の木にあること。
 void link(int u, int v) { link_(&buf[u], &buf[v]); }
 // 辺 (u, v) を切る。
 void cut(int u, int v) {
  evert_(&buf[v]);
  cut_(&buf[u]);
 }
 void evert(int v) { evert_(&buf[v]); }
 // p を根としたときの v の部分木に e を当てる。p は v の隣でなくてもよい (v 自身なら木の全体)。
 void apply_subtree(int v, int p, const E &e) {
  static_assert(ACT, "apply_subtree requires a commutative monoid with an action");
  evert_(&buf[p]);
  apply_subtree_(&buf[v], e);
 }
 // p を根としたときの v の部分木の積。
 T prod_subtree(int v, int p) {
  evert_(&buf[p]);
  return fold_subtree_(&buf[v]);
 }
 // u から v への道に e を当てる。
 void apply_path(int u, int v, const E &e) {
  static_assert(ACT, "apply_path requires a commutative monoid with an action");
  evert_(&buf[u]);
  apply_path_(&buf[v], e);
 }
 // u から v への道の積。
 T prod_path(int u, int v) {
  evert_(&buf[u]);
  return fold_path_(&buf[v]);
 }
 // v を根としたときの木全体の積 (v の値を含む)。
 T prod_all(int v) {
  // 可換のときは、evert(v) してから v を expose すると、v と v の下の全部が 1 つの木になる。
  if constexpr (CMT) return prod_subtree(v, v);
  else return prod_all_nc_(&buf[v]);
 }
 void set(int v, T x) {
  Node *t = &buf[v];
  expose_(t);
  t->val = x;
  pull<false>(t);
 }
 T get(int v) {
  Node *t = &buf[v];
  expose_(t);
  return t->val;
 }
};
