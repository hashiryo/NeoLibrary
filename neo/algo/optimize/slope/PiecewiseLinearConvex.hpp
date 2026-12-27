#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
// 区分線形な凸関数 f を持つ。折れ点と、そこで傾きが増える量を WBT (部分木の大きさの比が 4 倍を超えると
// join で釣り合いを取り直す二分探索木) に載せ、最小を取る折れ点 (mn) の
// 左の部分木と右の部分木に分けて持つ。各部分木は x に足す遅延 z を持つ。ノードはインスタンスごとの
// 配列に置き、0 番を番兵にする。配列は realloc で伸ばすので、伸びてもノードを写さない。
// 主な操作: add_abs (a|x-x0|)、add_ramp (max(0, a(x-x0)))、add_max (max(a(x-x0), b(x-x0)))、
// add_const、add_linear (a x)、add_inf (定義域の制限)、shift (f(x) <- f(x-x0))、
// chmin_cum (f(x) <- min_{y<=x} f(y)、引数 true で min_{x<=y})、
// chmin_slide_win (f(x) <- min_{lb<=y<=ub} f(x-y))、inf_convolve (凸関数どうしの inf-convolution)、
// min、argmin、f(x)、operator+= (凸関数どうしの和)。
// remove 系は subtract_max、subtract_ramp、subtract_abs。
// 今の Library の PiecewiseLinearConvex から、永続 (persistent) とクラス static のプールを外したもの。
// T は 32 bit か 64 bit の符号付き整数 (計算は 64 bit か 128 bit で行う)。
// 記録は algo-notes の notes/dp-optimization.md にある。
namespace piecewise_linear_convex_internal {
template <class T> struct Access;
}
template <class T= long long> class PiecewiseLinearConvex {
 template <class> friend struct piecewise_linear_convex_internal::Access;
 using D= std::conditional_t<std::is_integral_v<T>, std::conditional_t<(sizeof(T) < 8), long long, __int128_t>, long double>;
 struct Node {
  int ch[2]= {0, 0};
  T z= 0, x= 0, d= 0, a= 0;
  D s= 0;
  std::size_t sz= 0;
 };
 // ノードの置き場 Store は realloc でノードを写す (コンストラクタや代入を呼ばない) ので、Node は trivially copyable であること。
 static_assert(std::is_trivially_copyable_v<Node>, "Store は realloc でノードを写すので、Node は trivially copyable であること");
 // ノードの置き場。std::vector と同じように伸ばすが、伸ばすのは realloc に任せる。realloc は
 // 大きい塊なら、写さずにその場で伸ばせる (Linux は mremap、macOS も同じ) ので、計測区間の中で
 // 伸びても写す代金がかからない。realloc で先頭が動くので、ノードは添字でだけ持ち、
 // 呼び出しをまたいで参照を持ち越さない。
 // 二分探索のたびに関数を写すような使い方では、大きい置き場を取っては返すことになり、OS がページを 0 で埋めて渡し直す
 // 時間が、節を写す時間より長くなる。返した大きい置き場は KEEP 個まで取っておき、次に取るときに使う。
 struct Store {
  Node* p= nullptr;
  std::size_t cap= 0, sz= 1;  // sz は番兵 (0 番) を含む節の数
  int gc= 0;                  // 捨てた部分木の根を積んだもの。次の根は節の sz に入れる
  static constexpr int KEEP= 4;
  static constexpr std::size_t BIG= (std::size_t(1) << 16) / sizeof(Node);
  struct Kept {
   Node* p= nullptr;
   std::size_t cap= 0;
  };
  static inline Kept kept[KEEP];
  void alloc(std::size_t n) {
   if(n >= BIG)
    for(Kept& k: kept)
     if(n <= k.cap && k.cap / 4 <= n) return p= std::exchange(k.p, nullptr), cap= std::exchange(k.cap, 0), void();
   p= static_cast<Node*>(std::malloc(n * sizeof(Node))), cap= n;
   if(!p) std::abort();  // 確保できないときは、この先どのみち答えが出せない
  }
  void release() {
   if(cap >= BIG) {
    Kept& k= *std::min_element(kept, kept + KEEP, [](const Kept& a, const Kept& b) { return a.cap < b.cap; });
    if(k.cap < cap) std::swap(k.p, p), std::swap(k.cap, cap);
   }
   std::free(p);
  }
  Store() { alloc(1), p[0]= Node{}; }  // 0 番は番兵
  Store(const Store& o): sz(o.sz), gc(o.gc) { alloc(o.cap), std::copy_n(o.p, o.sz, p); }
  Store(Store&& o) noexcept: p(o.p), cap(o.cap), sz(o.sz), gc(o.gc) { o.p= nullptr, o.cap= 0, o.sz= 1, o.gc= 0; }
  Store& operator=(const Store& o) {
   if(this != &o) {
    if(cap < o.sz) release(), alloc(o.cap);
    std::copy_n(o.p, o.sz, p), sz= o.sz, gc= o.gc;
   }
   return *this;
  }
  Store& operator=(Store&& o) noexcept {
   return this != &o ? std::swap(p, o.p), std::swap(cap, o.cap), std::swap(sz, o.sz), std::swap(gc, o.gc), *this : *this;
  }
  ~Store() { release(); }
  [[gnu::always_inline]] Node& operator[](std::size_t i) { return p[i]; }
  [[gnu::always_inline]] const Node& operator[](std::size_t i) const { return p[i]; }
  [[gnu::always_inline]] int push_back(const Node& t) {
   std::size_t i= sz++;
   if(i == cap) {
    Node* q= static_cast<Node*>(std::realloc(p, (cap<<= 1) * sizeof(Node)));
    if(!q) std::abort();
    p= q;
   }
   return p[i]= t, (int)i;
  }
  // 部分木 t を捨てる。節は make が 1 つずつ使い回す。drop_one は、子が別の所で使われている節を 1 つだけ捨てる。
  void drop(int t) {
   if(t) p[t].sz= std::size_t(gc), gc= t;
  }
  void drop_one(int t) { p[t].ch[0]= p[t].ch[1]= 0, drop(t); }
  int make(const Node& t) {
   const int i= gc;
   if(!i) return push_back(t);
   gc= int(p[i].sz), drop(p[i].ch[0]), drop(p[i].ch[1]);
   return p[i]= t, i;
  }
 };
 Store n_;
 static bool lt(T a, T b) {
  if constexpr(std::is_floating_point_v<T>) return 1e-15 < b - a;
  else return a < b;
 }
 template <bool g> static bool lgt(T a, T b) {
  if constexpr(g) return lt(b, a);
  else return lt(a, b);
 }
 template <bool l> static bool lte(T a, T b) {
  if constexpr(l) return lt(a, b);
  else return !lt(b, a);
 }
 int create(T d, T x) { return n_.make(Node{{0, 0}, 0, x, d, d, D(x) * d, 1}); }
 void update(int t) {
  const int l= n_[t].ch[0], r= n_[t].ch[1];
  n_[t].sz= 1 + n_[l].sz + n_[r].sz, n_[t].a= n_[t].d + n_[l].a + n_[r].a, n_[t].s= D(n_[t].x) * n_[t].d + n_[l].s + n_[r].s;
 }
 void prop(int& t, T v) {
  if(!t) return;
  n_[t].z+= v, n_[t].s+= D(v) * n_[t].a, n_[t].x+= v;
 }
 void push(int t) {
  if(n_[t].z != 0) prop(n_[t].ch[0], n_[t].z), prop(n_[t].ch[1], n_[t].z), n_[t].z= 0;
 }
 // 釣り合いの重みは部分木の節の数に 1 を足したもの。空の番兵 (0 番) は 1 になり、節 1 つの側と空の側が釣り合う。
 [[gnu::always_inline]] unsigned wt(int t) const { return (unsigned)n_[t].sz + 1; }
 [[gnu::always_inline]] static bool like(unsigned a, unsigned b) { return a <= b * 4 && b <= a * 4; }
 // inf_convolve は 2 つの関数のノードを別々の配列に置いたまま扱うので、同じ操作を配列を引数に取る形でも持つ
 // (配列を 1 つに移すと、大きい方の配列を作り直すことになる)。
 [[gnu::always_inline]] static int create_a(Store& v, T d, T x) { return v.make(Node{{0, 0}, 0, x, d, d, D(x) * d, 1}); }
 static void update_a(Store& v, int t) {
  const int l= v[t].ch[0], r= v[t].ch[1];
  v[t].sz= 1 + v[l].sz + v[r].sz, v[t].a= v[t].d + v[l].a + v[r].a, v[t].s= D(v[t].x) * v[t].d + v[l].s + v[r].s;
 }
 static void prop_a(Store& v, int& t, T val) {
  if(!t) return;
  v[t].z+= val, v[t].s+= D(val) * v[t].a, v[t].x+= val;
 }
 static void push_a(Store& v, int t) {
  if(v[t].z != 0) prop_a(v, v[t].ch[0], v[t].z), prop_a(v, v[t].ch[1], v[t].z), v[t].z= 0;
 }
 [[gnu::always_inline]] static unsigned wt_a(const Store& v, int t) { return (unsigned)v[t].sz + 1; }
 // a が重い側。r が偽なら a の右の背を下りて b をつなぎ、真なら a の左の背を下りて b をつなぐ。t はつなぎ目に使う節。
 // 戻りでは 3 通りに直す。a の外側とつないだ側が釣り合っていればそのまま、1 回転で新しい両側が釣り合えば 1 回転、
 // どちらでもなければ内側の節の根を新しい根にする 2 回転 (Blelloch ら "Just Join for Parallel Ordered Sets" の重み平衡の join)。
 template <bool r> int join_(int t, int a, int b) {
  push(a);
  const int outer= n_[a].ch[r];
  int tp;
  if constexpr(r) tp= join<0>(b, t, n_[a].ch[0]);
  else tp= join<0>(n_[a].ch[1], t, b);
  const unsigned os= wt(outer), ts= wt(tp);
  if(like(os, ts)) return n_[a].ch[!r]= tp, update(a), a;
  const int tl= n_[tp].ch[0], tr= n_[tp].ch[1];
  const unsigned tls= wt(tl), trs= wt(tr);
  const bool single= r ? (like(trs, os) && like(tls, trs + os)) : (like(os, tls) && like(os + tls, trs));
  if(single) {
   if constexpr(r) n_[a].ch[0]= tr, n_[a].ch[1]= outer;
   else n_[a].ch[0]= outer, n_[a].ch[1]= tl;
   update(a);
   if constexpr(r) n_[tp].ch[1]= a;
   else n_[tp].ch[0]= a;
   update(tp);
   return tp;
  }
  // 2 回転。内側の節 (r が偽なら tl、真なら tr) の根を新しい根にして、その子を両側に振り分ける。z は動かす前に配る。
  int m= r ? tr : tl;
  push(m);
  const int ml= n_[m].ch[0], mr= n_[m].ch[1];
  if constexpr(r) {
   n_[a].ch[0]= mr, n_[a].ch[1]= outer, update(a);
   n_[tp].ch[0]= tl, n_[tp].ch[1]= ml, update(tp);
   n_[m].ch[0]= tp, n_[m].ch[1]= a, update(m);
  } else {
   n_[a].ch[0]= outer, n_[a].ch[1]= ml, update(a);
   n_[tp].ch[0]= mr, n_[tp].ch[1]= tr, update(tp);
   n_[m].ch[0]= a, n_[m].ch[1]= tp, update(m);
  }
  return m;
 }
 template <bool b= 1> int join(int l, int t, int r) {
  if constexpr(!b) (void)0;
  const unsigned lw= wt(l), rw= wt(r);
  if(!like(lw, rw)) return lw > rw ? join_<0>(t, l, r) : join_<1>(t, r, l);
  return n_[t].ch[0]= l, n_[t].ch[1]= r, update(t), t;
 }
 template <bool r> static int join__a(Store& v, int t, int a, int b) {
  push_a(v, a);
  const int outer= v[a].ch[r];
  int tp;
  if constexpr(r) tp= join_a<0>(v, b, t, v[a].ch[0]);
  else tp= join_a<0>(v, v[a].ch[1], t, b);
  const unsigned os= wt_a(v, outer), ts= wt_a(v, tp);
  if(like(os, ts)) return v[a].ch[!r]= tp, update_a(v, a), a;
  const int tl= v[tp].ch[0], tr= v[tp].ch[1];
  const unsigned tls= wt_a(v, tl), trs= wt_a(v, tr);
  const bool single= r ? (like(trs, os) && like(tls, trs + os)) : (like(os, tls) && like(os + tls, trs));
  if(single) {
   if constexpr(r) v[a].ch[0]= tr, v[a].ch[1]= outer;
   else v[a].ch[0]= outer, v[a].ch[1]= tl;
   update_a(v, a);
   if constexpr(r) v[tp].ch[1]= a;
   else v[tp].ch[0]= a;
   update_a(v, tp);
   return tp;
  }
  int m= r ? tr : tl;
  push_a(v, m);
  const int ml= v[m].ch[0], mr= v[m].ch[1];
  if constexpr(r) {
   v[a].ch[0]= mr, v[a].ch[1]= outer, update_a(v, a);
   v[tp].ch[0]= tl, v[tp].ch[1]= ml, update_a(v, tp);
   v[m].ch[0]= tp, v[m].ch[1]= a, update_a(v, m);
  } else {
   v[a].ch[0]= outer, v[a].ch[1]= ml, update_a(v, a);
   v[tp].ch[0]= mr, v[tp].ch[1]= tr, update_a(v, tp);
   v[m].ch[0]= a, v[m].ch[1]= tp, update_a(v, m);
  }
  return m;
 }
 template <bool b= 1> static int join_a(Store& v, int l, int t, int r) {
  const unsigned lw= wt_a(v, l), rw= wt_a(v, r);
  if(!like(lw, rw)) return lw > rw ? join__a<0>(v, t, l, r) : join__a<1>(v, t, r, l);
  return v[t].ch[0]= l, v[t].ch[1]= r, update_a(v, t), t;
 }
 std::array<int, 3> split(int t, T x) {
  if(!t) return {0, 0, 0};
  push(t);
  if(lt(n_[t].x, x)) {
   auto [a, b, c]= split(n_[t].ch[1], x);
   return {join(n_[t].ch[0], t, a), b, c};
  } else if(lt(x, n_[t].x)) {
   auto [a, b, c]= split(n_[t].ch[0], x);
   return {a, b, join(c, t, n_[t].ch[1])};
  }
  return {n_[t].ch[0], t, n_[t].ch[1]};
 }
 int unite(int l, int r) {
  if(!l) return r;
  if(!r) return l;
  push(l);
  auto [a, b, c]= split(r, n_[l].x);
  if(b) n_[l].d+= n_[b].d, n_.drop_one(b);
  return join<0>(unite(a, n_[l].ch[0]), l, unite(n_[l].ch[1], c));
 }
 // 根から下りた道。k 段目の節 v[k] から、向き r[k] の子へ進んだ。釣り合いの条件から、深さは節の数の対数の 3.2 倍ほどまでになる。
 struct Path {
  int v[128];
  bool r[128];
  int k= 0;
  void add(int t, bool b) { v[k]= t, r[k++]= b; }
 };
 // 道の下の端の子を c に替え、道の節の集約に、増えた分 (節の数 dn、d の和 dd、d x の和 ds) を足して、新しい根を返す。
 // 兄弟の節の数は親との差で分かるので、釣り合いが崩れた節でしか兄弟を読まない。
 int climb(const Path& q, int c, int dn, T dd, D ds) {
  for(int k= q.k; k--;) {
   const int u= q.v[k];
   Node& e= n_[u];
   e.ch[q.r[k]]= c, e.sz+= dn;
   if constexpr(std::is_integral_v<T>) e.a+= dd, e.s+= ds;
   else update(u);
   const unsigned w= wt(c);
   c= like(w, unsigned(e.sz) + 1 - w) ? u : join(e.ch[0], u, e.ch[1]);
  }
  return c;
 }
 // x の折れ点まで下りる。無ければ 0。
 int find(int t, T x, Path& q) {
  while(t) {
   push(t);
   const bool r= lt(n_[t].x, x);
   if(!r && !lt(x, n_[t].x)) break;
   q.add(t, r), t= n_[t].ch[r];
  }
  return t;
 }
 int insert(int t, T x, T d) {
  Path q;
  if(const int v= find(t, x, q)) return n_[v].d+= d, update(v), climb(q, v, 0, d, D(n_[v].x) * d);
  return climb(q, create(d, x), 1, d, D(x) * d);
 }
 int erase(int t, T x, T d) {
  Path q;
  const int v= find(t, x, q);
  assert(v);
  assert(!lt(n_[v].d, d));
  const D ds= D(n_[v].x) * d;
  if(lt(d, n_[v].d)) return n_[v].d-= d, update(v), climb(q, v, 0, -d, -ds);
  int c= n_[v].ch[0];
  if(n_[v].ch[1]) {
   auto [a, s]= pop<0>(n_[v].ch[1]);
   c= join(c, s, a);
  }
  n_.drop_one(v);
  return climb(q, c, -1, -d, -ds);
 }
 // 左端 (r が真なら右端) の節を外す。{残りの根, 外した節}
 template <bool r> std::pair<int, int> pop(int t) {
  Path q;
  for(; push(t), n_[t].ch[r]; t= n_[t].ch[r]) q.add(t, r);
  return {climb(q, n_[t].ch[!r], -1, -n_[t].d, -D(n_[t].x) * n_[t].d), t};
 }
 template <bool r> static std::pair<int, int> pop_a(Store& v, int t) {
  if(push_a(v, t); !v[t].ch[r]) return {v[t].ch[!r], t};
  auto [a, s]= pop_a<r>(v, v[t].ch[r]);
  if constexpr(r) return {join_a(v, v[t].ch[!r], t, a), s};
  else return {join_a(v, a, t, v[t].ch[!r]), s};
 }
 template <bool r> int cut(int t, T x) {
  if(!t) return t;
  push(t);
  if(lgt<r>(x, n_[t].x)) {
   if constexpr(r) return join(n_[t].ch[0], t, cut<1>(n_[t].ch[1], x));
   else return join(cut<0>(n_[t].ch[0], x), t, n_[t].ch[1]);
  }
  const int c= std::exchange(n_[t].ch[!r], 0);
  const bool beyond= lgt<r>(n_[t].x, x);
  return n_.drop(t), beyond ? cut<r>(c, x) : c;
 }
 template <bool r> D calc_y(int t, T x, T ol, D ou) {
  for(; t;) {
   if(push(t); lgt<r>(n_[t].x, x)) t= n_[t].ch[!r];
   else {
    ol+= n_[n_[t].ch[!r]].a, ou+= n_[n_[t].ch[!r]].s;
    if(!lgt<r>(x, n_[t].x)) break;
    ol+= n_[t].d, ou+= D(n_[t].x) * n_[t].d, t= n_[t].ch[r];
   }
  }
  return D(x) * ol - ou;
 }
 template <bool r> std::array<int, 3> split(int t, T p, T& ol, D& ou) {
  push(t);
  T s= ol + n_[n_[t].ch[!r]].a;
  if(lt(p, s)) {
   auto [a, b, c]= split<r>(n_[t].ch[!r], p, ol, ou);
   if constexpr(r) return {a, b, join(c, t, n_[t].ch[r])};
   else return {join(n_[t].ch[r], t, a), b, c};
  }
  ol= s + n_[t].d;
  if(lt(ol, p)) {
   ou+= n_[n_[t].ch[!r]].s + D(n_[t].x) * n_[t].d;
   auto [a, b, c]= split<r>(n_[t].ch[r], p, ol, ou);
   if constexpr(r) return {join(n_[t].ch[!r], t, a), b, c};
   else return {a, b, join(c, t, n_[t].ch[!r])};
  }
  ou+= n_[n_[t].ch[!r]].s;
  return {n_[t].ch[0], t, n_[t].ch[1]};
 }
 template <bool l, bool r> std::pair<int, int> split_cum(int t, T p, T& ol, D& ou) {
  push(t);
  T s= ol + n_[n_[t].ch[!r]].a;
  if(lte<l>(p, s)) {
   auto [c, b]= split_cum<l, r>(n_[t].ch[!r], p, ol, ou);
   if constexpr(l) {
    if constexpr(r) return {join(c, t, n_[t].ch[r]), b};
    else return {join(n_[t].ch[r], t, c), b};
   } else return n_[t].ch[!r]= 0, n_.drop(t), std::pair<int, int>(c, b);
  }
  ol= s + n_[t].d;
  if(lte<!l>(ol, p)) {
   ou+= n_[n_[t].ch[!r]].s + D(n_[t].x) * n_[t].d;
   auto [a, b]= split_cum<l, r>(n_[t].ch[r], p, ol, ou);
   if constexpr(l) return n_[t].ch[r]= 0, n_.drop(t), std::pair<int, int>(a, b);
   else {
    if constexpr(r) return {join(n_[t].ch[!r], t, a), b};
    else return {join(a, t, n_[t].ch[!r]), b};
   }
  }
  ou+= n_[n_[t].ch[!r]].s;
  n_.drop(n_[t].ch[r ^ l]);
  return {n_[t].ch[!r ^ l], t};
 }
 int mn= 0, lr[2]= {0, 0};
 bool bf[2]= {false, false};
 T o[2]= {0, 0}, rem= 0, bx[2]= {0, 0};
 D y= 0;
 D calc_y(T x) {
  if(!mn) return 0;
  if(lt(x, n_[mn].x)) return -calc_y<0>(lr[0], x, o[0], D(n_[mn].x) * o[0]);
  if(lt(n_[mn].x, x)) return calc_y<1>(lr[1], x, o[1], D(n_[mn].x) * o[1]);
  return 0;
 }
 void slope_eval(bool neg) {
  T p= neg ? -rem : rem, ol= o[neg];
  if(p <= ol) o[neg]-= p, o[!neg]+= p, y+= D(n_[mn].x) * rem;
  else {
   D ou= D(n_[mn].x) * ol;
   auto [a, b, c]= neg ? split<1>(lr[neg], p, ol, ou) : split<0>(lr[neg], p, ol, ou);
   o[neg]= ol - p, ol-= n_[b].d, ou+= D(n_[b].x) * (o[!neg]= p - ol);
   if(neg) y-= ou, lr[!neg]= join(lr[!neg], mn, a), lr[neg]= c;
   else y+= ou, lr[!neg]= join(c, mn, lr[!neg]), lr[neg]= a;
   mn= b;
  }
  rem= 0;
 }
 template <bool l, bool neg> void slope_eval_cum() {
  T p= neg ? -rem : rem, ol= o[neg];
  if(lte<l>(p, ol)) o[neg]-= p, o[!neg]+= p, y+= D(n_[mn].x) * rem;
  else {
   D ou= D(n_[mn].x) * ol;
   auto [a, b]= split_cum<l, neg>(lr[neg], p, ol, ou);
   o[neg]= ol - p, ol-= n_[b].d, ou+= D(n_[b].x) * (o[!neg]= p - ol);
   if constexpr(l) lr[neg]= a, n_.drop_one(mn);
   else {
    lr[neg]= 0;  // 残りは split_cum が捨てた
    if constexpr(neg) lr[!neg]= join(lr[!neg], mn, a);
    else lr[!neg]= join(a, mn, lr[!neg]);
   }
   if constexpr(neg) y-= ou;
   else y+= ou;
   mn= b;
  }
  rem= 0;
 }
 template <bool r> void add_inf(T x0) {
  if(bf[r] && !lgt<r>(bx[r], x0)) return;
  if(assert(!bf[!r] || !lgt<r>(bx[!r], x0)), bf[r]= true, bx[r]= x0; !mn) return;
  if(lgt<r>(x0, n_[mn].x)) return lr[r]= cut<r>(lr[r], x0), void();
  D q= n_[lr[!r]].s + D(n_[mn].x) * o[!r];
  T v= o[!r] + n_[lr[!r]].a;
  lr[!r]= cut<r>(lr[!r], x0), n_.drop(lr[r]), n_.drop_one(mn);
  if(!r) y-= q, rem+= v;
  else y+= q, rem-= v;
  if(lr[!r]) std::tie(lr[r], mn)= pop<!r>(lr[!r]), lr[!r]= 0;
  else mn= lr[r]= 0;
  o[r]= n_[mn].d, o[!r]= 0;
 }
 void prop(T x) { n_[mn].x+= x; }
 void clear_nodes() {
  if(mn) n_.drop(lr[0]), n_.drop(lr[1]), n_.drop_one(mn);
  mn= lr[0]= lr[1]= 0, o[0]= o[1]= 0;
 }
 // 下に有界か。定義域が片側に無限のとき、その側の端の傾きが下がり続ける向きなら下に有界でない。
 bool bounded_below() const {
  if(!bf[0] && lt(0, rem - o[0] - n_[lr[0]].a)) return false;
  if(!bf[1] && lt(rem + o[1] + n_[lr[1]].a, 0)) return false;
  return true;
 }
public:
 // f(x) := 0
 PiecewiseLinearConvex() {}
 // (既定で reserve しない。木の DP は PLC を 1 頂点につき 1 個作って移すので、確保を
 // 先に取ると捨てるぶんが積み上がる。chain 2 万で reserve(256) が 8 倍の代金だった。)
 // f(x) := sum max(0, a(x-x0))
 explicit PiecewiseLinearConvex(const std::vector<std::pair<T, T>>& ramps) {
  int m= ramps.size();
  if(!m) return;
  std::vector<std::pair<T, T>> w(m);
  int s= 0, t= 0;
  for(auto [d, x]: ramps) {
   if(lt(d, 0)) y-= D(d) * x, rem+= d, d= -d;
   if(!lt(0, d)) continue;
   w[s++]= {d, x};
  }
  std::sort(w.begin(), w.begin() + s, [](auto a, auto b) { return a.second < b.second; });
  for(int i= 0; i < s; ++i) {
   if(t && !lt(w[t - 1].second, w[i].second) && !lt(w[i].second, w[t - 1].second)) w[t - 1].first+= w[i].first;
   else w[t++]= w[i];
  }
  if(!t) return;
  mn= create(w[0].first, w[0].second), o[1]= n_[mn].d, lr[1]= build(w.begin() + 1, w.begin() + t);
 }
 // f(x) += c
 void add_const(D c) { y+= c; }
 // f(x) += a x
 void add_linear(T a) { rem+= a; }
 // f(x) += max(a(x-x0), b(x-x0)), (a < b)
 void add_max(T a, T b, T x0) {
  assert(lt(a, b));
  if(bf[0] && x0 <= bx[0]) y-= D(b) * x0, rem+= b;
  else if(bf[1] && bx[1] <= x0) y-= D(a) * x0, rem+= a;
  else if(T c= b - a; mn) {
   if(lt(n_[mn].x, x0)) lr[1]= insert(lr[1], x0, c), y-= D(a) * x0, rem+= a;
   else if(lt(x0, n_[mn].x)) lr[0]= insert(lr[0], x0, c), y-= D(b) * x0, rem+= b;
   else n_[mn].d+= c, o[1]+= c, y-= D(a) * x0, rem+= a;
  } else mn= create(c, x0), y-= D(a) * x0, rem+= a, o[0]= 0, o[1]= c;
 }
 // f(x) += max(0, a(x-x0))
 void add_ramp(T a, T x0) {
  if(lt(0, a)) add_max(0, a, x0);
  else if(lt(a, 0)) add_max(a, 0, x0);
 }
 // f(x) += a|x-x0|
 void add_abs(T a, T x0) {
  if(assert(!lt(a, 0)); lt(0, a)) add_max(-a, a, x0);
 }
 // right=false: x < x0 で f(x) += inf、right=true: x0 < x で f(x) += inf
 void add_inf(bool right= false, T x0= 0) { return right ? add_inf<1>(x0) : add_inf<0>(x0); }
 // f(x) -= max(a(x-x0), b(x-x0)), (a < b)
 void subtract_max(T a, T b, T x0) {
  assert(lt(a, b));
  if(bf[0] && x0 <= bx[0]) y+= D(b) * x0, rem-= b;
  else if(bf[1] && bx[1] <= x0) y+= D(a) * x0, rem-= a;
  else {
   assert(mn);
   T c= b - a;
   if(lt(n_[mn].x, x0)) lr[1]= erase(lr[1], x0, c), y+= D(a) * x0, rem-= a;
   else if(lt(x0, n_[mn].x)) lr[0]= erase(lr[0], x0, c), y+= D(b) * x0, rem-= b;
   else {
    assert(!lt(n_[mn].d, c));
    const int old= mn;
    if(lt(c, n_[mn].d)) n_[mn].d-= c, o[1]+= o[0] - c, y+= D(o[0] + a) * x0, rem-= o[0] + a, o[0]= 0;
    else if(lr[1]) y+= D(o[0] + a) * x0, rem-= o[0] + a, o[0]= 0, std::tie(lr[1], mn)= pop<0>(lr[1]), o[1]= n_[mn].d;
    else if(lr[0]) y-= D(o[1] - b) * x0, rem+= o[1] - b, o[1]= 0, std::tie(lr[0], mn)= pop<1>(lr[0]), o[0]= n_[mn].d;
    else mn= 0, y+= D(a + o[0]) * x0, rem-= a + o[0], o[0]= o[1]= 0;
    if(mn != old) n_.drop_one(old);
   }
  }
 }
 // f(x) -= max(0, a(x-x0))
 void subtract_ramp(T a, T x0) {
  if(lt(0, a)) subtract_max(0, a, x0);
  else if(lt(a, 0)) subtract_max(a, 0, x0);
 }
 // f(x) -= a|x-x0|
 void subtract_abs(T a, T x0) {
  if(assert(!lt(a, 0)); lt(0, a)) subtract_max(-a, a, x0);
 }
 // f(x) <- f(x-x0)
 void shift(T x0) {
  if(bx[0]+= x0, bx[1]+= x0, y-= D(rem) * x0; mn) prop(x0), prop(lr[0], x0), prop(lr[1], x0);
 }
 // rev=false: f(x) <- min_{y<=x} f(y)、rev=true: f(x) <- min_{x<=y} f(y)
 void chmin_cum(bool rev= false) {
  if(bf[0] && bf[1] && !lt(bx[0], bx[1])) y+= D(rem) * bx[0], rem= 0;
  else if(bool r= lt(rem, 0); r || lt(0, rem)) {
   T u= (r ? -rem : rem) - o[r] - n_[lr[r]].a;
   if(!lt(u, 0)) {
    if(r ^ rev) {
     if(lt(0, u) && bf[r]) {
      D q= n_[lr[r]].s + D(n_[mn].x) * o[r] + D(u) * bx[r];
      if(r ? y-= q : y+= q; mn) lr[!r]= join(lr[0], mn, lr[1]);
      o[!r]= u, rem= 0, mn= create(u, bx[r]), lr[!rev]= 0, o[!rev]= 0;
     }
    } else {
     assert(bf[r] || !lt(0, u));  // 端の傾きがちょうど 0 なら、定義域は無限でよい
     D q= n_[lr[r]].s + D(n_[mn].x) * o[r] + D(u) * bx[r];
     (r ? y-= q : y+= q), rem= 0, clear_nodes();
    }
    bf[!rev]= false;
    return;
   }
   if((r ^ rev)) r ? slope_eval_cum<0, 1>() : slope_eval_cum<0, 0>();
   else r ? slope_eval_cum<1, 1>() : slope_eval_cum<1, 0>();
   n_[mn].d= o[rev];
  } else if(mn) {
   if(!lt(0, o[rev])) {
    n_.drop_one(mn);
    if(lr[rev]) std::tie(lr[rev], mn)= rev ? pop<0>(lr[rev]) : pop<1>(lr[rev]), o[rev]= n_[mn].d;
    else mn= 0;
   } else n_[mn].d= o[rev];
  }
  bf[!rev]= false, n_.drop(lr[!rev]), lr[!rev]= 0, o[!rev]= 0;
 }
 // f <- f □ g。(f □ g)(x) = min_{y+z=x} f(y) + g(z)。
 // 定義域はどちらも空でない区間で、片側だけ無限でもよい (両側とも無限でもよい)。
 // 共役を取ると和になる ((f □ g)* = f* + g*) ので、答えは 2 つの関数の区間 (傾き, 幅) を
 // 傾きの順に細かく切り分け、同じ傾きの範囲にある節の x を足したものになる。
 // 小さい方の木の節の傾きで大きい方の木を split し、区間の中の x をその節の x だけ遅延でずらして
 // join する。O(s log(L/s + 1)) (s は小さい方のノードの数、L は大きい方のノードの数)。
 // 下に有界でない関数は受けない (共役の定義域に 0 が入らないと、答えが下に有界にならない)。
 void inf_convolve(PiecewiseLinearConvex g) {
  assert(bounded_below());
  assert(g.bounded_below());
  if(g.size() > size()) std::swap(*this, g);
  // 折れ点の無い直線 g(x) = y + rem x は、定義域の形で場合分けする。
  if(!g.mn) {
   const T a= g.rem;
   if(!g.bf[0] && !g.bf[1]) {  // (-inf, inf)。下に有界なので a = 0
    add_linear(-a), chmin_cum(), chmin_cum(true), add_linear(a), add_const(g.y);
    return;
   }
   if(!g.bf[0]) {  // (-inf, bx[1]]
    const T x0= g.bx[1];
    const D c= g(x0).value();
    add_linear(-a), chmin_cum(true), add_linear(a), shift(x0), add_const(c);
    return;
   }
   if(!g.bf[1]) {  // [bx[0], inf)
    const T x0= g.bx[0];
    const D c= g(x0).value();
    add_linear(-a), chmin_cum(), add_linear(a), shift(x0), add_const(c);
    return;
   }
   // 有限区間 [bx[0], bx[1]]
   const T x0= g.bx[0], w= g.bx[1] - g.bx[0];
   const D c= g(x0).value();
   if(lt(0, w)) add_linear(-a), chmin_slide_win(0, w), add_linear(a);
   shift(x0), add_const(c);
   return;
  }
  // どちらにも折れ点があるときは、傾きの軸で 2 つを併合する。左端の傾きは
  // 共役の定義域の端 (片側の定義域が有限なら、その側は共役が無限まで伸びる)。
  const T s0f= rem - o[0] - n_[lr[0]].a, sRf= rem + o[1] + n_[lr[1]].a;
  const T s0g= g.rem - g.o[0] - g.n_[g.lr[0]].a, sRg= g.rem + g.o[1] + g.n_[g.lr[1]].a;
  // f(x) = c + s0 x + Σ d(x - x_i)_+ の c。共役の値はこれと、途中の節の和から出す。
  const D Cf= y + n_[lr[0]].s + D(o[0]) * n_[mn].x;
  const D Cg= g.y + g.n_[g.lr[0]].s + D(g.o[0]) * g.n_[g.mn].x;
  T lo, hi;
  if(!bf[0] && !g.bf[0]) lo= std::max(s0f, s0g);
  else if(!bf[0]) lo= s0f;
  else if(!g.bf[0]) lo= s0g;
  else lo= std::min(s0f, s0g);
  if(!bf[1] && !g.bf[1]) hi= std::min(sRf, sRg);
  else if(!bf[1]) hi= sRf;
  else if(!g.bf[1]) hi= sRg;
  else hi= std::max(sRf, sRg);
  const bool hbf0= bf[0] && g.bf[0], hbf1= bf[1] && g.bf[1];
  const T hbx0= (bf[0] ? bx[0] : T(0)) + (g.bf[0] ? g.bx[0] : T(0));
  const T hbx1= (bf[1] ? bx[1] : T(0)) + (g.bf[1] ? g.bx[1] : T(0));
  int F= join(lr[0], mn, lr[1]);
  int G= join_a(g.n_, g.lr[0], g.mn, g.lr[1]);
  // 答えの左端の外挿の値 (x -> -inf で h(x) - lo x -> c) は、共役の和から決まる。
  const D Ch= -(conj_at(n_, F, s0f, sRf, Cf, bx[0], bx[1], bf[0], bf[1], lo) +
               conj_at(g.n_, G, s0g, sRg, Cg, g.bx[0], g.bx[1], g.bf[0], g.bf[1], lo));
  int H= 0;
  if(lo < hi) {  // lo == hi なら傾きが 1 つだけなので、答えは直線になる。
   F= pad_trim(n_, F, s0f, sRf, lo, hi, bx[0], bx[1]);
   G= pad_trim(g.n_, G, s0g, sRg, lo, hi, g.bx[0], g.bx[1]);
   H= merge_pieces(n_, F, g.n_, G);
  }
  if(H) std::tie(lr[1], mn)= pop<0>(H), lr[0]= 0, o[0]= 0, o[1]= n_[mn].d;
  else lr[0]= lr[1]= mn= 0, o[0]= o[1]= 0;
  y= Ch, rem= lo, bf[0]= hbf0, bf[1]= hbf1, bx[0]= hbx0, bx[1]= hbx1;
 }
 // f(x) <- min_{lb<=y<=ub} f(x-y)。(lb <= ub)
 void chmin_slide_win(T lb, T ub) {
  assert(lb <= ub);
  if(bf[0] && bf[1] && !lt(bx[0], bx[1])) y+= D(rem) * bx[0], rem= 0;
  else {
   if(bool r= lt(rem, 0); r || lt(0, rem)) {
    T u= (r ? -rem : rem) - o[r] - n_[lr[r]].a;
    if(lt(0, u)) {
     T b[2]= {lb, ub};
     if(bf[r]) {
      D q= n_[lr[r]].s + D(n_[mn].x) * o[r] + D(u) * bx[r];
      if(r ? y-= q : y+= q; mn) lr[!r]= join(lr[0], mn, lr[1]), prop(lr[!r], b[!r]);
      lr[r]= 0, rem= 0, o[!r]= u, o[r]= 0, mn= create(u, bx[r] + b[!r]);
     } else {
      y-= D(rem) * b[!r];
      if(mn) prop(b[!r]), prop(lr[0], b[!r]), prop(lr[1], b[!r]);
     }
     bx[0]+= lb, bx[1]+= ub;
     return;
    }
    slope_eval(r);
   }
   if(mn) {
    if(!lt(0, o[0])) prop(ub);
    else if(!lt(0, o[1])) prop(lb);
    else lr[1]= join<0>(0, create(o[1], n_[mn].x), lr[1]), prop(lb), n_[mn].d= o[0], o[1]= 0;
    prop(lr[0], lb), prop(lr[1], ub);
   }
  }
  bx[0]+= lb, bx[1]+= ub;
 }
 // f(x)。定義域の外は nullopt
 std::optional<D> operator()(T x) {
  if(bf[0] && x < bx[0]) return std::nullopt;
  if(bf[1] && bx[1] < x) return std::nullopt;
  return calc_y(x) + D(rem) * x + y;
 }
 // 最小値。下に有界でなければ nullopt
 std::optional<D> min() {
  bool r= lt(rem, 0);
  if(!r && !lt(0, rem)) return y;
  T u= (r ? -rem : rem) - o[r] - n_[lr[r]].a;
  if(lt(0, u)) {
   if(!bf[r]) return std::nullopt;
   D q= n_[lr[r]].s + D(n_[mn].x) * o[r] + D(u) * bx[r];
   return r ? y - q : y + q;
  }
  return slope_eval(r), y;
 }
 // 最小を取る x の区間 [l, r]。区間が端の無い側へ伸びるときと、解が無いときは {1, 0}
 std::array<T, 2> argmin() {
  if(bool r= lt(rem, 0); r || lt(0, rem)) {
   if(lt(o[r] + n_[lr[r]].a, (r ? -rem : rem))) {
    if(!bf[r]) return {1, 0};
    return {bx[r], bx[r]};
   }
   slope_eval(r);
  }
  std::array<T, 2> ret= {bx[0], bx[1]};
  int t= mn;
  if(!t) return bf[0] && bf[1] ? ret : std::array<T, 2>{1, 0};  // 折れ点の無い定数関数
  bool r= lt(0, o[0]);
  if(r && lt(0, o[1])) ret[0]= ret[1]= n_[t].x;
  else if(ret[!r]= n_[t].x, t= lr[r]; t) {
   for(; push(t), n_[t].ch[!r];) t= n_[t].ch[!r];
   ret[r]= n_[t].x;
  } else if(!bf[r]) return {1, 0};
  return ret;
 }
 std::size_t size() const { return n_[lr[0]].sz + n_[lr[1]].sz + !!mn; }
 // f += g。右辺値 (`f += dfs(...)` の形) では、節の多いほうの置き場を残して、少ないほうの節だけを移す。
 // 木の DP で累積に += を続けても O(N^2) にならない。左辺値では、なるべく g を写さずに節を移す。
 PiecewiseLinearConvex& operator+=(PiecewiseLinearConvex&& g) { return absorb(std::move(g)), *this; }
 PiecewiseLinearConvex& operator+=(const PiecewiseLinearConvex& g) {
  if(this == &g || bf[0] || bf[1] || g.n_.sz > n_.sz) return *this+= PiecewiseLinearConvex(g);
  if(g.bf[0]) add_inf(false, g.bx[0]);
  if(g.bf[1]) add_inf(true, g.bx[1]);
  y+= g.y, rem+= g.rem;
  return append(g), *this;
 }
 PiecewiseLinearConvex operator+(PiecewiseLinearConvex g) const {
  PiecewiseLinearConvex ret= *this;
  ret.absorb(std::move(g));
  return ret;
 }
private:
 // g を this に併合する。足し算は可換だが、unite の引数の向きは mylib と同じ (this が
 // 左) に保つ。向きを変えると木の形が変わり、平らな最小のときに argmin が返す区間が
 // 変わる。ノードの移し直しは常に少ないほうの側だけにする (chain のような形の木の DP で、
 // 深さのぶんコピーが積み上がって O(N^2) になるのを防ぐ)。
 void absorb(PiecewiseLinearConvex&& g) {
  // g の定義域を this に、this の定義域を g に。mylib と同じく、this の定義域は
  // 動かす前のものを g に使う。
  const bool tbf0= bf[0], tbf1= bf[1];
  const T tbx0= bx[0], tbx1= bx[1];
  if(g.bf[0]) add_inf(false, g.bx[0]);
  if(g.bf[1]) add_inf(true, g.bx[1]);
  if(tbf0) g.add_inf(false, tbx0);
  if(tbf1) g.add_inf(true, tbx1);
  y+= g.y, rem+= g.rem;
  if(!g.mn) return;
  // this の定義域 (bf/bx) は、bx が shift の累積も持つので、土台を移すときに控えて戻す。
  const bool fbf0= bf[0], fbf1= bf[1];
  const T fbx0= bx[0], fbx1= bx[1];
  if(g.n_.sz > n_.sz) {
   // g の配列を土台にし、this のノードをその後ろへ移す。添字を付け直してから
   // 土台を this に移し、unite は (this, g) の順で呼ぶ。
   const bool t_has= mn != 0;
   const int t_l0= lr[0], t_mn= mn, t_l1= lr[1], g_l0= g.lr[0], g_mn= g.mn, g_l1= g.lr[1];
   const T to0= o[0], go0= g.o[0];
   const D ysum= y;
   const T remsum= rem;
   const int base= (int)g.n_.sz, off= base - 1;
   for(std::size_t i= 1; i < n_.sz; ++i) g.n_.push_back(n_[i]);
   for(int i= base; i < (int)g.n_.sz; ++i)
    for(int c= 0; c < 2; ++c) g.n_[i].ch[c]= g.n_[i].ch[c] ? g.n_[i].ch[c] + off : 0;
   for(int i= n_.gc; i; i= int(n_[i].sz)) g.n_.drop(i + off);
   const int tl0= t_l0 ? t_l0 + off : 0, tmn= t_mn ? t_mn + off : 0, tl1= t_l1 ? t_l1 + off : 0;
   *this= std::move(g);
   y= ysum, rem= remsum;
   bf[0]= fbf0, bf[1]= fbf1, bx[0]= fbx0, bx[1]= fbx1;
   if(!t_has) return;
   y+= n_[tl0].s + D(n_[tmn].x) * to0 + n_[g_l0].s + D(n_[g_mn].x) * go0;
   rem-= to0 + n_[tl0].a + go0 + n_[g_l0].a;
   int t= unite(join(tl0, tmn, tl1), join(g_l0, g_mn, g_l1));
   std::tie(lr[1], mn)= pop<0>(t), lr[0]= 0, o[0]= 0, o[1]= n_[mn].d;
   return;
  }
  append(g);
 }
 // this の配列を土台にし、g のノードをその後ろへ移して併合する。y と rem は足してあること。reserve を毎回ちょうどの
 // 大きさで呼ぶと、1 ノードずつ併合する形で配列を作り直し続けて O(N^2) になる。
 void append(const PiecewiseLinearConvex& g) {
  if(!g.mn) return;
  const int base= (int)n_.sz, off= base - 1;
  for(std::size_t i= 1; i < g.n_.sz; ++i) n_.push_back(g.n_[i]);
  for(int i= base; i < (int)n_.sz; ++i)
   for(int c= 0; c < 2; ++c) n_[i].ch[c]= n_[i].ch[c] ? n_[i].ch[c] + off : 0;
  for(int i= g.n_.gc; i; i= int(g.n_[i].sz)) n_.drop(i + off);
  const int gmn= g.mn + off, gl0= g.lr[0] ? g.lr[0] + off : 0, gl1= g.lr[1] ? g.lr[1] + off : 0;
  if(!mn) {
   mn= gmn, lr[0]= gl0, lr[1]= gl1, o[0]= g.o[0], o[1]= g.o[1];
   return;
  }
  y+= n_[lr[0]].s + D(n_[mn].x) * o[0] + n_[gl0].s + D(n_[gmn].x) * g.o[0];
  rem-= o[0] + n_[lr[0]].a + g.o[0] + n_[gl0].a;
  int t= unite(join(lr[0], mn, lr[1]), join(gl0, gmn, gl1));
  std::tie(lr[1], mn)= pop<0>(t), lr[0]= 0, o[0]= 0, o[1]= n_[mn].d;
 }
 template <class Iter> int build(Iter bg, Iter ed) {
  if(bg == ed) return 0;
  auto md= bg + (ed - bg) / 2;
  int t= create(md->first, md->second);
  return n_[t].ch[0]= build(bg, md), n_[t].ch[1]= build(md + 1, ed), update(t), t;
 }
 // ここから inf_convolve のための、木を傾きの軸で扱う道具。木は配列ごと渡す
 // (inf_convolve は、2 つの関数のノードを別々の配列に置いたまま扱う)。
 // 木 t を、左端の傾きから p のところで 2 つに分ける (0 <= p <= a(t))。
 // 戻りは {p より下の部分, p 以上の部分}。節の区間の内側を切るときは、同じ x の節を 2 つに分ける。
 static std::pair<int, int> split_slope(Store& v, int t, T p) {
  if(!t) return {0, 0};
  push_a(v, t);
  const T aL= v[v[t].ch[0]].a;
  if(p <= aL) {
   auto [a, b]= split_slope(v, v[t].ch[0], p);
   return {a, join_a(v, b, t, v[t].ch[1])};
  }
  if(const T aR= aL + v[t].d; p >= aR) {
   auto [a, b]= split_slope(v, v[t].ch[1], p - aR);
   return {join_a(v, v[t].ch[0], t, a), b};
  }
  const T db= p - aL, da= v[t].d - db;
  const int l= v[t].ch[0], r= v[t].ch[1];
  const int u= create_a(v, da, v[t].x);
  v[t].ch[1]= 0, v[t].d= db, update_a(v, t);
  return {join_a(v, l, t, 0), join_a(v, 0, u, r)};
 }
 // 2 つの木を x の順につなぐ。境目の x が同じなら 1 つの節にまとめる。
 static int cat(Store& v, int a, int b) {
  if(!a) return b;
  if(!b) return a;
  auto [a2, ra]= pop_a<1>(v, a);
  int lb= b;
  while(push_a(v, lb), v[lb].ch[0]) lb= v[lb].ch[0];
  if(v[ra].x != v[lb].x) return join_a(v, a2, ra, b);
  auto [b2, lb2]= pop_a<0>(v, b);
  v[ra].d+= v[lb2].d;
  return join_a(v, a2, ra, b2);
 }
 // 同じ傾きの範囲を覆う 2 つの木を、傾きの細かさで切り分けて併合する。答えの節の x は 2 つの和。
 // B の節の区間 [q, q + d] を 1 つ取り、A をその前後で split して、中の A の x に B の x を足す。
 // A は va に、B は vb にある (A の方が大きい)。
 static int merge_pieces(Store& va, int a, Store& vb, int b) {
  if(!b) return a;
  push_a(vb, b);
  const int bl= vb[b].ch[0], br= vb[b].ch[1];
  const T q= vb[bl].a;
  int a0, a1;
  if(q == 0) a0= 0, a1= a;
  else std::tie(a0, a1)= split_slope(va, a, q);
  int am, a2;
  if(va[a1].a == vb[b].d) am= a1, a2= 0;
  else std::tie(am, a2)= split_slope(va, a1, vb[b].d);
  prop_a(va, am, vb[b].x);
  return cat(va, cat(va, merge_pieces(va, a0, vb, bl), am), merge_pieces(va, a2, vb, br));
 }
 // 傾き p より下の部分を切り捨てて、残りの木を返す (p は木の左端の傾きからの相対値)。
 // p が節の区間の内側なら、その節は上の部分だけを残す。新しい節は作らない。
 static int trim_low(Store& v, int t, T p) {
  if(!t) return 0;
  push_a(v, t);
  const T aL= v[v[t].ch[0]].a, aR= aL + v[t].d;
  if(p <= aL) return v[t].ch[0]= trim_low(v, v[t].ch[0], p), update_a(v, t), t;
  if(p >= aR) return trim_low(v, v[t].ch[1], p - aR);
  const int r= v[t].ch[1];
  v[t].d= aR - p, v[t].ch[0]= v[t].ch[1]= 0, update_a(v, t);
  return join_a(v, 0, t, r);
 }
 // 傾き p より上の部分を切り捨てて、残りの木を返す。
 static int trim_high(Store& v, int t, T p) {
  if(!t) return 0;
  push_a(v, t);
  const T aL= v[v[t].ch[0]].a;
  if(p <= aL) return trim_high(v, v[t].ch[0], p);
  if(const T aR= aL + v[t].d; p >= aR) return v[t].ch[1]= trim_high(v, v[t].ch[1], p - aR), update_a(v, t), t;
  const int l= v[t].ch[0];
  v[t].d= p - aL, v[t].ch[0]= v[t].ch[1]= 0, update_a(v, t);
  return join_a(v, l, t, 0);
 }
 // 傾きの範囲 [s0, sR] の木を [lo, hi] に切りそろえる。足りない両端は、定義域の端の x で埋める。
 static int pad_trim(Store& v, int t, T s0, T sR, T lo, T hi, T L, T R) {
  if(s0 > hi) return create_a(v, hi - lo, L);
  if(sR < lo) return create_a(v, hi - lo, R);
  const T cl= std::max(s0, lo), ch= std::min(sR, hi);
  if(cl > s0) t= trim_low(v, t, cl - s0);
  if(ch < sR) t= trim_high(v, t, ch - cl);
  if(lo < s0) t= cat(v, create_a(v, s0 - lo, L), t);
  if(sR < hi) t= cat(v, t, create_a(v, hi - sR, R));
  return t;
 }
 // 木 t の表す関数 f の共役 f*(p)。s0 は左端の傾き、sR は右端の傾き、
 // c は f(x) = c + s0 x + Σ d(x - x_i)_+ の c。p < s0 のときは定義域の左端、
 // p > sR のときは右端で最大になる (その側の定義域が有限のときだけ p がそこへ行く)。
 static D conj_at(Store& v, int t, T s0, T sR, D c, T L, T R, bool b0, bool b1, T p) {
  if(p < s0) return assert(b0), D(p - s0) * L - c;
  if(p > sR) return assert(b1), D(p - s0) * R - c - (D(R) * v[t].a - v[t].s);
  if(p == s0) return -c;  // 左端 (または -inf の外挿) で最大
  if(p == sR) return v[t].s - c;  // 右端 (または +inf の外挿) で最大
  const D a_all= v[t].a, s_all= v[t].s;
  T rel= p - s0, A= 0;
  D S= 0;
  for(int u= t; u;) {
   push_a(v, u);
   const int l= v[u].ch[0];
   if(rel < v[l].a) { u= l; continue; }
   rel-= v[l].a, A+= v[l].a, S+= v[l].s;
   if(rel <= v[u].d) return D(p - s0) * v[u].x - c - (D(v[u].x) * A - S);
   rel-= v[u].d, A+= v[u].d, S+= D(v[u].x) * v[u].d, u= v[u].ch[1];
  }
  return assert(b1), D(p - s0) * R - c - (D(R) * a_all - s_all);
 }
 // 直並列の最小費用流が流量を分けるのに使う内部の口。x での両側の傾きを返す。
 // 定義域の端では、外側の傾きは表現の外挿の傾きになる (呼ぶ側が端を無限として扱う)。
 std::array<T, 2> slope_range(T x) {
  if(!mn) return {rem, rem};
  if(x == n_[mn].x) return {T(rem - o[0]), T(rem + o[1])};
  if(x < n_[mn].x) {
   T ge= 0, gt= 0;
   for(int t= lr[0]; t;) {
    push(t);
    if(lt(n_[t].x, x)) t= n_[t].ch[1];
    else if(lt(x, n_[t].x)) ge+= n_[t].d + n_[n_[t].ch[1]].a, gt+= n_[t].d + n_[n_[t].ch[1]].a, t= n_[t].ch[0];
    else ge+= n_[t].d + n_[n_[t].ch[1]].a, gt+= n_[n_[t].ch[1]].a, t= 0;
   }
   return {T(rem - o[0] - ge), T(rem - o[0] - gt)};
  }
  T le= 0, lt_= 0;
  for(int t= lr[1]; t;) {
   push(t);
   if(lt(x, n_[t].x)) t= n_[t].ch[0];
   else if(lt(n_[t].x, x)) le+= n_[n_[t].ch[0]].a + n_[t].d, lt_+= n_[n_[t].ch[0]].a + n_[t].d, t= n_[t].ch[1];
   else le+= n_[n_[t].ch[0]].a + n_[t].d, lt_+= n_[n_[t].ch[0]].a, t= 0;
  }
  return {T(rem + o[1] + lt_), T(rem + o[1] + le)};
 }
 // 傾き lam のときの、定義域 [lo, hi] での argmin の区間。
 std::array<T, 2> argmin_at(T lam, T lo, T hi) {
  PiecewiseLinearConvex c= *this;
  c.add_inf(false, lo), c.add_inf(true, hi), c.add_linear(-lam);
  return c.argmin();
 }
};
namespace piecewise_linear_convex_internal {
// 直並列の最小費用流が流量を分けるのに使う内部の口。利用者は外から呼ばない。
template <class T> struct Access {
 using PLC= PiecewiseLinearConvex<T>;
 static std::array<T, 2> slope_range(PLC& f, T x) { return f.slope_range(x); }
 static std::array<T, 2> argmin_at(PLC& f, T lam, T lo, T hi) { return f.argmin_at(lam, lo, hi); }
};
}
