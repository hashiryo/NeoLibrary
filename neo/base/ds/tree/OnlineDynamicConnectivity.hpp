#pragma once
// オンラインの動的連結性。辺の追加と削除、連結性、連結成分の頂点の数と積を、償却 O(log^2 N) で答える。
//   OnlineDynamicConnectivity<M> f(n);
//   int id = f.link(u, v);        // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい
//   f.cut(id);                    // 辺の番号 id の辺を消す。生きている辺を指すこと
//   f.cut(u, v);                  // 生きている辺 (u, v) のうち、最後に link したものを消す。無ければ何もしない
//   int id = f.find_edge(u, v);   // 生きている辺 (u, v) のうち、最後に link したものの番号。無ければ -1
//   bool c = f.connected(u, v);
//   int s = f.size(v);            // v の連結成分の頂点の数
//   int k = f.component_count();  // 連結成分の数
//   bool e = f.is_tree_edge(id);  // 辺の番号 id の辺がいま全域森の辺か
//   M を持つとき: f.set(v, x)、f.get(v)、f.prod(v) (v の成分の積)、f.apply(v, e) (v の成分への作用)
// M は可換なモノイド (T、ti、op) か作用 (T、E、mp、cp) を持つ。M= void のときは連結性と辺の切り貼りだけ。N は 2^21 - 1 まで。
// 算法は Holm、de Lichtenberg、Thorup の段つきの全域森。辺に段を振り、段 k の森には段が k 以上の木の辺を置く。木の辺を
// 切ったら、上の段から順に、小さい側の木の辺と非木辺を 1 段上げながら代わりの辺を探す。段は log N までしか上がらない。
// 探す手間は、次の 2 つで省く。
//   - 段ごとに、非木辺の両端の頂点に辺ごとの乱数を xor で置き、木ごとの xor を持つ。切った片側の xor は、切った所を渡る
//     その段の非木辺の乱数の xor になる。0 ならその段は飛ばす。1 本だけなら、乱数から辺の番号を逆算して、その辺で継ぐ。
//   - 2 本以上あるときも、先に決まった手数だけ、何も書き換えずに探す。見つかれば段を上げない。
// 誤るのは、渡る辺が 2 本以上あるのに xor が偶然 0 か別の辺の乱数になるときだけで、確率は木の辺の cut 1 回あたり
// 2^-64 の (辺の数) 倍ほど。乱数の種は作るたびに時計と this から引き直す。
#include <cassert>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/splitmix64.hpp"
#include "neo/base/ds/hash/HashMap.hpp"

namespace online_dynamic_connectivity_internal {
using u64= unsigned long long;
// 辺の番号と乱数の 1 対 1 の対応。splitmix64 の仕上げは全単射なので、乱数から番号に戻せる。
struct EdgeRandom {
 u64 seed;
 explicit EdgeRandom(const void* self): seed(splitmix64_internal::mix(u64(std::chrono::steady_clock::now().time_since_epoch().count()) ^ u64(reinterpret_cast<std::uintptr_t>(self)))) {}
 u64 of(int id) const { return splitmix64_internal::mix(seed + unsigned(id)); }
 u64 id_of(u64 x) const { return unmix(x) - seed; }
 static constexpr u64 unmix(u64 x) {
  x= (x ^ x >> 31 ^ x >> 62) * 0x319642b2d24d8ec3ull;
  x= (x ^ x >> 27 ^ x >> 54) * 0x96de1b173f119089ull;
  return x ^ x >> 30 ^ x >> 60;
 }
};
static_assert(EdgeRandom::unmix(splitmix64_internal::mix(0x0123456789abcdefull)) == 0x0123456789abcdefull);
// 節が持つ M の値。M= void なら何も持たない。
template <class M, bool= Monoid<M>, bool= Action<M>> struct Value {};
template <class M> struct Value<M, true, false> {
 typename M::T val= M::ti(), sum= M::ti();
};
template <class M> struct Value<M, false, true> {
 typename M::T val{};
 typename M::E laz{};
 bool lazf= false;
};
template <class M> struct Value<M, true, true> {
 typename M::T val= M::ti(), sum= M::ti();
 typename M::E laz{};
 bool lazf= false;
};
// 1 つの段の森。木を、頂点の節 (1 から n) と、辺ごとの 2 つの向きの節 (偶数 a と a + 1) を並べた巡回列にして、splay 木で持つ。
// 部分木の頂点の数、この段の辺の数、この段の非木辺が付いた頂点の数 (21 bit ずつ) と、乱数の xor は群なので、回転では
// 差で直す。こうすると、兄弟の節を読まずに済む。
template <class M> struct Forest {
 static constexpr bool mono= Monoid<M>, dual= Action<M>;
 static_assert(!ActionMayFail<M>, "OnlineDynamicConnectivity does not take an action whose mp returns bool (Segment Tree Beats)");
 static constexpr int HI= 21, MARK= 42;  // agg の中の位置。この段の辺の数と、非木辺が付いた頂点の数
 static constexpr u64 FIELD= (u64(1) << 21) - 1;
 using E= typename ActionOf<M>::type;
 struct alignas(std::is_void_v<M> ? 32 : alignof(Value<M>) < 8 ? 8 : alignof(Value<M>)) Node: Value<M> {
  int ch[2]= {0, 0}, par= 0;
  int id= 0;   // a は辺の番号、a + 1 は 1 つ上の段の森での同じ辺の節
  u64 agg= 0;  // 部分木の数の 3 つ組
  u64 x= 0;    // 部分木の頂点に付いた、この段の非木辺の乱数の xor
 };
 std::vector<Node, alloc_internal::AllocNoInit<Node>> t;
 int n, free_= 0;  // free_ は使い終わった辺の節の列。par でつなぐ
 explicit Forest(int n): t((n + 2) & ~1), n(n) {
  for(int i= 1; i <= n; ++i) t[i].agg= 1;
 }
 int count(int i) const { return int(t[i].agg & FIELD); }
 int field(int i, int s) const { return int(t[i].agg >> s & FIELD); }
 [[gnu::always_inline]] void pull(int i) {
  if constexpr(mono) t[i].sum= M::op(M::op(t[t[i].ch[0]].sum, t[i].val), t[t[i].ch[1]].sum);
 }
 void propagate(int i, const E& e) {
  if constexpr(dual) {
   if(!i) return;
   if(t[i].lazf) M::cp(t[i].laz, e);
   else t[i].laz= e, t[i].lazf= true;
   if(i <= n) apply_action<M>(t[i].val, e, 1);
   if constexpr(mono) apply_action_nonempty<M>(t[i].sum, e, count(i));
  }
 }
 void push(int i) {
  if constexpr(dual)
   if(t[i].lazf) propagate(t[i].ch[0], t[i].laz), propagate(t[i].ch[1], t[i].laz), t[i].lazf= false;
 }
 // 節 i を根まで上げる。i の数は、上がりきった所の木の数 (前の根のもの) になるので、最後に 1 度だけ書く。
 void splay(int i) {
  push(i);
  int p= t[i].par;
  if(!p) return pull(i);
  u64 a= t[i].agg, x= t[i].x;
  for(int g; p; p= g) {
   g= t[p].par;
   if constexpr(dual) push(g), push(p), push(i);
   const u64 ap= t[p].agg, xp= t[p].x;
   const int d= t[p].ch[1] == i;
   if(!g) {
    const int c= t[i].ch[!d];
    t[p].ch[d]= c, t[c].par= p, t[p].par= i, t[i].ch[!d]= p;
    t[p].agg= ap - a + t[c].agg, t[p].x= xp ^ x ^ t[c].x, a= ap, x= xp, pull(p);
    break;
   }
   const u64 ag= t[g].agg, xg= t[g].x;
   const int e= t[g].ch[1] == p, up= t[g].par;
   if(d == e) {
    const int c= t[i].ch[!d], b= t[p].ch[!d];
    t[g].ch[d]= b, t[b].par= g, t[p].ch[d]= c, t[c].par= p, t[p].ch[!d]= g, t[g].par= p, t[i].ch[!d]= p, t[p].par= i;
    t[g].agg= ag - ap + t[b].agg, t[g].x= xg ^ xp ^ t[b].x, t[p].agg= ag - a + t[c].agg, t[p].x= xg ^ x ^ t[c].x, pull(g), pull(p);
   } else {
    const int c= t[i].ch[e], b= t[i].ch[d];
    t[p].ch[d]= c, t[c].par= p, t[g].ch[e]= b, t[b].par= g, t[i].ch[e]= p, t[p].par= i, t[i].ch[d]= g, t[g].par= i;
    t[p].agg= ap - a + t[c].agg, t[p].x= xp ^ x ^ t[c].x, t[g].agg= ag - ap + t[b].agg, t[g].x= xg ^ xp ^ t[b].x, pull(p), pull(g);
   }
   a= ag, x= xg;
   if(up) t[up].ch[t[up].ch[1] == g]= i;
   g= up;
  }
  t[i].par= 0, t[i].agg= a, t[i].x= x, pull(i);
 }
 // 根 i の子 d を切り離して返す。
 int detach(int i, int d) {
  const int c= t[i].ch[d];
  if(!c) return 0;
  return t[i].ch[d]= 0, t[c].par= 0, t[i].agg-= t[c].agg, t[i].x^= t[c].x, c;
 }
 void attach(int i, int d, int c) {
  if(c) t[i].ch[d]= c, t[c].par= i, t[i].agg+= t[c].agg, t[i].x^= t[c].x;
 }
 // 木 l の列の後ろに木 r の列をつなぎ、根を返す。
 int merge(int l, int r) {
  if(!l || !r) return l ? l : r;
  while(t[l].ch[1]) l= t[l].ch[1];
  return splay(l), attach(l, 1, r), pull(l), l;
 }
 bool connected(int i, int j) { return splay(i), i == j || (splay(j), t[i].par); }
 // 節 i を根に出し、数の 3 つ組に d、乱数の xor に x を足す。
 void touch(int i, u64 d, u64 x) { splay(i), t[i].agg+= d, t[i].x^= x; }
 // 根 i の木の中で、s の欄の数を自分で持つ節を 1 つ返す (あること)。
 int find(int i, int s) const {
  for(;;) {
   const int l= t[i].ch[0], r= t[i].ch[1], a= field(l, s);
   if(field(i, s) != a + field(r, s)) return i;
   i= a ? l : r;
  }
 }
 // 辺 id の 2 つの節 (a, a + 1) を取って a を返す。hi はこの段の辺か。
 int arcs(int id, bool hi) {
  int a= free_;
  if(a) free_= t[a].par, t[a]= Node(), t[a + 1]= Node();
  else a= int(t.size()), t.resize(a + 2);
  return t[a].id= id, t[a].agg= u64(hi) << HI, a;
 }
 // 別の木の頂点の節 x と y を、辺の節 a と a + 1 で結ぶ。列 A x B と C y D を A x a y D C (a + 1) B にする。
 void link(int x, int y, int a) {
  splay(x), splay(y);
  const int B= detach(x, 1), C= detach(y, 0), D= detach(y, 1), b= a + 1;
  attach(b, 0, C), attach(b, 1, B), pull(b);
  attach(y, 0, a), attach(y, 1, merge(D, b)), pull(y);
  attach(x, 1, y), pull(x);
 }
 // 節 a と a + 1 の辺を切り、節を返す。
 void cut(int a) {
  splay(a);
  const int P= detach(a, 0), S= detach(a, 1), b= a + 1;  // 列は P a S
  splay(b);
  const bool first= P && (P == b || t[P].par);  // b は P の中にあったか
  const int L= detach(b, 0), R= detach(b, 1);
  first ? merge(L, S) : merge(P, R);
  t[a].par= free_, free_= a;
 }
 // seq の順の列を、釣り合った木に組み直す。agg と x は、節ごとの分に戻してから足し直す。
 void rebuild(const std::vector<int>& seq) {
  own_.resize(seq.size());
  for(std::size_t j= 0; j < seq.size(); ++j) {
   const Node &a= t[seq[j]], &l= t[a.ch[0]], &r= t[a.ch[1]];
   own_[j]= {a.agg - l.agg - r.agg, a.x ^ l.x ^ r.x};
  }
  build(seq, 0, int(seq.size()));
 }
 std::vector<std::pair<u64, u64>> own_;
 int build(const std::vector<int>& seq, int l, int r) {
  if(l >= r) return 0;
  const int m= (l + r) / 2, i= seq[m];
  t[i].ch[0]= t[i].ch[1]= t[i].par= 0, t[i].agg= own_[m].first, t[i].x= own_[m].second;
  return attach(i, 0, build(seq, l, m)), attach(i, 1, build(seq, m + 1, r)), i;
 }
};
}  // namespace online_dynamic_connectivity_internal

template <class M= void> class OnlineDynamicConnectivity {
 using u64= unsigned long long;
 template <class V> using Forest= online_dynamic_connectivity_internal::Forest<V>;
 using T= typename ValueOf<std::conditional_t<std::is_void_v<M>, std::nullptr_t, M>>::type;
 using E= typename ActionOf<M>::type;
 // 段の森と、頂点ごとの、その段の非木辺の双方向の列の先頭。辺 e の端点 s を 2 e + s で表す (無ければ -1)。
 template <class V> struct Level {
  Forest<V> f;
  std::vector<int> head;
  explicit Level(int n): f(n), head(n, -1) {}
 };
 struct Edge {
  int v[2], nx[2], pv[2];
  int node, lv;      // 木の辺なら段 0 の森の節、違えば 0。段 (消した辺は -1)
  int older, newer;  // 同じ端点の組で、前後に link した辺
 };
 static constexpr u64 HI= u64(1) << Forest<void>::HI, MARK= u64(1) << Forest<void>::MARK;
 static constexpr int STEPS= 256;  // 段を上げる前に、書き換えずに探す手数
 int n_, comps_;
 online_dynamic_connectivity_internal::EdgeRandom rnd_;
 Level<M> base_;
 std::deque<Level<void>> up_;  // 段 1 から。段を足しても、ほかの段への参照が切れない
 std::vector<Edge> es_;
 std::vector<int> st_, seq_;
 HashMap<int> last_;  // 端点の組から、最後に link した生きている辺。find_edge を初めて使うときに作る
 bool keyed_= false;
 template <class F> auto on(int k, F f) { return k ? f(up_[k - 1]) : f(base_); }
 static u64 key(int u, int v) { return u < v ? u64(u) << 32 | unsigned(v) : u64(v) << 32 | unsigned(u); }
 void enter(int e) {
  const u64 k= key(es_[e].v[0], es_[e].v[1]);
  const int o= last_.get(k, -1);
  es_[e].older= o, es_[e].newer= -1, last_.set(k, e);
  if(o >= 0) es_[o].newer= e;
 }
 void leave(int e) {
  const int o= es_[e].older, w= es_[e].newer;
  if(o >= 0) es_[o].newer= w;
  if(w >= 0) es_[w].older= o;
  else last_.set(key(es_[e].v[0], es_[e].v[1]), o);
 }
 // 非木辺 e を段 k の列に入れる。
 void insert(int e, int k) {
  es_[e].lv= k;
  on(k, [&](auto& L) {
   for(int s= 0; s < 2; ++s) {
    const int v= es_[e].v[s], o= L.head[v];
    es_[e].pv[s]= -1, es_[e].nx[s]= o, L.head[v]= e * 2 + s;
    if(o >= 0) es_[o >> 1].pv[o & 1]= e * 2 + s;
    L.f.touch(v + 1, o < 0 ? MARK : 0, rnd_.of(e));
   }
  });
 }
 // 非木辺 e を、いまの段の列から外す。
 void erase(int e) {
  on(es_[e].lv, [&](auto& L) {
   for(int s= 0; s < 2; ++s) {
    const int v= es_[e].v[s], a= es_[e].nx[s], b= es_[e].pv[s];
    if(a >= 0) es_[a >> 1].pv[a & 1]= b;
    if(b >= 0) es_[b >> 1].nx[b & 1]= a;
    else L.head[v]= a;
    L.f.touch(v + 1, L.head[v] < 0 ? -MARK : 0, rnd_.of(e));
   }
  });
 }
 // 辺 e を、段 k の木の辺として、段 0 から k の森に入れる。
 void plant(int e, int k) {
  const int u= es_[e].v[0] + 1, v= es_[e].v[1] + 1;
  es_[e].lv= k, --comps_;
  int* at= &es_[e].node;
  for(int j= 0; j <= k; ++j)
   on(j, [&](auto& L) {
    const int a= *at= L.f.arcs(e, j == k);
    L.f.link(u, v, a), at= &L.f.t[a + 1].id;
   });
 }
 // 根 x の木にある段 k の木の辺を、全部 1 段上げる。x の木のどれかの節を返す。
 template <class L> int raise(L& l, int k, int x) {
  auto& f= l.f;
  const int h= f.field(x, f.HI);
  if(!h) return x;
  auto& g= up_[k].f;
  if(h * 8 < f.count(x)) {
   while(f.field(x, f.HI)) {
    f.splay(x= f.find(x, f.HI)), f.t[x].agg-= HI;
    const int e= f.t[x].id, b= g.arcs(e, true);
    g.link(es_[e].v[0] + 1, es_[e].v[1] + 1, b), f.t[x + 1].id= b, es_[e].lv= k + 1;
   }
   return x;
  }
  // 上げる辺が多いときは、上の段の木を、この段の木の列から組み直す (上げたあとは同じ木になる)。
  seq_.clear(), st_.clear();
  for(int i= x; i || !st_.empty(); i= f.t[i].ch[1]) {
   for(; i; i= f.t[i].ch[0]) st_.push_back(i);
   i= st_.back(), st_.pop_back(), f.t[i].agg&= ~(f.FIELD << f.HI);
   int j= i;
   if(i > n_) {
    const int a= i & ~1, e= f.t[a].id;
    if(es_[e].lv == k) es_[e].lv= k + 1, f.t[a + 1].id= g.arcs(e, true);
    j= f.t[a + 1].id + (i & 1);
   }
   seq_.push_back(j);
  }
  return g.rebuild(seq_), x;
 }
 // 根 x の木の頂点に付いた段 k の非木辺を、何も書き換えずに STEPS 手まで調べ、別の木へ出る辺を返す。
 template <class L> int probe(const L& l, int x) {
  const auto& f= l.f;
  int steps= STEPS;
  st_.assign(1, x);
  while(!st_.empty()) {
   const int i= st_.back(), a= f.t[i].ch[0], b= f.t[i].ch[1], fa= f.field(a, f.MARK), fb= f.field(b, f.MARK);
   st_.pop_back();
   if(fa) st_.push_back(a);
   if(fb) st_.push_back(b);
   if(f.field(i, f.MARK) != fa + fb)
    for(int h= l.head[i - 1]; h >= 0; h= es_[h >> 1].nx[h & 1]) {
     int j= es_[h >> 1].v[~h & 1] + 1;
     while(f.t[j].par && --steps > 0) j= f.t[j].par;
     if(--steps < 0) return -1;
     if(j != x) return h >> 1;
    }
   if(--steps < 0) return -1;
  }
  return -1;
 }
 // 段 k の森で、頂点の節 u と v の木をつなぐ段 k の非木辺を探して返す。無ければ -1。
 int search(int k, int u, int v) {
  return on(k, [&](auto& L) {
   auto& f= L.f;
   f.splay(u);
   const u64 r= f.t[u].x;
   if(!r) return -1;
   if(const u64 i= rnd_.id_of(r); i < es_.size() && es_[i].lv == k && !es_[i].node) return int(i);
   f.splay(v);
   int x= f.count(u) <= f.count(v) ? u : v;
   if(const int e= probe(L, x); e >= 0) return e;
   if(int(up_.size()) == k) up_.emplace_back(n_);
   x= raise(L, k, x);
   while(f.splay(x), f.field(x, f.MARK)) {
    x= f.find(x, f.MARK);
    for(int h; (h= L.head[x - 1]) >= 0;) {
     const int e= h >> 1;
     if(!f.connected(x, es_[e].v[~h & 1] + 1)) return e;
     erase(e), insert(e, k + 1);
    }
   }
   return -1;
  });
 }

public:
 explicit OnlineDynamicConnectivity(int n= 0): n_(n), comps_(n), rnd_(this), base_(n) { assert(0 <= n && n < 1 << 21); }
 int size() const { return n_; }
 int component_count() const { return comps_; }
 // 辺の番号 id の辺がいま全域森の辺か。生きている辺を指すこと。
 bool is_tree_edge(int id) const { return es_[id].node; }
 // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい。
 int link(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  const int id= int(es_.size());
  es_.push_back(Edge{{u, v}, {-1, -1}, {-1, -1}, 0, 0, -1, -1});
  if(keyed_) enter(id);
  if(u == v) return id;
  if(base_.f.connected(u + 1, v + 1)) insert(id, 0);
  else plant(id, 0);
  return id;
 }
 // 辺の番号 id の辺を消す。生きている辺を指すこと。
 void cut(int id) {
  assert(0 <= id && id < int(es_.size()) && es_[id].lv >= 0);
  if(keyed_) leave(id);
  const int u= es_[id].v[0] + 1, v= es_[id].v[1] + 1, l= es_[id].lv;
  if(u != v && !es_[id].node) erase(id);
  es_[id].lv= -1;
  if(!es_[id].node) return;
  for(int k= 0, a= es_[id].node; k <= l; ++k) on(k, [&](auto& L) { const int b= L.f.t[a + 1].id; L.f.cut(a), a= b; });
  es_[id].node= 0, ++comps_;
  for(int k= l; k >= 0; --k)
   if(const int e= search(k, u, v); e >= 0) return erase(e), plant(e, k);
 }
 // 生きている辺 (u, v) のうち、最後に link したものの番号。無ければ -1。
 int find_edge(int u, int v) {
  assert(0 <= u && u < n_ && 0 <= v && v < n_);
  if(!keyed_) {
   keyed_= true;
   for(int e= 0; e < int(es_.size()); ++e)
    if(es_[e].lv >= 0) enter(e);
  }
  return last_.get(key(u, v), -1);
 }
 // 生きている辺 (u, v) のうち、最後に link したものを消す。無ければ何もしない。
 void cut(int u, int v) {
  if(const int id= find_edge(u, v); id >= 0) cut(id);
 }
 bool connected(int u, int v) { return base_.f.connected(u + 1, v + 1); }
 // v の連結成分の頂点の数。
 int size(int v) { return base_.f.splay(v + 1), base_.f.count(v + 1); }
 const T& get(int v) { return base_.f.splay(v + 1), base_.f.t[v + 1].val; }
 const T& operator[](int v) { return get(v); }
 void set(int v, const T& x) { base_.f.splay(v + 1), base_.f.t[v + 1].val= x, base_.f.pull(v + 1); }
 // v の連結成分の値の積。
 T prod(int v) {
  static_assert(Monoid<M>, "prod は、M がモノイド (T、ti、op) のときだけ使えます");
  return base_.f.splay(v + 1), base_.f.t[v + 1].sum;
 }
 // v の連結成分の値に e を当てる。
 void apply(int v, const E& e) {
  static_assert(Action<M>, "apply は、M が作用 (T、E、mp、cp) を持つときだけ使えます");
  base_.f.splay(v + 1), base_.f.propagate(v + 1, e), base_.f.push(v + 1);
 }
};
