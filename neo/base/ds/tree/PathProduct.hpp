#pragma once
#include <cassert>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 今の提出が HeavyLightDecomposition と書いても組めるように、旧い名前の別名も見せる。
#include "neo/base/ds/tree/HeavyLightDecomposition.hpp"
// 木の頂点に値を置き、1 点の代入と、u から v への道の積 (道の順の op、可換でなくてよい) を O(log N) で答える。構造体 M は
// SegmentTree と同じモノイド (using T、static T ti()、static T op(T a, T b))。木は Tree で渡す (中身は写すので、
// 作ったあとに Tree を捨ててよい)。
// Tree の鎖ごとに二分木を組む (中国の競プロで全局平衡二叉树と呼ばれる形で、Library Checker の vertex_set_path_composite の首位
// chaihf の 270199 と同じ組み方)。軽い子を先に配る行きがけ順の位置 vp を作ると、鎖の隣どうしの vp の差は、上の頂点と軽い子の
// 部分木の大きさの和になる。鎖の頂点の優先度を「vp と鎖の次の頂点の vp の xor の最上位 bit」として、優先度の大きい方を根にした
// 位置の順の二分木を組むと、ぶら下がる部分木の大きい頂点ほど根に近くなる。軽い辺で上の鎖へ移ると、入った頂点の重みは下の鎖の
// 全体の大きさ以上なので、鎖の二分木を上がる段数を道に沿って足すと O(log N) に収まる。
// 節は自分の値 v と、部分木の前向きの積 f (位置の小さい順) と後ろ向きの積 b、左の部分木と自分の積 tf と tb を持つ。鎖の頂点 k から
// 鎖の先頭までの積は、k から二分木の根へ上がり、位置が k 以下の祖先の tf か tb を集めて求める。1 点の代入は、二分木の根まで
// 上がりながら節ごとに op を 4 回する。セグメント木 2 本で書く形と比べると、軽い辺を多く通る木では速く、一直線の木で代入が
// 多いと遅い (記録は algo-notes の notes/tree-queries.md)。
template <class M> class PathProduct {
 using T= typename M::T;
 using u64= hld_internal::u64;
 static constexpr bool HEAVY= !std::is_trivially_copyable_v<T> || (sizeof(T) > 16);
 struct Node {
  T v, f, b, tf, tb;
  int l, r, p;
 };
 int n= 0;
 std::vector<Node> nd;           // 位置 + 1 → 節。nd[0] は番兵で、f と b は ti()
 std::vector<unsigned char> pr;  // 位置 + 1 → 優先度
 std::vector<u64> ch;            // 位置 → 鎖の先頭の位置と先頭の親の位置 (Tree と同じ)
 std::vector<int> pos;           // 頂点 → 位置
 std::vector<int> rt;            // 位置 → その位置の頂点が属する木の根の位置 (同じ木かの検査だけに使う)
 [[gnu::always_inline]] void maintain(int u) {
  Node& z= nd[u];
  z.tf= M::op(nd[z.l].f, z.v), z.f= M::op(z.tf, nd[z.r].f);
  z.tb= M::op(z.v, nd[z.l].b), z.b= M::op(nd[z.r].b, z.tb);
 }
 // 鎖の先頭から節 k までの、後ろ向きの積 (k から先頭へ) と前向きの積。
 T bprefix(int k) const {
  T s= M::ti();
  for(int u= k; u; u= nd[u].p)
   if(u <= k) s= M::op(s, nd[u].tb);
  return s;
 }
 T fprefix(int k) const {
  T s= M::ti();
  for(int u= k; u; u= nd[u].p)
   if(u <= k) s= M::op(nd[u].tf, s);
  return s;
 }
 // 同じ鎖の節 [l, r] の、後ろ向きの積 (r から l へ) と前向きの積。l と r から二分木を上がり、出会った節で合わせる。
 // 優先度は祖先ほど大きく、等しいのは右の子だけなので、等しいときは r の側を上げる。
 T brange(int l, int r) const {
  T al= M::ti(), ar= M::ti();
  int u= l, v= r;
  while(u != v) {
   if(pr[u] < pr[v]) {
    if(l <= u) al= M::op(M::op(nd[nd[u].r].b, nd[u].v), al);
    u= nd[u].p;
   } else {
    if(v <= r) ar= M::op(ar, nd[v].tb);
    v= nd[v].p;
   }
  }
  return M::op(M::op(ar, nd[u].v), al);
 }
 T frange(int l, int r) const {
  T al= M::ti(), ar= M::ti();
  int u= l, v= r;
  while(u != v) {
   if(pr[u] < pr[v]) {
    if(l <= u) al= M::op(al, M::op(nd[u].v, nd[nd[u].r].f));
    u= nd[u].p;
   } else {
    if(v <= r) ar= M::op(nd[v].tf, ar);
    v= nd[v].p;
   }
  }
  return M::op(M::op(al, nd[u].v), ar);
 }
 // 演算か写しが重い型 (行列など) のときの道。下の bprefix などで畳むと、鎖ごとに単位元との演算が入るので、先に節の値の番地を集めて、
 // 並べた順に畳む。軽い型では、親をたどる待ち時間と畳む時間が重ならなくなるので使わない。
 // u から v への道の値を、道の順に並ぶ 2 本の列に集める。道の積は op(*A[0], ..., *A[na - 1], *Z[nz - 1], ..., *Z[0]) で、na は 1 以上。
 // 上がる途中の節が要るかどうかは予測できないので、分岐せずに番地を書き、長さだけを進める。単位元の節は集めない。
 struct Parts {
  const T *A[256], *Z[256];
  int na= 0, nz= 0;
 };
 [[gnu::always_inline]] void collect(int u, int v, Parts& c) const {
  assert(rt[pos[u]] == rt[pos[v]]);
  int x= pos[u], y= pos[v];
  u64 a= ch[x], b= ch[y];
  while(hld_internal::head_of(a) != hld_internal::head_of(b)) {
   if(hld_internal::head_of(a) > hld_internal::head_of(b)) {
    for(int k= x + 1, w= k; w; w= nd[w].p) c.A[c.na]= &nd[w].tb, c.na+= w <= k;
    x= hld_internal::up_of(a), a= ch[x];
   } else {
    for(int k= y + 1, w= k; w; w= nd[w].p) c.Z[c.nz]= &nd[w].tf, c.nz+= w <= k;
    y= hld_internal::up_of(b), b= ch[y];
   }
  }
  // 同じ鎖の節 p と q から二分木を上がり、出会った節で合わせる。優先度は祖先ほど大きく、等しいのは右の子だけなので、等しいときは
  // 位置の大きい q の側を上げる。p の側の節では、自分と右の部分木の値が要る。
  if(x >= y) {
   const int l= y + 1, r= x + 1;
   int p= l, q= r;
   while(p != q) {
    if(pr[p] < pr[q]) {
     const Node& z= nd[p];
     c.Z[c.nz]= &z.v, c.nz+= l <= p, c.Z[c.nz]= &nd[z.r].b, c.nz+= (l <= p) & (z.r != 0), p= z.p;
    } else c.A[c.na]= &nd[q].tb, c.na+= q <= r, q= nd[q].p;
   }
   c.A[c.na++]= &nd[p].v;
  } else {
   const int l= x + 1, r= y + 1;
   int p= l, q= r;
   while(p != q) {
    if(pr[p] < pr[q]) {
     const Node& z= nd[p];
     c.A[c.na]= &z.v, c.na+= l <= p, c.A[c.na]= &nd[z.r].f, c.na+= (l <= p) & (z.r != 0), p= z.p;
    } else c.Z[c.nz]= &nd[q].tf, c.nz+= q <= r, q= nd[q].p;
   }
   c.A[c.na++]= &nd[p].v;
  }
 }
 template <class F> void build(const Tree& h, const F& init) {
  n= h.n;
  nd.assign(n + 1, Node{M::ti(), M::ti(), M::ti(), M::ti(), M::ti(), 0, 0, 0});
  pr.assign(n + 1, 0), ch.assign(h.ch_, h.ch_ + n), pos.resize(n), rt.resize(n);
  std::vector<int> sz(n), vp(n), nxt(n);
  for(int v= 0; v < n; ++v) pos[v]= h.pe_[2 * v];
  for(int i= 0; i < n; ++i) {
   const int v= h.vert_[i];
   sz[i]= h.pe_[2 * v + 1] - i;
  }
  // 軽い子を先に配る位置 vp (1 始まり) を、HLD の位置の小さい順 (親が子より前) に決める。HLD の位置では重い子は親のすぐ後ろ。
  for(int i= 0; i < n; ++i) {
   const int hp= hld_internal::head_of(ch[i]), up= hld_internal::up_of(ch[i]);
   rt[i]= hp != i ? rt[i - 1] : up < 0 ? i : rt[up];
   if(hp != i) vp[i]= vp[i - 1] + sz[i - 1] - sz[i];  // 重い子は親の部分木の最後
   else if(up < 0) vp[i]= i + 1;                       // 根は HLD と同じ位置
   else vp[i]= nxt[up], nxt[up]+= sz[i];               // 軽い子は親の次から順に
   nxt[i]= vp[i] + 1;
  }
  // 優先度と、鎖ごとの二分木。節の番号は位置 + 1。鎖の頂点を上から順に、右の背骨を上がりながら差し込む。
  for(int i= 0; i < n; ++i) {
   const int x= i + 1, heavy= sz[i] > 1 ? sz[i + 1] : 0;
   const unsigned a= unsigned(vp[i]), b= unsigned(vp[i] + sz[i] - heavy);
   pr[x]= (unsigned char)(31 - __builtin_clz(a ^ b));
   nd[x].v= init(h.vert_[i]), nd[x].l= nd[x].r= nd[x].p= 0;
   if(hld_internal::head_of(ch[i]) != i) {
    int q= x - 1, l= 0;
    while(q && pr[q] < pr[x]) l= q, q= nd[q].p;
    nd[q].r= x, nd[x].p= q, nd[x].l= l, nd[l].p= x;
   }
  }
  nd[0].l= nd[0].r= nd[0].p= 0;
  // 帰りがけ順に作る。右の子の無い節 x から、位置が x 以下の祖先へ上がりながら作ると、どの節も左右を作り終えてから作られる。
  for(int x= 1; x <= n; ++x)
   if(nd[x].r == 0)
    for(int u= x; u && u <= x; u= nd[u].p) maintain(u);
 }
public:
 PathProduct()= default;
 // a は頂点ごとの値。
 PathProduct(const Tree& h, const std::vector<T>& a) {
  assert(a.size() == h.size());
  build(h, [&](int v) { return a[v]; });
 }
 // 値をすべて ti() にする。
 explicit PathProduct(const Tree& h) {
  build(h, [](int) { return M::ti(); });
 }
 int size() const { return n; }
 T get(int v) const { return nd[pos[v] + 1].v; }
 void set(int v, T x) {
  int u= pos[v] + 1;
  nd[u].v= x;
  for(; u; u= nd[u].p) maintain(u);
 }
 // op(a[u], ..., a[v]) (u から v への道の順)。
 T prod(int u, int v) const {
  if constexpr(HEAVY) {
   Parts c;
   collect(u, v, c);
   T s= *c.A[0];
   for(int i= 1; i < c.na; ++i) s= M::op(s, *c.A[i]);
   if(!c.nz) return s;
   T t= *c.Z[0];
   for(int i= 1; i < c.nz; ++i) t= M::op(*c.Z[i], t);
   return M::op(s, t);
  }
  assert(rt[pos[u]] == rt[pos[v]]);
  int x= pos[u], y= pos[v];
  u64 a= ch[x], b= ch[y];
  T up= M::ti(), dn= M::ti();
  while(hld_internal::head_of(a) != hld_internal::head_of(b)) {
   if(hld_internal::head_of(a) > hld_internal::head_of(b)) up= M::op(up, bprefix(x + 1)), x= hld_internal::up_of(a), a= ch[x];
   else dn= M::op(fprefix(y + 1), dn), y= hld_internal::up_of(b), b= ch[y];
  }
  if(x >= y) up= M::op(up, brange(y + 1, x + 1));
  else dn= M::op(frange(x + 1, y + 1), dn);
  return M::op(up, dn);
 }
 // op(a[u], ..., a[v]) を求めずに、道の順に値を x へ当てた結果を返す。M が static な eval(f, x) を持つときだけ使える。
 // eval(op(f, g), x) = eval(g, eval(f, x)) を仮定し、返す値は M::eval(prod(u, v), x) と同じ。
 // u の側の鎖の頂点は見つけた順に当て、v の側の鎖の接頭辞と最後の鎖の区間の右側は、節の番号を積んでおいて
 // 最後に逆の順で当てる (可換でないモノイドでも道の順が崩れない)。
 template <class X> [[gnu::always_inline]] X prod_eval(int u, int v, X val) const {
  static_assert(Evaluable<M, X>, "prod_eval は M が static な eval(f, x) を持つときだけ");
  if constexpr(HEAVY) {
   Parts c;
   collect(u, v, c);
   for(int i= 0; i < c.na; ++i) val= M::eval(*c.A[i], val);
   while(c.nz) val= M::eval(*c.Z[--c.nz], val);
   return val;
  }
  assert(rt[pos[u]] == rt[pos[v]]);
  int x= pos[u], y= pos[v];
  u64 a= ch[x], b= ch[y];
  int st[256], k= 0;
  while(hld_internal::head_of(a) != hld_internal::head_of(b)) {
   if(hld_internal::head_of(a) > hld_internal::head_of(b)) {
    for(int w= x + 1; w; w= nd[w].p)
     if(w <= x + 1) val= M::eval(nd[w].tb, val);
    x= hld_internal::up_of(a), a= ch[x];
   } else {
    for(int w= y + 1; w; w= nd[w].p)
     if(w <= y + 1) st[k++]= w;
    y= hld_internal::up_of(b), b= ch[y];
   }
  }
  if(x >= y) {
   const int l= y + 1, r= x + 1;
   int p= l, q= r, ls[64], nl= 0;
   while(p != q) {
    if(pr[p] < pr[q]) {
     if(l <= p) ls[nl++]= p;
     p= nd[p].p;
    } else {
     if(q <= r) val= M::eval(nd[q].tb, val);
     q= nd[q].p;
    }
   }
   val= M::eval(nd[p].v, val);
   while(nl--) {
    const int w= ls[nl];
    // eval の鎖を 1 本にするため、2 回の eval を op で 1 つの関数に合成してから当てる。
    val= M::eval(M::op(nd[nd[w].r].b, nd[w].v), val);
   }
  } else {
   const int l= x + 1, r= y + 1;
   int p= l, q= r;
   while(p != q) {
    if(pr[p] < pr[q]) {
     // eval の鎖を 1 本にするため、2 回の eval を op で 1 つの関数に合成してから当てる。
     if(l <= p) val= M::eval(M::op(nd[p].v, nd[nd[p].r].f), val);
     p= nd[p].p;
    } else {
     if(q <= r) st[k++]= q;
     q= nd[q].p;
    }
   }
   val= M::eval(nd[p].v, val);
  }
  while(k) {
   const int w= st[--k];
   val= M::eval(nd[w].tf, val);
  }
  return val;
 }
};
