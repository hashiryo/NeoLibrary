#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/graph/EdgeRange.hpp"
#include "neo/base/ds/graph/adjacency.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 重心分解で、点の値を答える。「p からの距離が l 以上 r 未満の頂点に x を足す」と「頂点 u の値を出す」を
// O(log^2 N) で答える。値は可換群の struct A で受ける (using T、static T ti()、static T op(T, T)、static T inv(T)。
// 可換の印の commute。monoid::Additive<PlusTimes<long long>> がこの形)。
//   ContourAdd<A> ca(n, es);        // es は辺の並び (EdgeRange)。値はすべて ti()
//   ContourAdd<A> ca(n, es, init);  // init[u] が頂点 u の初めの値
//   ContourAdd<A> ca(t);            // 骨格 Tree から (森でもよい)
//   ContourAdd<A> ca(t, init);      // 骨格 Tree と初めの値から
//   ca.add(v, l, r, x);             // v からの距離が [l, r) の頂点に x を足す
//   ca.get(u);                      // 頂点 u の値
// グラフは森でもよい (辺の数は n - 木の数)。重心分解は木ごとに回すので、足した値が届くのは v の木の頂点だけになる。
// 重心分解の部分は、ContourSum.hpp に置いた近傍の出し方 (CsrNeighbors、TreeNeighbors) と CentroidWalk を写して
// 持っている (2 本で同じもの。あとで CentroidDecomposition に切り出すときに 1 つにまとめる)。
// 重心 c ごとに、c の成分の頂点を c からの距離で束ねた列 (区間加算と 1 点取得だけなので差分の Fenwick 木で持つ) と、
// p を含む子成分を c から見た距離で束ねた同じものを持つ。加算は p の重心祖先を回り、全体の列に [l - d, r - d) を +x、
// 子成分の列に同じ区間を -x する。取得は p の重心祖先を回り、両方の列の添字 dist(p, c) を足す (子成分の列には -x が
// 入っているので足すだけでよい)。足した x が残るのは、重心木で p と u の LCA が c のところだけで、そこでは実際の
// 道が c を通るので dist(p, u) = dist(p, c) + dist(c, u) になる。c より上では u が p と同じ子成分に入るので、
// +x と -x が同じ距離で打ち消し合う。
// 記録は、1 段ぶんの (Fenwick の先頭, 長さ) を頂点ごとの固定幅の配列に直接詰める。列の番号から長さと先頭を引く表を
// 経由すると、段ごとの従属した読み込みが増える。記録と Fenwick 木は 1 MB 以上なら 2 MB 境界に置き、Linux では
// huge page を頼んで触る前に用意させる (alloc.hpp の AllocPopulate を使う。記録には頂点ごとの枠のうち使わない所が
// あり、触った所だけでは 2 MB のまとまりに畳めないため)。Fenwick 木は、reserve の枠を抱えず、使う大きさちょうどで
// 確保し直す (使わない所まで用意すると、その分だけ 2 MB のまとまりが減る)。
// 計算量は構築 O(N log N)、加算と取得が O(log^2 N)。
namespace contour_add_internal {
template <class T> using Vec= std::vector<T, alloc_internal::AllocPopulate<T>>;
// ここから CentroidWalk の終わりまでが、あとで CentroidDecomposition という別の部品に切り出すまとまり。
// 中身は ContourSum.hpp の同じ名前のものと同じ (2 本で写しを持っている)。切り出すときは、どちらかの
// まとまりをそのまま移し、CentroidWalk の visit (重心と、処理した成分の頂点と距離) を受ける口にする。
// 近傍の出し方 (1)。辺の並びから組んだ CSR から、u の近傍を f(v) で 1 つずつ呼ぶ。
struct CsrNeighbors {
 const int* st;
 const int* to;
 template <class F> [[gnu::always_inline]] void operator()(int u, const F& f) const {
  for(int e= st[u]; e < st[u + 1]; ++e) f(to[e]);
 }
};
// 近傍の出し方 (2)。骨格 Tree の子の CSR と親を借りる。
struct TreeNeighbors {
 const Tree& t;
 template <class F> [[gnu::always_inline]] void operator()(int u, const F& f) const {
  for(const int v: t.children(u)) f(v);
  const int p= t.parent(u);
  if(p >= 0) f(p);
 }
};
// 重心分解の骨格。森でもよい。成分を 1 つ処理するたびに visit(c, pc) を呼ぶ。c は成分の重心、pc は c の
// 重心木の親 (成分を切り出したときに取り除いた重心。森の根の成分では -1)。処理した成分の頂点と距離はメンバに
// 残り、次の visit まで有効。
//   comp  : 成分の頂点。成分の根 r が先頭で、親が子より先に並ぶ。
//   comp2 : comp を重心 c から近い順に並べたもの。
//   dist  : 添字を頂点にして、r からの距離。
//   distc : 添字を頂点にして、c からの距離。
//   first : 添字を頂点にして、c からその頂点への道で c の次に来る頂点 (c 自身は -1)。c を取り除いてできる
//           子成分の番号の代わりになる。
//   maxd  : r からの最大距離。maxdc は c からの最大距離。
template <class NB> class CentroidWalk {
 const NB nb;
 const int n;
 std::vector<char> removed;
 std::vector<int> par, sz, par2;
 std::vector<std::pair<int, int>> stk;  // (成分の根, 親の重心)
public:
 std::vector<int> comp, comp2, dist, distc, first;
 int maxd= 0, maxdc= 0;
 CentroidWalk(const NB& nb_, int n_):
     nb(nb_), n(n_), removed(n, 0), par(n, -1), sz(n, 0), par2(n, -1), dist(n, 0), distc(n, 0), first(n, -1) {}
 template <class Visit> void run(const Visit& visit) {
  // まだ取り除いていない頂点は、どれも手を付けていない成分に属す。木が 1 本なら s = 0 の成分だけになる。
  for(int s= 0; s < n; ++s) {
   if(removed[s]) continue;
   stk.push_back({s, -1});
   while(!stk.empty()) {
    const int r= stk.back().first, pc= stk.back().second;
    stk.pop_back();
    // 成分を集め、根 r からの距離も出す。親の重心からは r を経由するので +1 になる。
    comp.clear();
    comp.push_back(r);
    par[r]= -1;
    dist[r]= 0;
    maxd= 0;
    for(std::size_t i= 0; i < comp.size(); ++i) {
     const int u= comp[i];
     nb(u, [&](int v) {
      if(removed[v] || v == par[u]) return;
      par[v]= u;
      dist[v]= dist[u] + 1;
      if(dist[v] > maxd) maxd= dist[v];
      comp.push_back(v);
     });
    }
    const int total= (int)comp.size();
    // 部分木の大きさ。comp は親が先に並ぶので、逆順で足せる。
    for(int i= total - 1; i >= 0; --i) {
     const int u= comp[i];
     int s= 1;
     nb(u, [&](int v) {
      if(!removed[v] && par[v] == u) s+= sz[v];
     });
     sz[u]= s;
    }
    // 重心。どの隣を切っても残りが半分以下になる頂点。
    int c= r;
    for(int i= 0; i < total; ++i) {
     const int u= comp[i];
     int mx= total - sz[u];
     nb(u, [&](int v) {
      if(!removed[v] && par[v] == u && sz[v] > mx) mx= sz[v];
     });
     if(mx * 2 <= total) {
      c= u;
      break;
     }
    }
    // c からの距離。ついでに c からの最大距離を出す。
    comp2.clear();
    comp2.push_back(c);
    par2[c]= -1;
    distc[c]= 0;
    first[c]= -1;
    maxdc= 0;
    for(std::size_t i= 0; i < comp2.size(); ++i) {
     const int u= comp2[i];
     nb(u, [&](int v) {
      if(removed[v] || v == par2[u]) return;
      par2[v]= u;
      distc[v]= distc[u] + 1;
      first[v]= (u == c) ? v : first[u];
      if(distc[v] > maxdc) maxdc= distc[v];
      comp2.push_back(v);
     });
    }
    visit(c, pc);
    removed[c]= 1;
    nb(c, [&](int v) {
     if(!removed[v]) stk.push_back({v, c});
    });
   }
  }
 }
};
}  // namespace contour_add_internal
template <class A> class ContourAdd {
 static_assert(Group<A>, "ContourAdd の A は群 (T、ti、op、inv) を渡す");
 static_assert(Commutative<A>, "ContourAdd の A は可換な群を渡す (op の順を入れ替えてよい)");
 using T= typename A::T;
 // 頂点 1 つ、重心祖先 1 つぶんの記録 (20 byte)。重心の列と子成分の列を直接持つ。
 struct Rec {
  int fbase, flen;  // 重心の列 (距離を添字にする差分の Fenwick 木)
  int gbase, glen;  // p を含む子成分の列。p 自身が重心なら glen = 0
  int dist;         // dist(p, 重心)。両方の列の添字になる
 };
 int n= 0, stride= 0;
 CSR<int> adj;
 std::vector<int> rec_cnt;  // 頂点ごとの重心祖先の数
 contour_add_internal::Vec<Rec> recs;  // n * stride
 contour_add_internal::Vec<T> fw;
 std::vector<T> base;  // 初めの値。空ならすべて ti()
 // 重心分解の visit。列は 0..n-1 を重心、n.. を子成分の番号にして、長さだけ先に決める。組んだ列は tmp に置き、
 // 呼び出し側が使う大きさちょうどで fw に写す。
 template <class NB> void build(const NB& nb, std::vector<T>& tmp) {
  std::vector<int> child_seq(n, -1);
  std::vector<int> child_base(std::size_t(2) * n), child_len(std::size_t(2) * n);
  int nseq= n;
  contour_add_internal::CentroidWalk<NB> walk(nb, n);
  walk.run([&](int c, int) {
   const std::vector<int>& comp2= walk.comp2;
   const int* distc= walk.distc.data();
   const int* first= walk.first.data();
   // comp2 は c から近い順なので、先頭の次から並ぶ距離 1 の頂点が子成分の根で、その並びが子成分の番号の並びになる。
   int k= 1;
   while(k < (int)comp2.size() && distc[comp2[k]] == 1) {
    const int s= nseq++;
    child_seq[comp2[k]]= s;
    child_len[s]= 1;
    child_base[s]= 0;
    ++k;
   }
   // 子成分ごとの列の長さ (最大距離 + 1)。根 (距離 1) の分で 2 以上になる。
   for(std::size_t i= 1; i < comp2.size(); ++i) {
    const int s= child_seq[first[comp2[i]]];
    if(distc[comp2[i]] + 1 > child_len[s]) child_len[s]= distc[comp2[i]] + 1;
   }
   // 重心の列の枠。距離 0..maxdc に 1 起点で対応する。
   const int fbase= (int)tmp.size(), flen= walk.maxdc + 1;
   tmp.resize(tmp.size() + flen + 1, A::ti());
   // 子成分の列の枠。
   for(int i= 1; i < k; ++i) {
    const int s= child_seq[comp2[i]];
    child_base[s]= (int)tmp.size();
    tmp.resize(tmp.size() + child_len[s] + 1, A::ti());
   }
   for(std::size_t i= 0; i < comp2.size(); ++i) {
    const int u= comp2[i];
    Rec& rc= recs[std::size_t(u) * stride + rec_cnt[u]++];
    rc.fbase= fbase;
    rc.flen= flen;
    if(u == c) {
     rc.gbase= 0;
     rc.glen= 0;
    } else {
     const int s= child_seq[first[u]];
     rc.gbase= child_base[s];
     rc.glen= child_len[s];
    }
    rc.dist= distc[u];
   }
  });
 }
 void init_recs() {
  // 重心分解の深さは log2(n) + 1 以下なので、その分の枠を頂点ごとに取る。
  stride= 1;
  while((std::size_t(1) << stride) < std::size_t(n)) ++stride;
  ++stride;
  rec_cnt.assign(n, 0);
  recs.resize(std::size_t(n) * stride);
 }
 template <EdgeRange Es> void build_from(int n_, const Es& es, const std::vector<T>* init) {
  n= n_;
  adj= adjacency_vertex(n, es, Dir::both);
  if(init) base.assign(init->begin(), init->end());
  if(n <= 0) return;
  init_recs();
  // Fenwick 木は、まず普通の列に組んでから、ちょうどの大きさで確保し直して写す。reserve の枠をそのまま
  // 抱えると、使わない 2 MB のまとまりまで用意することになり、huge page の効きが提出より落ちる。
  std::vector<T> tmp;
  tmp.reserve(std::size_t(n) * 40);
  build(contour_add_internal::CsrNeighbors{adj.start.data(), adj.dat.data()}, tmp);
  fw.assign(tmp.begin(), tmp.end());
 }
 // 骨格 Tree から作る。隣接は骨格の親と子から借り、組まない。
 void build_from(const Tree& t, const std::vector<T>* init) {
  n= int(t.size());
  if(init) base.assign(init->begin(), init->end());
  if(n <= 0) return;
  init_recs();
  std::vector<T> tmp;
  tmp.reserve(std::size_t(n) * 40);
  build(contour_add_internal::TreeNeighbors{t}, tmp);
  fw.assign(tmp.begin(), tmp.end());
 }
 // 列の位置 pos (0 起点) に x を足す。pos が列の長さ以上なら何もしない。
 [[gnu::always_inline]] static void bit_add(T* b, int len, int pos, T x) {
  for(int i= pos + 1; i <= len; i+= i & -i) b[i]= A::op(b[i], x);
 }
 // 列の [0, pos] の和。
 [[gnu::always_inline]] static T bit_sum(const T* b, int pos) {
  T s= A::ti();
  for(int i= pos + 1; i > 0; i-= i & -i) s= A::op(s, b[i]);
  return s;
 }
public:
 ContourAdd()= default;
 // 辺の並びから作る。値はすべて ti()。森でもよい。
 template <EdgeRange Es> ContourAdd(int n_, const Es& es) { build_from(n_, es, nullptr); }
 // 頂点ごとの初めの値 a を持たせて作る。
 template <EdgeRange Es> ContourAdd(int n_, const Es& es, const std::vector<T>& a) {
  assert(std::size_t(n_) == a.size());
  build_from(n_, es, &a);
 }
 // 骨格 Tree から作る。値はすべて ti()。
 explicit ContourAdd(const Tree& t) { build_from(t, nullptr); }
 // 骨格 Tree と、頂点ごとの初めの値 a から作る。
 ContourAdd(const Tree& t, const std::vector<T>& a) {
  assert(t.size() == a.size());
  build_from(t, &a);
 }
 int size() const { return n; }
 // 頂点 v からの距離が [l, r) の頂点に x を足す。
 [[gnu::always_inline]] void add(int v, int l, int r, T x) {
  const Rec* rp= recs.data() + std::size_t(v) * stride;
  const int cnt= rec_cnt[v];
  T* d= fw.data();
  for(int k= 0; k < cnt; ++k) {
   const Rec& q= rp[k];
   int lo= l - q.dist, hi= r - q.dist;
   if(lo < 0) lo= 0;
   if(hi > q.flen) hi= q.flen;
   if(lo >= hi) continue;
   bit_add(d + q.fbase, q.flen, lo, x);
   bit_add(d + q.fbase, q.flen, hi, A::inv(x));
   if(q.glen != 0) {
    bit_add(d + q.gbase, q.glen, lo, A::inv(x));
    bit_add(d + q.gbase, q.glen, hi, x);
   }
  }
 }
 // 頂点 u の値。
 [[gnu::always_inline]] T get(int u) const {
  const Rec* rp= recs.data() + std::size_t(u) * stride;
  const int cnt= rec_cnt[u];
  const T* d= fw.data();
  T v= base.empty() ? A::ti() : base[u];
  for(int k= 0; k < cnt; ++k) {
   const Rec& q= rp[k];
   v= A::op(v, bit_sum(d + q.fbase, q.dist));
   if(q.glen != 0) v= A::op(v, bit_sum(d + q.gbase, q.dist));
  }
  return v;
 }
};
