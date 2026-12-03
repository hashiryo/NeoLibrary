#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#ifdef __linux__
#include <sys/mman.h>
#endif
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/graph/EdgeRange.hpp"
#include "neo/base/ds/graph/adjacency.hpp"
// 重心分解で、点の値を答える。「p からの距離が l 以上 r 未満の頂点に x を足す」と「頂点 u の値を出す」を
// O(log^2 N) で答える。値は可換群の struct A で受ける (using T、static T ti()、static T op(T, T)、static T inv(T)。
// 可換の印の commute。monoid::Additive<PlusTimes<long long>> がこの形)。
//   ContourAdd<A> ca(n, es);        // es は辺の並び (EdgeRange)。値はすべて ti()
//   ContourAdd<A> ca(n, es, init);  // init[u] が頂点 u の初めの値
//   ca.add(v, l, r, x);             // v からの距離が [l, r) の頂点に x を足す
//   ca.get(u);                      // 頂点 u の値
// 重心 c ごとに、c の成分の頂点を c からの距離で束ねた列 (区間加算と 1 点取得だけなので差分の Fenwick 木で持つ) と、
// p を含む子成分を c から見た距離で束ねた同じものを持つ。加算は p の重心祖先を回り、全体の列に [l - d, r - d) を +x、
// 子成分の列に同じ区間を -x する。取得は p の重心祖先を回り、両方の列の添字 dist(p, c) を足す (子成分の列には -x が
// 入っているので足すだけでよい)。足した x が残るのは、重心木で p と u の LCA が c のところだけで、そこでは実際の
// 道が c を通るので dist(p, u) = dist(p, c) + dist(c, u) になる。c より上では u が p と同じ子成分に入るので、
// +x と -x が同じ距離で打ち消し合う。
// 記録は、1 段ぶんの (Fenwick の先頭, 長さ) を頂点ごとの固定幅の配列に直接詰める。列の番号から長さと先頭を引く表を
// 経由すると、段ごとの従属した読み込みが増える。記録と Fenwick 木は 1 MB 以上なら 2 MB 境界に置き、Linux では
// huge page を頼んで触る前に用意させる (alloc.hpp の AllocNoInit に MADV_POPULATE_WRITE を足した確保を使う。
// 記録には頂点ごとの枠のうち使わない所があり、触った所だけでは 2 MB のまとまりに畳めないため)。
// 計算量は構築 O(N log N)、加算と取得が O(log^2 N)。
namespace contour_add_internal {
// alloc.hpp の AllocNoInit の確保に、Linux では MADV_POPULATE_WRITE (23) まで足す。触る前にページを用意させる。
template <class T> struct AllocPopulate: alloc_internal::AllocNoInit<T> {
 using value_type= T;
 template <class U> struct rebind {
  using other= AllocPopulate<U>;
 };
 AllocPopulate()= default;
 template <class U> AllocPopulate(const AllocPopulate<U>&) {}
 T* allocate(std::size_t n) {
  T* p= alloc_internal::AllocNoInit<T>::allocate(n);
#ifdef __linux__
  const std::size_t bytes= n * sizeof(T);
  if(bytes >= (std::size_t(1) << 20)) {
   constexpr std::size_t H= std::size_t(1) << 21;
   const std::size_t len= (bytes + H - 1) & ~(H - 1);
   madvise(p, len, 23);  // MADV_POPULATE_WRITE (Linux 5.14 以降。古い kernel では EINVAL で無視される)
  }
#endif
  return p;
 }
 template <class U> bool operator==(const AllocPopulate<U>&) const { return true; }
};
template <class T> using Vec= std::vector<T, AllocPopulate<T>>;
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
 // 重心分解。列は 0..n-1 を重心、n.. を子成分の番号にして、長さだけ先に決める。
 void build() {
  const int* st= adj.start.data(), *to= adj.dat.data();
  std::vector<char> removed(n, 0);
  std::vector<int> par(n, -1), sz(n, 0), par2(n, -1), distc(n, 0);
  std::vector<int> child(n, -1), child_seq(n, -1);
  std::vector<int> comp, comp2;
  std::vector<int> child_base(std::size_t(2) * n), child_len(std::size_t(2) * n);
  int nseq= n;
  std::vector<int> stk;
  stk.push_back(0);
  while(!stk.empty()) {
   const int r= stk.back();
   stk.pop_back();
   // 成分を集める。ついでに r を根とする親子関係も入れる。
   comp.clear();
   comp.push_back(r);
   par[r]= -1;
   for(std::size_t i= 0; i < comp.size(); ++i) {
    const int u= comp[i];
    for(int e= st[u]; e < st[u + 1]; ++e) {
     const int v= to[e];
     if(removed[v] || v == par[u]) continue;
     par[v]= u;
     comp.push_back(v);
    }
   }
   const int total= (int)comp.size();
   // 部分木の大きさ。comp は親が先に並ぶので、逆順で足せる。
   for(int i= total - 1; i >= 0; --i) {
    const int u= comp[i];
    int s= 1;
    for(int e= st[u]; e < st[u + 1]; ++e) {
     const int v= to[e];
     if(!removed[v] && par[v] == u) s+= sz[v];
    }
    sz[u]= s;
   }
   // 重心。どの隣を切っても残りが半分以下になる頂点。
   int c= r;
   for(int i= 0; i < total; ++i) {
    const int u= comp[i];
    int mx= total - sz[u];
    for(int e= st[u]; e < st[u + 1]; ++e) {
     const int v= to[e];
     if(!removed[v] && par[v] == u && sz[v] > mx) mx= sz[v];
    }
    if(mx * 2 <= total) {
     c= u;
     break;
    }
   }
   // c からの BFS。距離と、どの子成分に入るかを振る。
   comp2.clear();
   comp2.push_back(c);
   par2[c]= -1;
   distc[c]= 0;
   child[c]= -1;
   for(int e= st[c]; e < st[c + 1]; ++e) {
    const int v= to[e];
    if(removed[v]) continue;
    child_seq[v]= nseq++;
    child_len[child_seq[v]]= 1;
    child_base[child_seq[v]]= 0;
   }
   int maxdc= 0;
   for(std::size_t i= 0; i < comp2.size(); ++i) {
    const int u= comp2[i];
    for(int e= st[u]; e < st[u + 1]; ++e) {
     const int v= to[e];
     if(removed[v] || v == par2[u]) continue;
     par2[v]= u;
     distc[v]= distc[u] + 1;
     child[v]= (u == c) ? v : child[u];
     if(distc[v] > maxdc) maxdc= distc[v];
     const int s= child_seq[child[v]];
     if(distc[v] + 1 > child_len[s]) child_len[s]= distc[v] + 1;
     comp2.push_back(v);
    }
   }
   // 重心の列の枠。距離 0..maxdc に 1 起点で対応する。
   const int fbase= (int)fw.size(), flen= maxdc + 1;
   fw.resize(fw.size() + flen + 1, A::ti());
   // 子成分の列の枠。
   for(int e= st[c]; e < st[c + 1]; ++e) {
    const int v= to[e];
    if(removed[v]) continue;
    const int s= child_seq[v];
    child_base[s]= (int)fw.size();
    fw.resize(fw.size() + child_len[s] + 1, A::ti());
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
     const int s= child_seq[child[u]];
     rc.gbase= child_base[s];
     rc.glen= child_len[s];
    }
    rc.dist= distc[u];
   }
   removed[c]= 1;
   for(int e= st[c]; e < st[c + 1]; ++e) {
    const int v= to[e];
    if(!removed[v]) stk.push_back(v);
   }
  }
 }
 template <EdgeRange Es> void build_from(int n_, const Es& es, const std::vector<T>* init) {
  n= n_;
  adj= adjacency_vertex(n, es, Dir::both);
  if(init) base.assign(init->begin(), init->end());
  if(n <= 0) return;
  // 重心分解の深さは log2(n) + 1 以下なので、その分の枠を頂点ごとに取る。
  stride= 1;
  while((std::size_t(1) << stride) < std::size_t(n)) ++stride;
  ++stride;
  rec_cnt.assign(n, 0);
  recs.resize(std::size_t(n) * stride);
  fw.clear(), fw.reserve(std::size_t(n) * 40);
  build();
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
 // 辺の並びから作る。値はすべて ti()。
 template <EdgeRange Es> ContourAdd(int n_, const Es& es) { build_from(n_, es, nullptr); }
 // 頂点ごとの初めの値 a を持たせて作る。
 template <EdgeRange Es> ContourAdd(int n_, const Es& es, const std::vector<T>& a) {
  assert(std::size_t(n_) == a.size());
  build_from(n_, es, &a);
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
