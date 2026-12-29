#pragma once
#include <algorithm>
#include <cstddef>
#include <memory>
#include <new>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
// 列の重み平衡木。値は葉にだけ持ち、左右の葉の数の比を 4 以下に保つ。join は戻りで外側とつないだ側の釣り合いを見て、
// そのまま・1 回転・2 回転の 3 通りに直す (Blelloch, Ferizovic, Sun "Just Join for Parallel Ordered Sets" の重み平衡の join)。
// split と併合は、重い方の背を下りて join で直す。構造体 M の決まりは SegmentTree と同じで、モノイドは T、ti、op、
// 作用は E、mp、cp (mp は区間の長さを受けてもよい)。M の代わりに int などの型を渡すと値を並べるだけの列になる。REV で反転を
// 選び、可換でないモノイドを反転するときは逆順の積も持つ (M に using commute = void を書くと省く)。
// PERSIST が真なら永続で、どの操作も道の上の節を写して新しい根を作るので、木の値を写せば版の写しになる。永続しないときは節を
// その場で書き換え、木を写すと中身ごと写す (std::vector と同じ)。split、split3、+、+= は中身を移すので、元の木は空になる
// (const の木から作るときは写す)。同じ木をつなぐときは、右の側を写す。
// - 同じ型の木は節の置き場を共有するので、別の木どうしで切り貼りできる。置き場は伸びる配列で、1 MB 以上は 2 MB 境界に置いて
//   huge page を頼む (Linux のみ)。永続では操作のたびに節を新しく作るので、全体の大きさが分かれば reserve で先に取ると、配列を
//   作り直して写す分を省ける (procon-judge の aoj-3024 で、先に取らないと今の Library の 1.17 倍、取ると並んだ)。
// - 永続のときは、pool_empty() が置き場の伸び (前の gc で生きていた節の 2 倍、少なくとも 2^22 個) を知らせ、gc(版の列) が渡した
//   版から届く節に印を付けて置き場の前へ詰め、版の根を書き換える。版どうしで共有する節は共有したまま残り、渡さなかった木は
//   使えなくなる。詰める前の半分より多くが生き残ったとき (版を全部残す使い方など) は、次までの伸びを 4 倍に広げる (procon-judge
//   の yosupo-persistent-queue で、2 倍のままだと gc が時間の半分を占めた)。永続しないときは、split で外れた節と消した葉を使い回すので gc は要らない (pool_empty() は偽を返す)。
// - 遅延の印 (作用と反転) は葉の数の上位 2 bit に置く。区間の積と 1 点の取得は、遅延を配らずに根から合わせて下りるので、永続の
//   ときにも節を写さない。
namespace weight_balanced_tree_internal {
// モノイド、作用、可換の判定は neo/base/core/algebra/concepts.hpp (Monoid、Action、Commutative)。
// 値の型と作用の型は ValueOf と ActionOf から取る。
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
}  // namespace weight_balanced_tree_internal
template <class M, bool REV= false, bool PERSIST= false> class WeightBalancedTree {
 using T= typename ValueOf<M>::type;
 using E= typename ActionOf<M>::type;
 static constexpr bool MO= Monoid<M>, AC= Action<M>;
 static_assert(!ActionMayFail<M>, "WeightBalancedTree does not take an action whose mp returns bool (Segment Tree Beats)");
 static constexpr bool RS= MO && REV && !Commutative<M>;  // 逆順の積も持つ
 static constexpr bool FL= AC || REV;  // 葉の数の上位 bit に遅延の印を置く
 static constexpr unsigned LZ= 0x80000000u, TG= 0x40000000u, SZ= 0x3fffffffu;
 using S= std::conditional_t<MO, T, char>;
 using SR= std::conditional_t<RS, T, char>;
 using EA= std::conditional_t<AC, E, char>;
 struct Node {
  int ch[2];    // 正なら内側の節、負なら葉 (値は nl[-c])
  unsigned sz;  // 葉の数。FL なら上位 2 bit が作用 (LZ) と反転 (TG) の印 (子へ配る分で、自分の sum と rsum には当ててある)
  S sum;
  SR rsum;
  EA laz;
 };
 template <class U> using Vec= std::vector<U, alloc_internal::Alloc<U>>;
 static inline Vec<Node> nm= Vec<Node>(1);  // 0 は空の木
 static inline Vec<T> nl= Vec<T>(1);
 static inline std::vector<int> free_nm, free_nl;
 static inline std::size_t gc_at= std::size_t(1) << 22;
 static unsigned msize(int i) {
  if constexpr(FL) return nm[i].sz & SZ;
  else return nm[i].sz;
 }
 static unsigned size(int i) { return i < 0 ? 1 : msize(i); }
 // 節 i の積。置き場の中を指すので、節や葉を作る前に使い終える。
 static const T& sum(int i) { return i < 0 ? nl[-i] : nm[i].sum; }
 static const T& rsum(int i) {
  if constexpr(RS) return i < 0 ? nl[-i] : nm[i].rsum;
  else return sum(i);
 }
 static int new_node() {
  if constexpr(!PERSIST)
   if(!free_nm.empty()) {
    const int i= free_nm.back();
    free_nm.pop_back();
    return i;
   }
  nm.emplace_back();
  return int(nm.size() - 1);
 }
 static int copy_node(int i) {
  const int j= new_node();
  nm[j]= nm[i];
  return j;
 }
 static int new_leaf(T v) {
  if constexpr(!PERSIST)
   if(!free_nl.empty()) {
    const int i= free_nl.back();
    free_nl.pop_back();
    nl[i]= std::move(v);
    return -i;
   }
  nl.push_back(std::move(v));
  return -int(nl.size() - 1);
 }
 static void release(int c) {
  if constexpr(!PERSIST) {
   if(c > 0) free_nm.push_back(c);
   else if(c < 0) free_nl.push_back(-c);
  }
 }
 // 子から求め直す。SIZE が真なら葉の数も求め直す (印は消えるので、遅延を配ったあとの節だけ)。
 template <bool SIZE= true> static void update(int i) {
  const int l= nm[i].ch[0], r= nm[i].ch[1];
  if constexpr(SIZE) nm[i].sz= size(l) + size(r);
  if constexpr(MO) {
   nm[i].sum= M::op(sum(l), sum(r));
   if constexpr(RS) nm[i].rsum= M::op(rsum(r), rsum(l));
  }
 }
 static void propagate(int i, const E& x) {
  Node& t= nm[i];
  if(t.sz & LZ) M::cp(t.laz, x);
  else t.laz= x;
  t.sz|= LZ;
  if constexpr(MO) {
   apply_action<M>(t.sum, x, int(t.sz & SZ));
   if constexpr(RS) apply_action<M>(t.rsum, x, int(t.sz & SZ));
  }
 }
 static void toggle(int i) {
  Node& t= nm[i];
  if constexpr(RS) std::swap(t.sum, t.rsum);
  std::swap(t.ch[0], t.ch[1]), t.sz^= TG;
 }
 // 子 c へ印 f と作用 lz を配る。永続なら c を写してから当てる。
 static void push_child(int& c, unsigned f, const EA& lz) {
  if(c > 0) {
   if constexpr(PERSIST) c= copy_node(c);
   if constexpr(AC)
    if(f & LZ) propagate(c, lz);
   if constexpr(REV)
    if(f & TG) toggle(c);
  } else if constexpr(AC) {
   if(c < 0 && (f & LZ)) {
    if constexpr(PERSIST) c= new_leaf(nl[-c]);
    apply_action<M>(nl[-c], lz, 1);
   }
  }
 }
 // 節 i の印を子へ配る。i の部分木の表す列は変わらないので、永続でも i 自身はその場で書き換えてよい。
 static void push(int i) {
  if constexpr(FL) {
   const unsigned f= nm[i].sz;
   if(!(f >> 30)) return;
   EA lz{};
   if constexpr(AC) lz= nm[i].laz;
   int l= nm[i].ch[0], r= nm[i].ch[1];
   push_child(l, f, lz), push_child(r, f, lz);
   Node& t= nm[i];
   t.ch[0]= l, t.ch[1]= r, t.sz= f & SZ;
  }
 }
  // 左右の葉の数の比が RATIO 以下か。
 static constexpr unsigned RATIO= 4;
 [[gnu::always_inline]] static bool like(unsigned a, unsigned b) { return a <= b * RATIO && b <= a * RATIO; }
 // a が重い側。R が偽なら a の右の背を下りて b をつなぎ、真なら a の左の背を下りて b をつなぐ。t はつなぎ目に使う節。
 // 戻りでは 3 通りに直す。a の外側とつないだ側が釣り合っていればそのまま、1 回転で新しい両側が釣り合えば 1 回転、
 // どちらでもなければ内側の節の根を新しい根にする 2 回転 (Blelloch ら "Just Join for Parallel Ordered Sets" の重み平衡の join)。
 template <bool R> static int join_(int t, int a, int b) {
  if constexpr(FL) push(a);
  const int outer= nm[a].ch[R];
  int tp;
  if constexpr(R) tp= join(b, t, nm[a].ch[0]);
  else tp= join(nm[a].ch[1], t, b);
  const unsigned os= size(outer), ts= msize(tp);
  if constexpr(PERSIST) a= copy_node(a);
  if(like(os, ts)) return nm[a].ch[!R]= tp, update(a), a;
  const int tl= nm[tp].ch[0], tr= nm[tp].ch[1];
  const unsigned tls= size(tl), trs= size(tr);
  const bool single= R ? (like(trs, os) && like(tls, trs + os)) : (like(os, tls) && like(os + tls, trs));
  if(single) {
   if constexpr(R) nm[a].ch[0]= tr, nm[a].ch[1]= outer;
   else nm[a].ch[0]= outer, nm[a].ch[1]= tl;
   update(a);
   if constexpr(R) nm[tp].ch[1]= a;
   else nm[tp].ch[0]= a;
   update(tp);
   return tp;
  }
  // 2 回転。内側の節 (R が偽なら tl、真なら tr) の根を新しい根にして、その子を両側に振り分ける。
  int m= R ? tr : tl;
  if constexpr(FL) push(m);
  const int ml= nm[m].ch[0], mr= nm[m].ch[1];
  if constexpr(PERSIST) m= copy_node(m);
  if constexpr(R) {
   nm[a].ch[0]= mr, nm[a].ch[1]= outer, update(a);
   nm[tp].ch[0]= tl, nm[tp].ch[1]= ml, update(tp);
   nm[m].ch[0]= tp, nm[m].ch[1]= a, update(m);
  } else {
   nm[a].ch[0]= outer, nm[a].ch[1]= ml, update(a);
   nm[tp].ch[0]= mr, nm[tp].ch[1]= tr, update(tp);
   nm[m].ch[0]= a, nm[m].ch[1]= tp, update(m);
  }
  return m;
 }
 static int join(int l, int t, int r) {
  const unsigned lsz= size(l), rsz= size(r);
  if(!like(lsz, rsz)) return lsz > rsz ? join_<0>(t, l, r) : join_<1>(t, r, l);
  nm[t].ch[0]= l, nm[t].ch[1]= r, update(t);
  return t;
 }
 static int merge(int l, int r) { return !l ? r : !r ? l : join(l, new_node(), r); }
 // 0 < k < size(i) のとき、k の位置で割った左と右と、割れ目にあった節を返す。
 static std::tuple<int, int, int> split_(int i, unsigned k) {
  if constexpr(FL) push(i);
  const int l= nm[i].ch[0], r= nm[i].ch[1];
  const unsigned lsz= size(l);
  if(k == lsz) return {l, i, r};
  if constexpr(PERSIST) i= new_node();
  if(k < lsz) {
   const auto [a, b, c]= split_(l, k);
   return {a, b, join(c, i, r)};
  }
  const auto [a, b, c]= split_(r, k - lsz);
  return {join(l, i, a), b, c};
 }
 static std::pair<int, int> split(int i, unsigned k) {
  if(k == 0) return {0, i};
  if(k >= size(i)) return {i, 0};
  const auto [l, c, r]= split_(i, k);
  release(c);
  return {l, r};
 }
 // i の部分木の列の順の [l, r) の積を、遅延を配らずに求める。fl は祖先から受けた反転の印。
 static T prod_(int i, unsigned l, unsigned r, bool fl) {
  if(i < 0) return nl[-i];
  const unsigned f= nm[i].sz, s= f & SZ;
  if(l == 0 && r == s) return fl ? rsum(i) : sum(i);
  const int a= nm[i].ch[fl], b= nm[i].ch[!fl];
  const bool cf= fl ^ bool(f & TG);
  const unsigned asz= size(a);
  T res;
  if(r <= asz) res= prod_(a, l, r, cf);
  else if(asz <= l) res= prod_(b, l - asz, r - asz, cf);
  else res= M::op(prod_(a, l, asz, cf), prod_(b, 0, r - asz, cf));
  if constexpr(AC)
   if(f & LZ) apply_action<M>(res, nm[i].laz, int(r - l));
  return res;
 }
 // 根から葉まで下り、葉の値に下の節の作用から順に当てる (下の節の作用ほど古い)。
 static T get_(int i, unsigned k) {
  static std::vector<int> ps;
  ps.clear();
  bool fl= false;
  while(i > 0) {
   ps.push_back(i);
   const unsigned f= nm[i].sz;
   const int a= nm[i].ch[fl], b= nm[i].ch[!fl];
   fl^= bool(f & TG);
   const unsigned asz= size(a);
   if(k < asz) i= a;
   else k-= asz, i= b;
  }
  T v= nl[-i];
  if constexpr(AC)
   for(int j= (int)ps.size(); j--;)
    if(nm[ps[j]].sz & LZ) apply_action<M>(v, nm[ps[j]].laz, 1);
  return v;
 }
 static int apply_(int i, unsigned l, unsigned r, const E& x) {
  if(i < 0) {
   if constexpr(PERSIST) i= new_leaf(nl[-i]);
   apply_action<M>(nl[-i], x, 1);
   return i;
  }
  if constexpr(PERSIST) i= copy_node(i);
  if(l == 0 && msize(i) <= r) return propagate(i, x), i;
  push(i);
  int a= nm[i].ch[0], b= nm[i].ch[1];
  const unsigned asz= size(a);
  if(r <= asz) a= apply_(a, l, r, x);
  else if(asz <= l) b= apply_(b, l - asz, r - asz, x);
  else a= apply_(a, l, asz, x), b= apply_(b, 0, r - asz, x);
  nm[i].ch[0]= a, nm[i].ch[1]= b;
  if constexpr(MO) update<false>(i);
  return i;
 }
 // k 番目の葉を f(今の値) にする。道の上の遅延は配ってから下りるので、葉の値は今の値になっている。
 template <class F> static int modify_(int i, unsigned k, const F& f) {
  if(i < 0) {
   T v= f(nl[-i]);
   if constexpr(PERSIST) return new_leaf(std::move(v));
   nl[-i]= std::move(v);
   return i;
  }
  push(i);
  if constexpr(PERSIST) i= copy_node(i);
  int a= nm[i].ch[0], b= nm[i].ch[1];
  const unsigned asz= size(a);
  if(k < asz) a= modify_(a, k, f);
  else b= modify_(b, k - asz, f);
  nm[i].ch[0]= a, nm[i].ch[1]= b;
  if constexpr(MO) update<false>(i);
  return i;
 }
 template <class F> static int build(const F& at, int lo, int hi) {
  if(hi - lo == 1) return new_leaf(at(lo));
  const int m= (lo + hi) / 2;
  const int a= build(at, lo, m), b= build(at, m, hi);
  const int i= new_node();
  nm[i].ch[0]= a, nm[i].ch[1]= b, update(i);
  return i;
 }
 // 置き場に n 個の空きを作る。足りなければ倍に伸ばす (ちょうどの大きさで取ると、小さい木を何本も作るたびに作り直すため)。
 template <class V> static void make_room(V& v, std::size_t n) {
  if(v.capacity() < v.size() + n) v.reserve(std::max(v.size() + n, 2 * v.capacity()));
 }
 // n 個の葉と n - 1 個の節を作るので、先に空きを作ってから組む。
 template <class F> static int build(const F& at, int n) {
  if(!n) return 0;
  make_room(nm, n), make_room(nl, n);
  return build(at, 0, n);
 }
 static void dump_(int i, bool fl, std::vector<T>& out, std::vector<E>& acts) {
  if(i < 0) {
   T v= nl[-i];
   if constexpr(AC)
    for(int j= (int)acts.size(); j--;) apply_action<M>(v, acts[j], 1);
   out.push_back(std::move(v));
   return;
  }
  const unsigned f= nm[i].sz;
  const int a= nm[i].ch[fl], b= nm[i].ch[!fl];
  const bool cf= fl ^ bool(f & TG);
  if constexpr(AC)
   if(f & LZ) acts.push_back(nm[i].laz);
  dump_(a, cf, out, acts), dump_(b, cf, out, acts);
  if constexpr(AC)
   if(f & LZ) acts.pop_back();
 }
 // 渡した根から届く節に印を付け、置き場の前へ詰める。根の番号は書き換える。
 static void gc_roots(const std::vector<int*>& roots) {
  const std::size_t before= nm.size() + nl.size();
  std::vector<char> mi(nm.size()), ml(nl.size());
  std::vector<int> st;
  for(int* r: roots) st.push_back(*r);
  while(!st.empty()) {
   const int c= st.back();
   st.pop_back();
   if(c > 0) {
    if(mi[c]) continue;
    mi[c]= 1, st.push_back(nm[c].ch[0]), st.push_back(nm[c].ch[1]);
   } else if(c < 0) ml[-c]= 1;
  }
  std::vector<int> ni(nm.size()), nj(nl.size());
  int k= 1, kl= 1;
  for(std::size_t i= 1; i < nm.size(); ++i)
   if(mi[i]) ni[i]= k++;
  for(std::size_t i= 1; i < nl.size(); ++i)
   if(ml[i]) nj[i]= kl++;
  auto remap= [&](int c) { return c > 0 ? ni[c] : c < 0 ? -nj[-c] : 0; };
  for(std::size_t i= 1; i < nm.size(); ++i)
   if(mi[i]) {
    Node n= nm[i];
    n.ch[0]= remap(n.ch[0]), n.ch[1]= remap(n.ch[1]);
    nm[ni[i]]= n;
   }
  for(std::size_t i= 1; i < nl.size(); ++i)
   if(ml[i]) nl[nj[i]]= nl[i];
  nm.resize(k), nl.resize(kl);
  free_nm.clear(), free_nl.clear();
  for(int* r: roots) *r= remap(*r);
  const std::size_t live= nm.size() + nl.size();
  gc_at= std::max<std::size_t>(std::size_t(1) << 22, (2 * live > before ? 4 : 2) * live);
 }
 // 部分木を写す (永続しないとき)。
 static int clone(int c) {
  if(!c) return 0;
  if(c < 0) return new_leaf(nl[-c]);
  const int j= new_node();
  nm[j]= nm[c];
  const int a= clone(nm[c].ch[0]), b= clone(nm[c].ch[1]);
  nm[j].ch[0]= a, nm[j].ch[1]= b;
  return j;
 }
 static int clone_tree(int c) {
  if(c) make_room(nm, size(c)), make_room(nl, size(c));
  return clone(c);
 }
 // 部分木の節と葉を置き場に戻す (永続では何もしない。版どうしで節を共有するため)。
 static void drop(int c) {
  if constexpr(!PERSIST) {
   if(c > 0) drop(nm[c].ch[0]), drop(nm[c].ch[1]);
   release(c);
  }
 }
 // 中身を取り出す。永続なら版は残る。永続しないなら s は空になる (const の左辺値は写す)。ほかの型 (std::vector など) は
 // 木にしてから取り出す。
 template <class X> static int take(X&& s) {
  if constexpr(!std::is_same_v<std::remove_cvref_t<X>, WeightBalancedTree>) {
   WeightBalancedTree t(std::forward<X>(s));
   return std::exchange(t.root, 0);
  } else if constexpr(PERSIST) return s.root;
  else if constexpr(std::is_const_v<std::remove_reference_t<X>>) return clone_tree(s.root);
  else return std::exchange(s.root, 0);
 }
 // a の中身のあとに b の中身をつないだ木の根。永続しないとき、a と b が同じ木なら b の側は写す。
 template <class X, class Y> static int joined(X&& a, Y&& b) {
  bool same= false;
  if constexpr(!PERSIST && std::is_same_v<std::remove_cvref_t<Y>, WeightBalancedTree>) same= std::addressof(a) == std::addressof(b);
  const int x= take(std::forward<X>(a));
  const int y= same ? clone_tree(x) : take(std::forward<Y>(b));
  return merge(x, y);
 }
 static std::pair<WeightBalancedTree, WeightBalancedTree> split_of(int rt, int k) {
  const auto [l, r]= split(rt, k);
  return {of(l), of(r)};
 }
 static std::tuple<WeightBalancedTree, WeightBalancedTree, WeightBalancedTree> split3_of(int rt, int a, int b) {
  const auto [tmp, r]= split(rt, b);
  const auto [l, c]= split(tmp, a);
  return {of(l), of(c), of(r)};
 }
 int root= 0;
 static WeightBalancedTree of(int rt) {
  WeightBalancedTree s;
  s.root= rt;
  return s;
 }
public:
 WeightBalancedTree()= default;
 // 永続の木は、根の番号を写すだけで版の写しになる。永続しない木は、写すと中身ごと写し、移すと元は空になる。代入で上書きした
 // 中身の節は置き場に戻す。
 WeightBalancedTree(const WeightBalancedTree&) requires PERSIST= default;
 WeightBalancedTree(WeightBalancedTree&&) requires PERSIST= default;
 WeightBalancedTree& operator=(const WeightBalancedTree&) requires PERSIST= default;
 WeightBalancedTree& operator=(WeightBalancedTree&&) requires PERSIST= default;
 WeightBalancedTree(const WeightBalancedTree& o) requires(!PERSIST): root(clone_tree(o.root)) {}
 WeightBalancedTree(WeightBalancedTree&& o) noexcept requires(!PERSIST): root(std::exchange(o.root, 0)) {}
 WeightBalancedTree& operator=(const WeightBalancedTree& o) requires(!PERSIST) {
  if(this != &o) drop(root), root= clone_tree(o.root);
  return *this;
 }
 WeightBalancedTree& operator=(WeightBalancedTree&& o) noexcept requires(!PERSIST) {
  if(this != &o) drop(root), root= std::exchange(o.root, 0);
  return *this;
 }
 explicit WeightBalancedTree(int n, const T& v= T()) { root= build([&](int) { return v; }, n); }
 WeightBalancedTree(const std::vector<T>& v) { root= build([&](int i) { return v[i]; }, (int)v.size()); }
 template <class It, std::enable_if_t<!std::is_integral_v<It>, int> = 0> WeightBalancedTree(It bg, It ed) {
  const std::vector<T> v(bg, ed);
  root= build([&](int i) { return v[i]; }, (int)v.size());
 }
 // 置き場を節と葉それぞれ n 個ぶん先に取る (配列を作り直して写す分を省く)。
 static void reserve(std::size_t n) { nm.reserve(n), nl.reserve(n); }
 int size() const { return root ? (int)size(root) : 0; }
 bool empty() const { return !root; }
 // 空の列にする。永続しないときは節を置き場に戻す。
 void clear() { drop(root), root= 0; }
 // この型の木を全部捨て、置き場を空にする。前に作った木は使えなくなる。
 static void reset() { nm.resize(1), nl.resize(1), free_nm.clear(), free_nl.clear(), gc_at= std::size_t(1) << 22; }
 // split、split3、+、+= は、永続しないときは中身を移すので、この列 (+ と += は右の列も) は空になる。const の列は写してから
 // 使う。永続の版はどれも残る。
 std::pair<WeightBalancedTree, WeightBalancedTree> split(int k) & { return split_of(take(*this), k); }
 std::pair<WeightBalancedTree, WeightBalancedTree> split(int k) && { return split_of(take(*this), k); }
 std::pair<WeightBalancedTree, WeightBalancedTree> split(int k) const& { return split_of(take(*this), k); }
 std::tuple<WeightBalancedTree, WeightBalancedTree, WeightBalancedTree> split3(int a, int b) & { return split3_of(take(*this), a, b); }
 std::tuple<WeightBalancedTree, WeightBalancedTree, WeightBalancedTree> split3(int a, int b) && { return split3_of(take(*this), a, b); }
 std::tuple<WeightBalancedTree, WeightBalancedTree, WeightBalancedTree> split3(int a, int b) const& { return split3_of(take(*this), a, b); }
 template <class Y> requires std::is_convertible_v<Y&&, WeightBalancedTree>
 WeightBalancedTree& operator+=(Y&& rhs) { return root= joined(*this, std::forward<Y>(rhs)), *this; }
 template <class Y> requires std::is_convertible_v<Y&&, WeightBalancedTree>
 WeightBalancedTree operator+(Y&& rhs) & { return of(joined(*this, std::forward<Y>(rhs))); }
 template <class Y> requires std::is_convertible_v<Y&&, WeightBalancedTree>
 WeightBalancedTree operator+(Y&& rhs) && { return of(joined(*this, std::forward<Y>(rhs))); }
 template <class Y> requires std::is_convertible_v<Y&&, WeightBalancedTree>
 WeightBalancedTree operator+(Y&& rhs) const& { return of(joined(std::as_const(*this), std::forward<Y>(rhs))); }
 void insert(int k, const T& v) {
  const auto [l, r]= split(root, k);
  root= merge(merge(l, new_leaf(v)), r);
 }
 void push_back(const T& v) { root= merge(root, new_leaf(v)); }
 void push_front(const T& v) { root= merge(new_leaf(v), root); }
 T erase(int k) {
  const auto [l, tmp]= split(root, k);
  const auto [t, r]= split(tmp, 1);
  T v= PERSIST ? T(nl[-t]) : T(std::move(nl[-t]));
  release(t);
  root= merge(l, r);
  return v;
 }
 T pop_back() { return erase(size() - 1); }
 T pop_front() { return erase(0); }
 T get(int k) const { return get_(root, k); }
 T operator[](int k) const { return get_(root, k); }
 void set(int k, const T& v) {
  root= modify_(root, k, [&](const T&) { return v; });
 }
 // k 番目を op(今の値, v) にする。
 void mul(int k, const T& v) {
  static_assert(MO, "mul はモノイドがあるときだけ");
  root= modify_(root, k, [&](const T& x) { return M::op(x, v); });
 }
 T prod(int l, int r) const {
  static_assert(MO, "prod はモノイドがあるときだけ");
  if(l >= r) return M::ti();
  return prod_(root, l, r, false);
 }
 T all_prod() const {
  static_assert(MO, "all_prod はモノイドがあるときだけ");
  return root ? sum(root) : M::ti();
 }
 void apply(int l, int r, const E& x) {
  static_assert(AC, "apply は作用があるときだけ");
  if(l < r) root= apply_(root, l, r, x);
 }
 void reverse() {
  static_assert(REV, "reverse は REV のときだけ");
  if(root > 0) {
   if constexpr(PERSIST) root= copy_node(root);
   toggle(root);
  }
 }
 void reverse(int a, int b) {
  static_assert(REV, "reverse は REV のときだけ");
  if(b - a < 2) return;
  const auto [tmp, r]= split(root, b);
  auto [l, c]= split(tmp, a);
  if constexpr(PERSIST) c= copy_node(c);
  toggle(c);
  root= merge(merge(l, c), r);
 }
 std::vector<T> dump() const {
  std::vector<T> out;
  std::vector<E> acts;
  out.reserve(size());
  if(root) dump_(root, false, out, acts);
  return out;
 }
 // 永続のとき、置き場が前の gc のあとに生きていた節の 2 倍 (半分より多くが生き残ったときは 4 倍、少なくとも 2^22 個) まで
 // 伸びたら真。
 static bool pool_empty() { return PERSIST && nm.size() + nl.size() >= gc_at; }
 // 渡した版から届く節だけを残して置き場を詰める。渡さなかった木は使えなくなる。
 static void gc(std::vector<WeightBalancedTree>& vs) {
  std::vector<int*> rs;
  rs.reserve(vs.size());
  for(auto& v: vs) rs.push_back(&v.root);
  gc_roots(rs);
 }
 template <class... Ps> static void gc(WeightBalancedTree& v, Ps&... vs) {
  std::vector<int*> rs{&v.root, &vs.root...};
  gc_roots(rs);
 }
};
