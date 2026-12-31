#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/range/segtree/Group.hpp"
// セグメント木。構造体 M でモノイドと作用を渡す (今の Library の SegmentTree と同じ決まり)。
//   モノイド: using T、static T ti() (単位元)、static T op(T a, T b)
//   作用:     using E、static void mp(T& v, E x) か mp(T& v, E x, int len) (len は区間の長さ)、
//             static void cp(E& pre, E suf) (pre を先に、suf をあとに当てる合成を pre に書く)
//   eval:     static X eval(const T& f, const X& x) (prod_eval で使う。M が eval を持つときだけ prod_eval を使える)
//   mp が bool を返す形は Beats で、偽なら子へ下りて作り直す (葉では必ず真を返すこと)。
// モノイドだけなら点の更新と区間の積、両方あれば遅延セグ木、作用だけなら双対セグ木になる。
// neo/base/ds/range/segtree/ の標準の構造体 (monoid::Sum など) を渡すと、そのヘッダが中身を速い形に替える。
// ここにあるのは、それ以外の構造体を受ける二分木の汎用の形 (inv と commute を持つ可換な群は segtree/Group.hpp の 8 分の接頭辞積の木になる)。大きさは 2 の冪に揃え、ACL と同じ非再帰で書く。
// 区間の積は、値が算術型なら覆う節へ countr_zero で飛んで左右の鎖を交互に畳み、それ以外は覆う節の番号を分岐なしで
// 集めてから左と右の 2 本の鎖で畳む。作用が残っているかは別の配列の印で持つので、作用の型に恒等元は要らない。
namespace segment_tree_internal {
// モノイドと作用の判定は neo/base/core/algebra/concepts.hpp (Monoid、Action)。作用の型は ActionOf から取る。
// どちらでもよい構造は、1 つの concept にしてから見る (足りないメンバをコンパイラが両方の理由で出す)。
template <class M> concept monoid_or_action= Monoid<M> || Action<M>;
// 確保は neo/base/core/util/alloc.hpp の Alloc を使う。永続のセグメント木などが古い名前で書いているので、別名を残す。
template <class T, std::size_t OFF= 0> using Alloc= alloc_internal::Alloc<T, OFF>;
template <class T> using Vec= std::vector<T, Alloc<T>>;
// 同じ添字で引く 2 本目の配列 (遅延の lz と印) は、先頭を 2 KB と 64 byte ずらす。どちらも 2 MB 境界から始めると、要素が
// 同じ大きさなら d[k] と lz[k] の番地の下位 21 bit がいつもそろい、Xeon 6975P-C で 2 割遅かった
// (procon-judge の self-segtree-range-assign-range-sum、ずらすと 132 ms が 108 ms)。
inline constexpr std::size_t STAGGER= 2048 + 64;
template <class T> using VecS= std::vector<T, alloc_internal::Alloc<T, STAGGER>>;
// 作用が残っているかの印。unsigned char の配列だと、印を書くたびに gcc がほかのメンバと重なりうるとみなして、配列の
// 先頭や大きさを読み直す (char の型はどの型とも重なりうる決まり)。bool を下に持つ enum なら重ならない。
enum class Flag: bool { off, on };
template <class M> class Generic {
 using T= typename M::T;
 using E= typename ActionOf<M>::type;
 // 小さい作用は値で渡す。参照で渡すと、子の lz への書き込みと重なりうるとみなされて、書くたびに読み直しが入る。
 using Ea= std::conditional_t<std::is_trivially_copyable_v<E> && sizeof(E) <= 32, E, const E&>;
 static constexpr bool MO= Monoid<M>, AC= Action<M>;
 // mp が bool を返す (Beats) か
 static constexpr bool BEATS= ActionMayFail<M>;
 static_assert(monoid_or_action<M>, "M にはモノイド (T, ti, op) か作用 (T, E, mp, cp) が要る");
 int n= 0, lg= 0, sz= 1;
 bool acted= false;  // 作り直したあとに apply をしたか
 Vec<T> d;  // モノイドがあれば節 1..2sz-1 の値、作用だけなら葉の値 (sz 個)
 VecS<E> lz;
 VecS<Flag> fl;
 // 作用の当て方は neo/base/core/algebra/concepts.hpp の apply_action (mp の 4 つの形) にそろえる。
 // 子の添字は 2k と 2k | 1 と書く。2k + 1 と書くと gcc が 2 つの子を 16 byte の 1 回の読み込みにまとめ、直前の段で
 // 8 byte で書いた子から値を受け取れずに、書き込みが終わるまで段ごとに待つ (procon-judge の self-segtree-point-set-range-min)。
 void update(int k) { d[k]= M::op(d[k << 1], d[k << 1 | 1]); }
 // 節 k (長さ len) に作用 x を当てる。印は分岐の外で書く。印で分けて書くと、子の印の有無で決まる予測しにくい分岐が
 // 子ごとに残る。cp が代入 (pre = suf) なら、両方の枝が lz[k] = x になって分岐が消える。
 void all_apply(int k, Ea x, int len) {
  if constexpr(MO && BEATS) {
   if(k >= sz) {
    apply_action<M>(d[k], x, 1);
    return;
   }
   const bool on= fl[k] == Flag::on;
   if(on) M::cp(lz[k], x);
   if(apply_action<M>(d[k], x, len)) {
    if(!on) lz[k]= x, fl[k]= Flag::on;
    return;
   }
   // 節では当てられないので、子へ下りて作り直す。残っていた作用が無ければ、節に書かずにそのまま子へ渡す。
   const E y= on ? lz[k] : x;
   if(on) fl[k]= Flag::off;
   all_apply(k << 1, y, len >> 1), all_apply(k << 1 | 1, y, len >> 1), update(k);
   return;
  }
  if(k < sz) {
   if(fl[k] == Flag::on) M::cp(lz[k], x);
   else lz[k]= x;
   fl[k]= Flag::on;
  }
  if constexpr(MO) apply_action<M>(d[k], x, len);
  else if(k >= sz) apply_action<M>(d[k - sz], x, 1);
 }
 void push(int k, int len) {
  if(fl[k] == Flag::on) {
   Ea x= lz[k];
   all_apply(k << 1, x, len >> 1), all_apply(k << 1 | 1, x, len >> 1), fl[k]= Flag::off;
  }
 }
 // 葉 l と r - 1 (どちらも sz を足した番号) の祖先のうち、区間の途中で切れるものを根から配る。
 [[gnu::always_inline]] void push_ends(int l, int r) {
  for(int i= lg; i >= 1; --i) {
   if(((l >> i) << i) != l) push(l >> i, 1 << i);
   if(((r >> i) << i) != r) push((r - 1) >> i, 1 << i);
  }
 }
 void push_path(int p) {
  for(int i= lg; i >= 1; --i) push(p >> i, 1 << i);
 }
 // 葉の値から、上の節を全部作る。
 void update_all() {
  if constexpr(AC) {
   for(int k= sz - 1; k >= 1; --k) update(k);
  } else {
   // 列の外 (n 番目から後ろ) だけを覆う節は、段ごとに左端の 1 つ (番号 e) しか読まれないので、そこだけを単位元にする。
   for(int b= sz, e= sz + n;; b>>= 1, e= (e + 1) >> 1) {
    if(b < sz)
     for(int k= e - 1; k >= b; --k) update(k);
    if(e < 2 * b) d[e]= M::ti();
    if(b == 1) break;
   }
  }
 }
 template <class F> void build(const F& init) {
  sz= std::bit_ceil(unsigned(std::max(n, 1))), lg= std::countr_zero(unsigned(sz));
  if constexpr(MO) {
   // 節の値はあとで書くので、単位元で埋めない (行列のように写しが重い型では、2 sz 個の写しが組み立ての大半を占める)。
   if constexpr(std::is_default_constructible_v<T>) {
    d.resize(2 * sz);
    if constexpr(AC)
     for(int i= n; i < sz; ++i) d[sz + i]= M::ti();
   } else d.assign(2 * sz, M::ti());
   for(int i= 0; i < n; ++i) d[sz + i]= init(i);
   update_all();
  } else {
   d.assign(sz, T());
   for(int i= 0; i < n; ++i) d[i]= init(i);
  }
  if constexpr(AC) lz.assign(sz, E()), fl.assign(sz, Flag::off);
 }
public:
 Generic()= default;
 explicit Generic(int n): n(n) {
  if constexpr(MO) build([](int) { return M::ti(); });
  else build([](int) { return T(); });
 }
 Generic(int n, T x): n(n) {
  build([&](int) { return x; });
 }
 Generic(const std::vector<T>& a): n(a.size()) {
  build([&](int i) -> const T& { return a[i]; });
 }
 template <class F, std::enable_if_t<std::is_invocable_r_v<T, const F&, int>, int> = 0> Generic(int n, const F& init): n(n) { build(init); }
 int size() const { return n; }
 T get(int i) {
  if constexpr(AC) {
   // 根から葉への道では上の節ほど新しい作用なので、葉の値に下の節から順に当てる (書き込みなし)。
   T v= MO ? d[sz + i] : d[i];
   for(int k= (sz + i) >> 1; k >= 1; k>>= 1)
    if(fl[k] == Flag::on) apply_action<M>(v, lz[k], 1);
   return v;
  } else return d[sz + i];
 }
 T operator[](int i) { return get(i); }
 void set(int i, T x) {
  const int p= sz + i;
  if constexpr(AC) push_path(p);
  if constexpr(MO) {
   if constexpr(std::is_arithmetic_v<T>) {
    // 祖先は子を読み直さず、畳んだ値をレジスタに持って上がる。書いたばかりの子を読み直す待ちを省く。
    d[p]= x;
    T v= x;
    for(int c= p; c > 1;) {
     const T s= d[c ^ 1];
     const T lf= (c & 1) ? s : v;
     const T rt= (c & 1) ? v : s;
     v= M::op(lf, rt);
     c>>= 1;
     d[c]= v;
    }
   } else {
    d[p]= std::move(x);
    for(int k= p >> 1; k >= 1; k>>= 1) update(k);
   }
  } else d[i]= std::move(x);
 }
 void mul(int i, T x) {
  static_assert(MO, "mul はモノイドがあるときだけ");
  set(i, M::op(get(i), x));
 }
 // 葉に値を書くだけで、根までの節を作り直さない (今の Library の unsafe_set と同じ)。葉を書き終えたら build() で
 // 上を一度に作る。作用をしたあとなら、書いた値に前の作用が掛からないよう、根からの道の作用を先に押し下ろす。
 [[gnu::always_inline]] void unsafe_set(int i, T x) {
  static_assert(MO, "unsafe_set はモノイドがあるときだけ");
  if constexpr(AC)
   if(acted) push_path(sz + i);
  d[sz + i]= x;
 }
 // 葉に unsafe_set で書いた値を、上へ一度に畳む (今の Library の引数なしの build と同じ)。O(sz)。
 void build() {
  static_assert(MO, "build はモノイドがあるときだけ");
  if constexpr(AC)
   if(std::exchange(acted, false))
    for(int k= 1, len= sz; k < sz; ++k) push(k, len), len>>= (k & (k + 1)) == 0;
  update_all();
 }
 T prod(int l, int r) {
  static_assert(MO, "prod はモノイドがあるときだけ");
  l+= sz, r+= sz;
  if constexpr(AC) push_ends(l, r);
  if constexpr(std::is_arithmetic_v<T>) {
   // 覆う節へ countr_zero で飛び、左右の鎖を交互に畳む (覆う節 1 つにつき演算 1 回)。分岐は覆う節の数で決まり、
   // 段ごとに if (l & 1) と if (r & 1) を見る形のように予測が外れない。gcd のように重い演算では段ごとに畳む形より
   // 速く、軽い演算でも覆う節の数だけの周回で済むので遅くならない (procon-judge の self-segtree-point-set-range-gcd と
   // self-segtree-point-set-range-min)。
   if(l == r) return M::ti();
   const auto node= [](unsigned v) {
    if(v == 0) __builtin_unreachable();
    return v >> std::countr_zero(v);
   };
   unsigned first= unsigned(l), last= unsigned(r);
   unsigned step= first & (~first + 1);
   if(step > last - first) {
    // first の整列幅より残りが短ければ、右端の下位 bit を落として first へ戻れる。
    T res= d[node(last) - 1];
    last-= last & (~last + 1);
    while(first < last) {
     res= M::op(d[node(last) - 1], res);
     last-= last & (~last + 1);
    }
    return res;
   }
   // 左から最大の整列ブロックを選ぶ。最初は節の値を写し、単位元との積を省く。
   T left= d[node(first)];
   first+= step;
   if(first == last) return left;
   // 短い残区間では分割点の計算を省く。
   if(last - first <= 32) {
    while(first < last && (step= first & (~first + 1)) <= last - first) {
     left= M::op(left, d[node(first)]);
     first+= step;
    }
    if(first == last) return left;
    T right= d[node(last) - 1];
    last-= last & (~last + 1);
    while(first < last) {
     right= M::op(d[node(last) - 1], right);
     last-= last & (~last + 1);
    }
    return M::op(left, right);
   }
   // 左走査が止まる整列境界を先に求め、独立な左右の積を交互に進める。
   const unsigned stop= last & (0U - std::bit_floor((first - 1) ^ (last - 1)));
   if(stop == last) {
    while(first < stop) {
     left= M::op(left, d[node(first)]);
     first+= first & (~first + 1);
    }
    return left;
   }
   T right= d[node(last) - 1];
   last-= last & (~last + 1);
   while(first < stop && last > stop) {
    left= M::op(left, d[node(first)]);
    first+= first & (~first + 1);
    right= M::op(d[node(last) - 1], right);
    last-= last & (~last + 1);
   }
   while(first < stop) {
    left= M::op(left, d[node(first)]);
    first+= first & (~first + 1);
   }
   while(last > stop) {
    right= M::op(d[node(last) - 1], right);
    last-= last & (~last + 1);
   }
   return M::op(left, right);
  }
  // 覆う節を分岐なしで集める。左は見つけた順 (左から右)、右は見つけた順 (右から左)。重い演算 (1 次関数の合成や
  // 行列の積) では、分岐の予測の外れが無くなるぶん、こちらが速い (procon-judge の yosupo-point-set-range-composite)。
  int L[32], R[32], nl= 0, nr= 0;
  for(; l < r; l>>= 1, r>>= 1) {
   L[nl]= l, nl+= l & 1, l+= l & 1;
   R[nr]= r - 1, nr+= r & 1, r-= r & 1;
  }
  // 単位元から始めると演算が 2 回増えるので、左右とも最初の節の値から始める。
  if(!nl && !nr) return M::ti();
  const auto right= [&] {
   T s= d[R[0]];
   for(int i= 1; i < nr; ++i) s= M::op(d[R[i]], s);
   return s;
  };
  if(!nl) return right();
  T s= d[L[0]];
  for(int i= 1; i < nl; ++i) s= M::op(s, d[L[i]]);
  return nr ? M::op(s, right()) : s;
 }
 // 区間 [l, r) の積を求めずに x に当てた結果を返す。M が static な eval(f, x) を持つときだけ使える。
 // eval(op(f, g), x) = eval(g, eval(f, x)) を仮定し、返す値は M::eval(prod(l, r), x) と同じ。
 // 覆う節は prod と同じく分岐なしで集め、左は見つけた順に、右は逆の順に x へ当てる。
 template <class X> [[gnu::always_inline]] X prod_eval(int l, int r, X x) {
  static_assert(MO, "prod_eval はモノイドがあるときだけ");
  static_assert(Evaluable<M, X>, "prod_eval は M が static な eval(f, x) を持つときだけ");
  l+= sz, r+= sz;
  if constexpr(AC) push_ends(l, r);
  int L[32], R[32], nl= 0, nr= 0;
  for(; l < r; l>>= 1, r>>= 1) {
   L[nl]= l, nl+= l & 1, l+= l & 1;
   R[nr]= r - 1, nr+= r & 1, r-= r & 1;
  }
  for(int i= 0; i < nl; ++i) x= M::eval(d[L[i]], x);
  while(nr) x= M::eval(d[R[--nr]], x);
  return x;
 }
 // [0, r) の積。8 分の接頭辞積の木 (segtree/Group.hpp、segtree/Sum.hpp) の prefix と口をそろえるためのもので、prod(0, r) と同じ。
 T prefix(int r) { return prod(0, r); }
 T all_prod() const {
  static_assert(MO, "all_prod はモノイドがあるときだけ");
  return d[1];
 }
 void apply(int l, int r, E x) {
  static_assert(AC, "apply は作用があるときだけ");
  if(l >= r) return;
  acted= true, l+= sz, r+= sz;
  push_ends(l, r);
  for(int a= l, b= r, len= 1; a < b; a>>= 1, b>>= 1, len<<= 1) {
   if(a & 1) all_apply(a++, x, len);
   if(b & 1) all_apply(--b, x, len);
  }
  if constexpr(MO) {
   // 両端の祖先が同じ節になってからは、1 本の道だけを作り直す。
   int i= 1;
   for(; (l >> i) != ((r - 1) >> i); ++i) {
    if(((l >> i) << i) != l) update(l >> i);
    if(((r >> i) << i) != r) update((r - 1) >> i);
   }
   for(; i <= lg; ++i)
    if(((l >> i) << i) != l || ((r >> i) << i) != r) update(l >> i);
  }
 }
 // check(prod(l, r)) が真になる最大の r (ACL と同じ。check(ti()) は真、r について単調)。
 template <class C> int max_right(int l, const C& check) {
  static_assert(MO, "max_right はモノイドがあるときだけ");
  assert(0 <= l && l <= n && check(M::ti()));
  if(l == n) return n;
  l+= sz;
  if constexpr(AC) push_path(l);
  T s= M::ti();
  int len= 1;
  do {
   while(!(l & 1)) l>>= 1, len<<= 1;
   T t= M::op(s, d[l]);
   if(!check(t)) {
    while(l < sz) {
     if constexpr(AC) push(l, len);
     l<<= 1, len>>= 1;
     if(T u= M::op(s, d[l]); check(u)) s= std::move(u), ++l;
    }
    return std::min(l - sz, n);
   }
   s= std::move(t), ++l;
  } while((l & -l) != l);
  return n;
 }
 // check(prod(l, r)) が真になる最小の l。
 template <class C> int min_left(int r, const C& check) {
  static_assert(MO, "min_left はモノイドがあるときだけ");
  assert(0 <= r && r <= n && check(M::ti()));
  if(r == 0) return 0;
  r+= sz;
  if constexpr(AC) push_path(r - 1);
  T s= M::ti();
  int len= 1;
  do {
   --r;
   while(r > 1 && (r & 1)) r>>= 1, len<<= 1;
   T t= M::op(d[r], s);
   if(!check(t)) {
    while(r < sz) {
     if constexpr(AC) push(r, len);
     r= 2 * r + 1, len>>= 1;
     if(T u= M::op(d[r], s); check(u)) s= std::move(u), --r;
    }
    return r + 1 - sz;
   }
   s= std::move(t);
  } while((r & -r) != r);
  return 0;
 }
};
}  // namespace segment_tree_internal
// 速い木を neo/base/ds/range/segtree/ に持つ標準の構造体。前方宣言で名指しする (定義のヘッダは読まない)。
namespace monoid {
template <class V> struct Min;
template <class V> struct Max;
template <class V> struct Sum;
template <class V> struct AddMin;
template <class V> struct AddMax;
template <class V> struct AddSum;
template <class Z> struct AffineSum;
template <class Z> struct Affine;
template <class V> struct AssignSum;
template <class V> struct AssignMin;
template <class V> struct AssignMax;
template <class M> struct AssignProd;
template <class V> struct ChminChmaxAddSum;
template <class V> struct AddChminChmaxHistory;
}  // namespace monoid
namespace segment_tree_internal {
// 速い木を持つ標準の構造体か。そのヘッダを読んでいれば SegmentTree の特殊化が選ばれるので、ここへは来ない。
template <class M> struct has_fast_tree: std::false_type {};
template <class V> struct has_fast_tree<monoid::Min<V>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::Max<V>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::Sum<V>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::AddMin<V>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::AddMax<V>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::AddSum<V>>: std::true_type {};
template <class Z> struct has_fast_tree<monoid::AffineSum<Z>>: std::true_type {};
template <class Z> struct has_fast_tree<monoid::Affine<Z>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::AssignSum<V>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::AssignMin<V>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::AssignMax<V>>: std::true_type {};
template <class M> struct has_fast_tree<monoid::AssignProd<M>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::ChminChmaxAddSum<V>>: std::true_type {};
template <class V> struct has_fast_tree<monoid::AddChminChmaxHistory<V>>: std::true_type {};
}  // namespace segment_tree_internal
// 標準の構造体のヘッダ (neo/base/ds/range/segtree/) は、この型を構造体ごとに特殊化して中身を替える。
// それ以外の構造体は、inv と commute を持つ可換な群 (作用なし、M::T が浮動小数点でない) なら 8 分の接頭辞積の
// 木 (segtree_group_internal::Wide)、どれでもなければ二分木の汎用の形で受ける。
template <class M> class SegmentTree: public std::conditional_t<segtree_group_internal::use_wide_group<M>, segtree_group_internal::Wide<M>, segment_tree_internal::Generic<M>> {
 static_assert(!segment_tree_internal::has_fast_tree<M>::value, "この構造体の速い木は neo/base/ds/range/segtree/ にあります (例: monoid::Min は segtree/Min.hpp、monoid::AddChminChmaxHistory は segtree/AddChminChmaxHistory.hpp)。そのヘッダを include するか、二分木でよければ BinarySegmentTree<M> と書いてください");
 using Base= std::conditional_t<segtree_group_internal::use_wide_group<M>, segtree_group_internal::Wide<M>, segment_tree_internal::Generic<M>>;
public:
 using Base::Base;
};
// 実装の名前。SegmentTree<M> を通さずに二分木を直接使いたいときの名前。
template <class M> using BinarySegmentTree= segment_tree_internal::Generic<M>;
