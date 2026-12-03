#pragma once
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
// 可換な群の M を受ける、8 個ずつの接頭辞積の木 (WideGroupTree)。SegmentTree<M> の主のテンプレートは、M が
// inv と commute を名乗り、作用を持たず、M::T が浮動小数点の型でないとき、この木を土台にする。
// 段 h の表の f 番目には、f と同じ塊 (8 個ずつ) の中で f より前にある子の積を持ち、[0, r) の積は段ごとに表の
// (r >> 3h) 番目を 1 つずつ掛けて足す。1 点の積み込みは、段ごとに塊の後ろ側の接頭辞へ x を掛ける。
// 値は M::T のまま持ち、積は M::op、差は M::inv で出す。和の Wide (segtree/Sum.hpp) は u64 の桁あふれのまま
// 足して差で戻すが、こちらは値そのものを持つので、途中の積が T の範囲を超える入力では M::op のあふれのままになる
// (符号付きの足し算なら未定義。T の範囲に収まる答えが出るのは、途中の積も T に収まるときだけ)。
// 浮動小数点の型を外すのは、接頭辞の差を取ると桁が落ちるため (monoid::Additive<PlusTimes<double>> も inv と
// commute を持つ)。可換でない群は、1 点の積み込みで塊の中の後ろの接頭辞に x を掛けられないので、二分木のまま。
namespace segtree_group_internal {
constexpr int LB= 3, B= 1 << LB;
// M::T が浮動小数点の型か。M が T を持たない (int などの型を値として渡す口) ときは偽。
template <class M, class= void> struct IsFloating: std::false_type {};
template <class M> struct IsFloating<M, std::void_t<typename M::T>>: std::is_floating_point<typename M::T> {};
// 8 分の接頭辞積の木で受ける M の条件。振り分け (SegmentTree.hpp の主のテンプレート) と Wide の static_assert が
// この 1 つを見る。
template <class M> inline constexpr bool use_wide_group= Group<M> && Commutative<M> && !Action<M> && !IsFloating<M>::value;
template <class M> class Wide {
 using T= typename M::T;
 int n= 0, H= 0;
 std::size_t loff[24]= {};  // 段 h の表は mem の loff[h] から (写しても壊れないよう、ポインタでなくずれで持つ)
 std::vector<T, alloc_internal::AllocNoInit<T>> mem;
 template <class F> void build(const F& init) {
  const std::size_t N= n;
  H= 1;
  while((N >> (H * LB)) != 0) ++H;
  std::size_t total= 0;
  for(int h= 0; h < H; ++h) loff[h]= total, total+= ((N >> ((h + 1) * LB)) + 1) << LB;
  mem.resize(total);
  T* lv[24];
  for(int h= 0; h < H; ++h) lv[h]= mem.data() + loff[h];
  // 段 0 は塊の中の左からの積で、init から直接書く。段 h + 1 の子の値は段 h の塊の積で、cur に残して下から順に作る。
  const std::size_t m0= ((N >> LB) + 1) << LB, full= N & ~std::size_t(B - 1);
  std::vector<T> cur(m0 >> LB), nxt;
  for(std::size_t f= 0; f < full; f+= B) {
   T s= M::ti();
   for(int j= 0; j < B; ++j) {
    lv[0][f + j]= s;
    s= M::op(s, init(int(f + j)));
   }
   cur[f >> LB]= s;
  }
  for(std::size_t f= full; f < m0; f+= B) {
   T s= M::ti();
   for(int j= 0; j < B; ++j) {
    lv[0][f + j]= s;
    if(f + j < N) s= M::op(s, init(int(f + j)));
   }
   cur[f >> LB]= s;
  }
  for(int h= 1; h < H; ++h) {
   const std::size_t m= ((N >> ((h + 1) * LB)) + 1) << LB;
   nxt.assign(m >> LB, M::ti());
   for(std::size_t f= 0; f < m; ++f) {
    const std::size_t j= f & (B - 1);
    if(j != 0) lv[h][f]= M::op(lv[h][f - 1], f - 1 < cur.size() ? cur[f - 1] : M::ti());
    else lv[h][f]= M::ti();
    if(j == B - 1) nxt[f >> LB]= M::op(lv[h][f], f < cur.size() ? cur[f] : M::ti());
   }
   cur.swap(nxt);
  }
 }
 const T* L(int h) const { return mem.data() + loff[h]; }
 T* L(int h) { return mem.data() + loff[h]; }
 [[gnu::always_inline]] T prefix(int r) const {
  T s= M::ti();
  for(int h= 0; h < H; ++h) s= M::op(s, L(h)[std::size_t(r) >> (h * LB)]);
  return s;
 }
public:
 Wide()= default;
 explicit Wide(int n): n(n) {
  build([](int) { return M::ti(); });
 }
 Wide(int n, T x): n(n) {
  build([&](int) { return x; });
 }
 Wide(const std::vector<T>& v): n(v.size()) {
  build([&](int i) { return v[i]; });
 }
 template <class F, std::enable_if_t<std::is_invocable_r_v<T, const F&, int>, int> = 0> Wide(int n, const F& init): n(n) { build(init); }
 int size() const { return n; }
 T get(int i) const { return prod(i, i + 1); }
 T operator[](int i) const { return get(i); }
 [[gnu::always_inline]] void set(int i, T x) { mul(i, M::op(M::inv(get(i)), x)); }
 // a[i] = a[i] * x (この木では積み込み)。塊の中で後ろの接頭辞へ x を掛ける。選択を op の第 2 引数の側に置く
 // (前のレーンは ti を掛けるだけで値が変わらない) と、x86_64 の gcc 15 では vpand/vpandn と vpaddq の
 // 4 レーン 2 組、arm の clang では add.2d の 2 レーンになり、どちらも分岐が消える。塊の 8 個を条件つきで
 // 回す形は x86_64 で vpmaskmovq と分岐になった (arm ではベクトル化されなかった)。AVX2 の intrinsics は書かない。
 [[gnu::always_inline]] void mul(int p, T x) {
  for(int h= 0; h < H; ++h) {
   const std::size_t c= std::size_t(p) >> (h * LB);
   T* blk= L(h) + ((c >> LB) << LB);
   const int j0= int(c & (B - 1));
   for(int j= 0; j < B; ++j) blk[j]= M::op(blk[j], j > j0 ? x : M::ti());
  }
 }
 // [l, r) の積。2 つの接頭辞を同じループで読む。
 [[gnu::always_inline]] T prod(int l, int r) const {
  T pl= M::ti(), pr= M::ti();
  for(int h= 0; h < H; ++h) {
   const std::size_t sh= h * LB;
   pl= M::op(pl, L(h)[std::size_t(l) >> sh]);
   pr= M::op(pr, L(h)[std::size_t(r) >> sh]);
  }
  return M::op(M::inv(pl), pr);
 }
 T all_prod() const { return prefix(n); }
 // check(prod(l, r)) が真になる最大の r。境目 x の真偽 g(x) を「x <= l なら真、x > n なら偽、ほかは
 // check(prod(l, x))」とすると、真の並びのあとに偽の並びが来るので、各段で塊の中の最後の真の子へ下りる。
 template <class C> int max_right(int l, const C& check) const {
  assert(0 <= l && l <= n && check(M::ti()));
  const T base= prefix(l);
  T acc= M::ti();
  std::size_t b= 0;
  for(int h= H - 1;; --h) {
   const int sh= h * LB;
   const std::size_t start= b << (sh + LB);
   int jb= 0;
   for(int j= 1; j < B; ++j) {
    const std::size_t x= start + (std::size_t(j) << sh);
    if(x > std::size_t(n)) break;
    if(x > std::size_t(l) && !check(M::op(M::inv(base), M::op(acc, L(h)[(b << LB) + j])))) break;
    jb= j;
   }
   if(h == 0) return int(start + jb);
   acc= M::op(acc, L(h)[(b << LB) + jb]);
   b= (b << LB) + jb;
  }
 }
 // check(prod(l, r)) が真になる最小の l。g(x) を「x >= r なら真、ほかは check(prod(x, r))」とすると、
 // 偽の並びのあとに真の並びが来るので、各段で塊の中の最後の偽の子へ下りる。
 template <class C> int min_left(int r, const C& check) const {
  assert(0 <= r && r <= n && check(M::ti()));
  const T top= prefix(r);
  if(check(top)) return 0;
  T acc= M::ti();
  std::size_t b= 0;
  for(int h= H - 1;; --h) {
   const int sh= h * LB;
   const std::size_t start= b << (sh + LB);
   int jf= 0;  // 塊の始まり (j = 0) はいつも偽
   for(int j= B - 1; j >= 1; --j) {
    const std::size_t x= start + (std::size_t(j) << sh);
    if(x >= std::size_t(r)) continue;
    if(check(M::op(M::inv(M::op(acc, L(h)[(b << LB) + j])), top))) continue;
    jf= j;
    break;
   }
   if(h == 0) return int(start + jf + 1);
   acc= M::op(acc, L(h)[(b << LB) + jf]);
   b= (b << LB) + jf;
  }
 }
 static_assert(use_wide_group<M>, "WideGroupTree は inv と commute を持つ可換な群で、作用を持たず、M::T が浮動小数点の型でない M だけを受けます。ほかの M は SegmentTree<M> (作用が無ければ二分木になる) か BinarySegmentTree を使ってください");
};
}  // namespace segtree_group_internal
// 実装の名前。SegmentTree<M> が可換な群を 8 分の接頭辞積の木で受けたときの中身。
template <class M> using WideGroupTree= segtree_group_internal::Wide<M>;
