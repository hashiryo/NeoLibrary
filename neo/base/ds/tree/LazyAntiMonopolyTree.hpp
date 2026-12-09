#pragma once
// 増加最小全域森 (辺を 1 本ずつ足し、そのつど最小全域森から外れる辺を答える) を、頂点 1 個 1 節の森で持つ。
// Ding, Gu, Sun の遅延反対独占木 (ACDA 2025、arXiv 2504.04619) の stitch 方針で、Library Checker の
// graph/incremental_minimum_spanning_forest の提出 403010 (nandhagk の canard の実装) と同じ形にした。
// 同じ論文のオフラインの部分木加算・部分木和は anti_monopoly_tree.hpp (FoldableAntiMonopolyTree) にある。
// splay を使わず、回転の代わりに近道 (promote) だけで木を 2/3 平衡に保ち、1 辺あたり probe_steps 歩までの
// 読み取りだけの probe で、改善しない辺を木に触らずに捨てる。辺を切る操作も任意の link も持たないので、
// LinkCutTree の置き換えにはならない (挿入だけの森専用)。
// 森は元の MSF そのものではない。ラベル (重み, 挿入番号) が回転のときに節から節へ移る変換で、道の最大だけが
// 元の MSF と一致する。同じ重みの辺は、先に足した辺 (挿入番号の小さい辺) を残す。
// 重みは 32 bit 以下の整数にする (ラベルの下 32 bit に挿入番号を置く)。自己ループは捨てる。
// 節は 16 byte (親 u32、部分木の大きさ u32、ラベル u64) で、辺の節は持たない。
// 口は LazyAntiMonopolyTree<W>(n) と insert(u, v, w) だけで、insert は -1 (2 つの木をつないだ)、
// i (辺 i を捨てた)、j (前の辺 j を外した) を返す。辺の番号は足した順 (0 始まり)。
// 計算量は 1 辺あたり償却 O(log N)、置き場は O(N)。記録は algo-notes の notes/dynamic-tree.md。
#include <cassert>
#include <concepts>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

namespace lazy_anti_monopoly_tree_internal {
using u32 = std::uint32_t;
using i32 = std::int32_t;
using u64 = std::uint64_t;

// ラベルは「重みを符号で並べ替えた u32」<< 32 | (挿入番号 + 1) の 1 語。同じ重みなら、
// 挿入番号の小さい (早い) 辺が勝つ。根は順番として最大 (全 bit 1)、空は 0 を予約する。
// 重みが符号つきなら、最上位 bit を反転して並べ順を符号の順に合わせる。
template <class W>
struct Label {
 static_assert(std::integral<W> && sizeof(W) <= 4, "LazyAntiMonopolyTree の W は 32 bit 以下の整数にする (ラベルの下 32 bit に挿入番号を置く)");
 using U = std::make_unsigned_t<W>;
 static constexpr u32 sign_mask() { return std::is_signed_v<W> ? u32(1) << 31 : 0; }
 static u64 pack(W w, i32 id) {
  const u32 ordered = static_cast<u32>(static_cast<U>(w) ^ sign_mask());
  return (u64(ordered) << 32) | u64(static_cast<u32>(id) + 1);
 }
 static W unpack_weight(u64 key) {
  const u32 bits = static_cast<u32>(key >> 32) ^ sign_mask();
  return static_cast<W>(static_cast<U>(bits));
 }
 static i32 unpack_id(u64 key) { return static_cast<i32>(static_cast<u32>(key) - 1); }
 static constexpr u64 root_key() { return ~u64(0); }
 static constexpr u64 empty_key() { return 0; }
};

struct Node {
 u32 par = 0;    // 0 は根
 u32 size = 1;   // 変換後の森の部分木の大きさ
 u64 key = ~u64(0);
};
}  // namespace lazy_anti_monopoly_tree_internal

// 頂点は 0 始まり (0..n-1)、節は 1 始まりで 0 番を番兵にする。
template <class W = int>
class LazyAntiMonopolyTree {
 using Label = lazy_anti_monopoly_tree_internal::Label<W>;
 using Node = lazy_anti_monopoly_tree_internal::Node;
 using u32 = lazy_anti_monopoly_tree_internal::u32;
 using i32 = lazy_anti_monopoly_tree_internal::i32;
 using u64 = lazy_anti_monopoly_tree_internal::u64;
 // 読み取りだけの probe の歩数の上限。手元 (Apple M2 Max) で 8 と 16 を比べ、16 にした (md を参照)。
 static constexpr u32 probe_steps = 16;
 std::vector<Node> t;
 u32 n;
 u32 components;
 u32 insertions = 0;
 W maximum_weight = 0;
 u32 refresh_remaining = 0;

 // 親 y を見て、y の大きさから x の分を引いて x を y の親の子にする。x のラベルが y より
 // 軽ければ回転 (y を x の子にして、ラベルを交換する。ラベルは辺に付くので交換で移る)。
 // 重ければ近道 (x だけ持ち上げる)。深さを 2/3 平衡に保つのは calibrate の役目。
 [[gnu::always_inline]] void promote(u32 x) {
  Node &a = t[x];
  const u32 y = a.par;
  assert(y);
  Node &b = t[y];
  b.size -= a.size;
  a.par = b.par;
  if (a.key < b.key) {
   a.size += b.size;
   b.par = x;
   std::swap(a.key, b.key);
  }
 }
 // 親が 1.5 倍より大きいあいだは登り、そうでなければ promote する。
 void calibrate(u32 x) {
  while (const u32 p = t[x].par) {
   if (u64(t[x].size) * 3 <= u64(t[p].size) * 2) x = p;
   else promote(x);
  }
 }
 // stop に着くまで promote する (stop が 0 なら根まで)。
 void perch(u32 x, u32 stop) {
  while (t[x].par && t[x].par != stop) promote(x);
 }
 // 小さいほうの部分木を登る。木が同じなら LCA で会うので、道の節を 1 歩ずつ全部見る。
 // 先に根に着いたら別の木 (0 を返す)。
 u32 path_max_node(u32 x, u32 y) const {
  u32 best = 0;
  u64 best_key = Label::empty_key();
  while (x != y) {
   if (t[x].size > t[y].size) std::swap(x, y);
   if (!t[x].par) return 0;
   if (best_key < t[x].key) best = x, best_key = t[x].key;
   x = t[x].par;
  }
  return best;
 }
 struct Probe {
  u32 maximum;
  bool complete;
 };
 // 読み取りだけの probe。登りを probe_steps 歩までに切り、木に触らない。
 // 棄却には道の最大だけで足りる。受理には、切って継ぐときに動く LCA から上も見ておく。
 // probe_steps 歩で確かめられなければ complete = false にして、calibrate つきの普通の link に落とす。
 Probe probe_path(u32 x, u32 y, u64 incoming) const {
  u32 best = 0;
  u64 best_key = Label::empty_key();
  u32 remaining = probe_steps;
  while (x != y) {
   if (!remaining--) return {0, false};
   if (t[x].size > t[y].size) std::swap(x, y);
   const u32 p = t[x].par;
   if (!p) {  // 根に着いた。別の木。
    x = y, best = 0;
    break;
   }
   if (best_key < t[x].key) best = x, best_key = t[x].key;
   x = p;
  }
  if (best && incoming >= best_key) return {best, true};
  while (const u32 p = t[x].par) {
   if (!remaining--) return {0, false};
   x = p;
  }
  return {best, true};
 }
 void adjust_size(u32 x, std::int64_t delta) {
  const std::int64_t size = static_cast<std::int64_t>(t[x].size) + delta;
  assert(x && size > 0 && size <= n);
  t[x].size = static_cast<u32>(size);
 }
 // 成分が 1 つのときに stitch の代わりに使う。u と v を根まで持ち上げてから継ぐ。
 i32 link_by_perch(u32 u, u32 v, u64 key, i32 id) {
  perch(v, 0);
  perch(u, v);
  if (t[u].par == v) {  // 同じ道の上にあった
   if (!(key < t[u].key)) return id;
   const i32 removed = Label::unpack_id(t[u].key);
   t[u].key = key;
   return removed;
  }
  assert(!t[u].par);
  if (t[u].size > t[v].size) std::swap(u, v);
  t[u].par = v;
  t[u].key = key;
  t[v].size += t[u].size;
  --components;
  return -1;
 }
 i32 link_by_stitch(u32 x, u32 y, u64 key, i32 id) {
  i32 removed = -1;
  Probe probe = probe_path(x, y, key);
  u32 maximum = probe.maximum;
  if (!probe.complete) {
   calibrate(x);
   calibrate(y);
   // 連結したあとの長い道には perch が効く。連結前は stitch のまま。
   if (components == 1) return link_by_perch(x, y, key, id);
   maximum = path_max_node(x, y);
  }
  if (maximum) {
   if (!(key < t[maximum].key)) return id;  // 改善しないので捨てる
   removed = Label::unpack_id(t[maximum].key);
   // 変換後の最大の節を切る。その上流の大きさを全部直す。
   const u32 size = t[maximum].size;
   for (u32 p = t[maximum].par; p; p = t[p].par) t[p].size -= size;
   t[maximum].par = 0;
   t[maximum].key = Label::root_key();
  } else {
   --components;
  }
  // 2 つの森を stitch する。key が x と y のラベル以上であるあいだ登り、小さいほうの節を
  // 相手の子にして新しい辺のラベルを持たせる。大きさは、x と y より上にだけ遅延差で配る。
  std::int64_t dx = 0, dy = 0;
  for (;;) {
   while (key >= t[x].key) {
    x = t[x].par;
    adjust_size(x, dx);
   }
   while (key >= t[y].key) {
    y = t[y].par;
    adjust_size(y, dy);
   }
   {
    if (t[x].size > t[y].size) {
     std::swap(x, y);
     std::swap(dx, dy);
    }
    const u32 size = t[x].size;
    dx -= size;
    dy += size;
    t[y].size += size;
    const u32 old_parent = t[x].par;
    const u64 old_key = t[x].key;
    t[x].par = y;
    t[x].key = key;
    if (!old_parent) break;
    key = old_key;
    x = old_parent;
    adjust_size(x, dx);
   }
  }
  for (u32 p = t[y].par; p; p = t[p].par) adjust_size(p, dy);
  return removed;
 }
 // 連結したあとは MSF の最大の重みは増えない。n 回に 1 回だけ出し直し、それより重い辺を
 // 木を見ずに捨てる。
 void refresh_maximum() {
  W best = std::numeric_limits<W>::lowest();
  for (u32 i = 1; i <= n; ++i)
   if (t[i].par && best < Label::unpack_weight(t[i].key)) best = Label::unpack_weight(t[i].key);
  maximum_weight = best;
  refresh_remaining = n;
 }

 public:
 explicit LazyAntiMonopolyTree(int n_): t(std::size_t(n_) + 1), n(u32(n_)), components(u32(n_)) {
  t[0].size = 0;
  for (u32 i = 1; i <= n; ++i) t[i].key = Label::root_key();
 }
 // 辺 i (u, v, w)。2 つの成分を結んだら -1、捨てたら i、差し替えたら外した辺の番号を返す。
 // 同じ重みの辺は、先に足した辺を残す。自己ループは捨てる。
 [[gnu::always_inline]] int insert(int u, int v, W w) {
  assert(0 <= u && u < int(n) && 0 <= v && v < int(n));
  const i32 id = static_cast<i32>(insertions++);
  if (u == v) return id;  // 自己ループは必ず捨てる
  if (components == 1) {
   if (!refresh_remaining) refresh_maximum();
   --refresh_remaining;
   if (w >= maximum_weight) return id;
  }
  return link_by_stitch(u32(u) + 1, u32(v) + 1, Label::pack(w, id), id);
 }
};
