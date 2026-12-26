#pragma once
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <type_traits>
#include <utility>
#include "neo/base/core/util/mmap_alloc.hpp"
#include "neo/base/core/util/splitmix64.hpp"
// u64 のキーから V への連想配列。開番地法の線形探索で、キーと値を別の配列に持ち、埋まりが半分を超えたら 2 倍にする。
// キーは bit を反転して持ち、0 を空きの印にするので、calloc や mmap の 0 がそのまま空きになり、表を埋める手間が
// 要らない。反転すると 0 になるキー 2^64 - 1 だけは表の外に置く。キーと値を別の配列にするので、探しているあいだに
// 触るのはキーの配列だけで済み、1 枠あたりも int の値なら 12 byte になる (1 枠に並べると 16 byte)。
// 位置は、表を作るときに steady_clock から取った種をキーに XOR してから 0x9E3779B97F4A7C15 (黄金比の 2^64 倍) を
// 掛け、その上位 bit で決める。掛け算 1 回で済む。種を XOR するのでキーの差がそのまま残らず、種を知らない入力では
// 掛ける定数に合わせた衝突を作れない。乱数の奇数を掛けるだけにすると、連続する整数のキーでまれに種との相性が悪く
// なり、探す長さが乱択のキーの 2 倍から 3 倍になる (100 種のうち数種) ので、掛ける定数は黄金比に固定する。
// 除くときは、後ろの組のうち動かせるものを詰め直す (墓標を置かない)。2 MB 以上の表は、Linux では 2 MB 境界の mmap
// に置いて MADV_HUGEPAGE を頼む。procon-judge の yosupo-associative-array で書き比べた lp_hp を元にしたもの。
template <class V> class HashMap {
 static_assert(std::is_trivially_copyable_v<V>, "V must be trivially copyable (a zero-filled V must equal V())");
 using u64= unsigned long long;
 u64* ks= nullptr;  // キーの bit 反転。0 は空き
 V* vs= nullptr;    // キーが入っている所だけ読む
 // 1 つ前の値の配列。次に伸ばすまで捨てない。h[a]= h[b] や h[a]+= h[b] は、右辺の h[b] の参照を取ってから左辺の h[a] を
 // 入れるので、そこで表が伸びても、右辺を前の配列から正しく読める。
 V* pv= nullptr;
 std::size_t pc= 0;
 int shift= 60;
 std::size_t mask= 15, n= 0;
 u64 seed;
 bool mapped_k= false, mapped_v= false, mapped_p= false, has_top= false;
 V top= V();  // キー 2^64 - 1 の値
 [[gnu::always_inline]] std::size_t home(u64 key) const { return ((key ^ seed) * 0x9e3779b97f4a7c15ull) >> shift; }
 [[gnu::always_inline]] u64 key_at(std::size_t i) const { return ks[i]; }
 [[gnu::always_inline]] V& val_at(std::size_t i) { return vs[i]; }
 [[gnu::always_inline]] const V& val_at(std::size_t i) const { return vs[i]; }
 [[gnu::always_inline]] void put(std::size_t i, u64 c, V v) { ks[i]= c, vs[i]= v; }
 void alloc_store(std::size_t cap) {
  ks= static_cast<u64*>(alloc_internal::alloc_zero(cap * sizeof(u64), mapped_k));
  vs= static_cast<V*>(alloc_internal::alloc_zero(cap * sizeof(V), mapped_v));
 }
 void free_prev() {
  if(pv) alloc_internal::free_zero(pv, pc * sizeof(V), mapped_p), pv= nullptr;
 }
 void rebuild(std::size_t cap) {
  free_prev();
  u64* ok= ks;
  V* ov= vs;
  const std::size_t oc= mask + 1;
  const bool omk= mapped_k, omv= mapped_v;
  alloc_store(cap);
  mask= cap - 1, shift= 64 - __builtin_ctzll(cap);
  for(std::size_t j= 0; j < oc; ++j)
   if(ok[j]) {
    std::size_t i= home(~ok[j]);
    while(ks[i]) i= (i + 1) & mask;
    put(i, ok[j], ov[j]);
   }
  alloc_internal::free_zero(ok, oc * sizeof(u64), omk);
  pv= ov, pc= oc, mapped_p= omv;
 }
 // 表を 2 倍に作り直し、c を入れる空きの位置を返す。伸ばすときだけ呼ぶ。
 [[gnu::noinline]] std::size_t grow_and_find(u64 c) {
  rebuild((mask + 1) * 2);
  return find(c, ~c);
 }
 // キーの組の位置。無ければ、入れるならここに置く空きの位置。
 [[gnu::always_inline]] std::size_t find(u64 c, u64 key) const {
  std::size_t i= home(key);
  while(ks[i] && ks[i] != c) i= (i + 1) & mask;
  return i;
 }
 void release() {
  if(ks) alloc_internal::free_zero(ks, (mask + 1) * sizeof(u64), mapped_k), ks= nullptr;
  if(vs) alloc_internal::free_zero(vs, (mask + 1) * sizeof(V), mapped_v), vs= nullptr;
  free_prev();
 }
 void reset() { alloc_store(16), pv= nullptr, shift= 60, mask= 15, n= 0, has_top= false, top= V(); }
public:
 HashMap(): seed(splitmix64_internal::SplitMix64(std::chrono::steady_clock::now().time_since_epoch().count()).next()) { reset(); }
 ~HashMap() { release(); }
 HashMap(const HashMap&)= delete;
 HashMap& operator=(const HashMap&)= delete;
 HashMap(HashMap&& o) noexcept: ks(o.ks), vs(o.vs), pv(o.pv), pc(o.pc), shift(o.shift), mask(o.mask), n(o.n), seed(o.seed), mapped_k(o.mapped_k), mapped_v(o.mapped_v), mapped_p(o.mapped_p), has_top(o.has_top), top(o.top) { o.reset(); }
 HashMap& operator=(HashMap&& o) noexcept {
  if(this != &o) HashMap(std::move(o)).swap(*this);
  return *this;
 }
 void swap(HashMap& o) noexcept {
  std::swap(ks, o.ks), std::swap(vs, o.vs), std::swap(pv, o.pv), std::swap(pc, o.pc), std::swap(mapped_p, o.mapped_p);
  std::swap(shift, o.shift), std::swap(mask, o.mask), std::swap(n, o.n);
  std::swap(seed, o.seed), std::swap(mapped_k, o.mapped_k), std::swap(mapped_v, o.mapped_v), std::swap(has_top, o.has_top), std::swap(top, o.top);
 }
 [[gnu::always_inline]] int size() const { return int(n + has_top); }
 [[gnu::always_inline]] bool empty() const { return size() == 0; }
 [[gnu::always_inline]] bool contains(u64 key) const {
  const u64 c= ~key;
  if(c == 0) [[unlikely]]
   return has_top;
  return key_at(find(c, key)) != 0;
 }
 // key の値。無ければ d。
 [[gnu::always_inline]] V get(u64 key, V d= V()) const {
  const u64 c= ~key;
  if(c == 0) [[unlikely]]
   return has_top ? top : d;
  const std::size_t i= find(c, key);
  return key_at(i) ? val_at(i) : d;
 }
 // key の値への参照。無ければ V() で入れる。参照は、次に別のキーを入れるか erase するまで使える。
 [[gnu::always_inline]] V& operator[](u64 key) {
  const u64 c= ~key;
  if(c == 0) [[unlikely]] {
   if(!has_top) has_top= true, top= V();
   return top;
  }
  std::size_t i= find(c, key);
  if(key_at(i)) return val_at(i);
  if(n + 1 > (mask + 1) / 2) i= grow_and_find(c);
  put(i, c, V()), ++n;
  return val_at(i);
 }
 [[gnu::always_inline]] void set(u64 key, V v) {
  const u64 c= ~key;
  if(c == 0) [[unlikely]] {
   has_top= true, top= v;
   return;
  }
  std::size_t i= find(c, key);
  if(key_at(i)) {
   val_at(i)= v;
   return;
  }
  if(n + 1 > (mask + 1) / 2) i= grow_and_find(c);
  put(i, c, v), ++n;
 }
 // key を除く。あったら true。
 bool erase(u64 key) {
  const u64 c= ~key;
  if(c == 0) [[unlikely]] {
   const bool had= has_top;
   has_top= false;
   return had;
  }
  std::size_t i= find(c, key);
  if(!ks[i]) return false;
  // i の後ろの組のうち、ホームから i を通って今の位置に来たものを i へ詰め、空きを後ろへ送る。
  for(std::size_t j= (i + 1) & mask; ks[j]; j= (j + 1) & mask)
   if(((j - home(~ks[j])) & mask) >= ((j - i) & mask)) put(i, ks[j], vs[j]), i= j;
  ks[i]= 0, --n;
  return true;
 }
 void clear() { release(), reset(); }
 // 入っている (キー, 値) を f(key, value) で 1 つずつ渡す。順番は決まらない。
 template <class F> void for_each(F&& f) const {
  for(std::size_t j= 0; j <= mask; ++j)
   if(ks[j]) f(~ks[j], vs[j]);
  if(has_top) f(~0ull, top);
 }
};
