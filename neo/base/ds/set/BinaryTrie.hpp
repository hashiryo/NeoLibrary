#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
// 0 以上 2^W 未満の非負整数の多重集合。値の下位からではなく上位の bit から W 段下りる二分トライで、各節は 2 つの子の添字と、
// その節の下にある値の個数を持つ。値そのものは持たない (葉までの経路が値を表す)。節は 2^18 個ずつのブロックに分けて置き、
// ブロックは必要になったときに足すので、入れるたびに節の置き場を確保し直すことはない。除いて空になった葉と、それで空になった
// 途中の節は回収して、次に入れるときに使い回す。
// 全体に xor を掛ける操作は、掛ける値 tag を 1 つ持つだけで済ませる (遅延)。集合に入っている値を z とすると、外から見た値は
// z xor tag なので、どの操作も引数に tag を xor してから節をたどり、返す値に tag を xor して戻す。
// Cnt は個数の型 (int など)。要素の数が Cnt で表せる範囲に収まるようにする。
template <int W, class Cnt= int> class BinaryTrie {
 static_assert(1 <= W && W <= 64, "W は 1 以上 64 以下");
public:
 using U= std::conditional_t<(W <= 32), std::uint32_t, std::uint64_t>;
private:
 struct Node {
  std::uint32_t ch[2];
  Cnt cnt;
 };
 static constexpr int SB= 18;
 static constexpr std::size_t BSIZE= std::size_t(1) << SB;
 static constexpr std::uint32_t SMASK= std::uint32_t(BSIZE - 1);
 // 値が収まる上限 (W が U の幅と同じときは U の全域)。
 static constexpr U limit() {
  if constexpr(W >= int(sizeof(U) * 8)) return ~U(0);
  else return (U(1) << W) - 1;
 }
 std::vector<Node*> blk_;
 std::uint32_t used_= 1, free_= 0;
 U tag_= 0;
 static Node* alloc_block() { return alloc_internal::Alloc<Node>().allocate(BSIZE); }
 static void free_block(Node* p) { alloc_internal::Alloc<Node>().deallocate(p, BSIZE); }
 Node& at(std::uint32_t i) { return blk_[i >> SB][i & SMASK]; }
 const Node& at(std::uint32_t i) const { return blk_[i >> SB][i & SMASK]; }
 void init_root() {
  if(blk_.empty()) blk_.push_back(alloc_block());
  Node& r= blk_[0][0];
  r.ch[0]= r.ch[1]= 0, r.cnt= Cnt(0);
 }
 std::uint32_t make_node() {
  std::uint32_t i;
  if(free_) i= free_, free_= at(i).ch[0];
  else {
   i= used_++;
   if((i >> SB) == blk_.size()) blk_.push_back(alloc_block());
  }
  Node& n= at(i);
  n.ch[0]= n.ch[1]= 0, n.cnt= Cnt(0);
  return i;
 }
 void recycle(std::uint32_t i) { at(i).ch[0]= free_, free_= i; }
 void free_pool() {
  for(Node* p: blk_) free_block(p);
  blk_.clear(), used_= 1, free_= 0;
 }
public:
 // 空の多重集合。
 BinaryTrie() { init_root(); }
 // 高々 max_size 個の要素を入れる見込みで、節の置き場を先に確保する。足りなければあとで足す。
 explicit BinaryTrie(std::size_t max_size) {
  const std::size_t nb= (max_size * (W + 1) + 1 + BSIZE - 1) >> SB;
  for(std::size_t b= 0; b < nb; ++b) blk_.push_back(alloc_block());
  init_root();
 }
 BinaryTrie(const BinaryTrie& o): blk_(), used_(o.used_), free_(o.free_), tag_(o.tag_) {
  const std::size_t nb= (std::size_t(o.used_) + BSIZE - 1) >> SB;
  for(std::size_t b= 0; b < nb; ++b) blk_.push_back(alloc_block());
  for(std::size_t b= 0; b < nb; ++b) {
   const std::size_t start= b << SB, len= std::min(BSIZE, std::size_t(o.used_) - start);
   std::memcpy(blk_[b], o.blk_[b], len * sizeof(Node));
  }
 }
 BinaryTrie(BinaryTrie&& o): blk_(std::move(o.blk_)), used_(o.used_), free_(o.free_), tag_(o.tag_) {
  o.blk_.clear(), o.used_= 1, o.free_= 0, o.tag_= 0;
  o.init_root();
 }
 BinaryTrie& operator=(const BinaryTrie& o) {
  if(this != &o) {
   BinaryTrie t(o);
   swap(t);
  }
  return *this;
 }
 BinaryTrie& operator=(BinaryTrie&& o) {
  if(this != &o) {
   free_pool();
   blk_= std::move(o.blk_), used_= o.used_, free_= o.free_, tag_= o.tag_;
   o.blk_.clear(), o.used_= 1, o.free_= 0, o.tag_= 0;
   o.init_root();
  }
  return *this;
 }
 ~BinaryTrie() { free_pool(); }
 void swap(BinaryTrie& o) {
  std::swap(blk_, o.blk_), std::swap(used_, o.used_), std::swap(free_, o.free_), std::swap(tag_, o.tag_);
 }
 // 空にする。節の置き場は残して使い回す。
 [[gnu::always_inline]] void clear() {
  init_root();
  used_= 1, free_= 0, tag_= 0;
 }
 [[gnu::always_inline]] Cnt size() const { return at(0).cnt; }
 [[gnu::always_inline]] bool empty() const { return at(0).cnt == Cnt(0); }
 // 全体に掛ける xor。集合の要素は y xor x になる。
 [[gnu::always_inline]] void apply_xor(U x) {
  assert(x <= limit());
  tag_^= x;
 }
 [[gnu::always_inline]] U xor_tag() const { return tag_; }
 // x を c 個入れる。
 [[gnu::always_inline]] void insert(U x, Cnt c= 1) {
  assert(x <= limit());
  if constexpr(std::is_signed_v<Cnt>) assert(c >= Cnt(0));
  if(c == Cnt(0)) return;
  const U z= x ^ tag_;
  Node* p= &at(0);
  p->cnt+= c;
  for(int k= W; k--;) {
   const std::uint32_t b= std::uint32_t((z >> k) & 1);
   std::uint32_t nx= p->ch[b];
   if(!nx) nx= p->ch[b]= make_node();
   p= &at(nx);
   p->cnt+= c;
  }
 }
 // x を c 個除く。実際に除いた個数を返す。
 [[gnu::always_inline]] Cnt erase(U x, Cnt c= 1) {
  assert(x <= limit());
  if constexpr(std::is_signed_v<Cnt>) assert(c >= Cnt(0));
  if(c == Cnt(0)) return Cnt(0);
  const U z= x ^ tag_;
  std::uint32_t path[W + 1], v= 0;
  path[0]= 0;
  for(int k= W; k--;) {
   v= at(v).ch[(z >> k) & 1];
   if(!v) return Cnt(0);
   path[W - k]= v;
  }
  const Cnt d= std::min(c, at(v).cnt);
  if(d == Cnt(0)) return Cnt(0);
  at(0).cnt-= d;
  for(int i= 1; i <= W; ++i) at(path[i]).cnt-= d;
  for(int i= W; i >= 1 && at(path[i]).cnt == Cnt(0); --i) {
   at(path[i - 1]).ch[(z >> (W - i)) & 1]= 0;
   recycle(path[i]);
  }
  return d;
 }
 // x の個数。
 [[gnu::always_inline]] Cnt count(U x) const {
  assert(x <= limit());
  const U z= x ^ tag_;
  std::uint32_t v= 0;
  for(int k= W; k--;) {
   v= at(v).ch[(z >> k) & 1];
   if(!v) return Cnt(0);
  }
  return at(v).cnt;
 }
 // y xor x が最小になる要素 y。空でないこと。
 [[gnu::always_inline]] U xor_min(U x) const {
  assert(x <= limit());
  assert(!empty());
  const U t= x ^ tag_;
  std::uint32_t v= 0;
  U z= 0;
  for(int k= W; k--;) {
   const unsigned b= unsigned((t >> k) & 1);
   if(at(v).ch[b]) v= at(v).ch[b], z|= U(b) << k;
   else v= at(v).ch[b ^ 1], z|= U(b ^ 1) << k;
  }
  return z ^ tag_;
 }
 // y xor x が最大になる要素 y。空でないこと。
 [[gnu::always_inline]] U xor_max(U x) const {
  assert(x <= limit());
  assert(!empty());
  const U t= x ^ tag_;
  std::uint32_t v= 0;
  U z= 0;
  for(int k= W; k--;) {
   const unsigned b= unsigned((t >> k) & 1) ^ 1;
   if(at(v).ch[b]) v= at(v).ch[b], z|= U(b) << k;
   else v= at(v).ch[b ^ 1], z|= U(b ^ 1) << k;
  }
  return z ^ tag_;
 }
 // y xor x が小さい方から k 番目 (0 始まり) の要素 y。0 <= k < size()。
 [[gnu::always_inline]] U kth(U x, Cnt k) const {
  assert(x <= limit());
  if constexpr(std::is_signed_v<Cnt>) assert(Cnt(0) <= k);
  assert(k < at(0).cnt);
  const U t= x ^ tag_;
  std::uint32_t v= 0;
  U z= 0;
  for(int i= W; i--;) {
   const unsigned b= unsigned((t >> i) & 1);
   const std::uint32_t c0= at(v).ch[b];
   const Cnt c= c0 ? at(c0).cnt : Cnt(0);
   if(k < c) v= c0, z|= U(b) << i;
   else k-= c, v= at(v).ch[b ^ 1], z|= U(b ^ 1) << i;
  }
  return z ^ tag_;
 }
 // x が無ければ 1 個入れて true を返す。あれば何もせず false を返す。集合として使うとき用。
 [[gnu::always_inline]] bool insert_if_absent(U x) {
  assert(x <= limit());
  const U z= x ^ tag_;
  std::uint32_t path[W + 1];
  path[0]= 0;
  int d= 0, k= W - 1;
  for(; k >= 0; --k, ++d) {
   const std::uint32_t nx= at(path[d]).ch[(z >> k) & 1];
   if(!nx) break;
   path[d + 1]= nx;
  }
  if(k < 0) return false;  // 葉まで節がある。空になった節は回収するので、値は必ず入っている
  // 見た節 (根と path[1..d]) の個数を +1 し、切れた所から下を作る。
  at(0).cnt+= Cnt(1);
  for(int i= 1; i <= d; ++i) at(path[i]).cnt+= Cnt(1);
  std::uint32_t cur= path[d];
  for(; k >= 0; --k) {
   const std::uint32_t nx= make_node();
   at(cur).ch[(z >> k) & 1]= nx;
   cur= nx;
   at(cur).cnt= Cnt(1);
  }
  return true;
 }
};
