#pragma once
// 0 以上 n 未満の整数の集合で、n が 10^9 ほどと大きく、要素がまばらなときの形。口は FastSet と同じ。
// 512 個ずつの塊に区切り、塊ごとの表に「空」「値が 1 つだけ (その下 9 bit)」「512 bit の塊の番号」のどれかを持つ。
// 値が散らばると多くの塊は値が 1 つなので、塊を作らずに表だけで済む。空でない塊の番号は 4 段の 64 分木の bitset に持つ
// (n <= 2^31 なら塊は 2^22 個以下で、4 段に収まる。FastSet のように段の数を実行時に回すより、展開したほうが 2 割ほど速い)。
// メモリは表の n / 128 byte (n = 2^30 で 8 MB) と、値が 2 個以上入った塊 1 つにつき 64 byte。空になった塊は使い回す。
// 作りは Library Checker の set_xor_min の 112939 と同じで、procon-judge の yosupo-set-xor-min で比べて選んだ。
#include <cstdint>
#include <vector>
#include "neo/base/core/util/alloc.hpp"

class SparseFastSet {
 using u32= std::uint32_t;
 using u64= unsigned long long;
 static constexpr u32 ONE= 1u << 31;  // 表の値が 1 つだけの印
 struct alignas(64) Block {
  u64 w[8];
 };
 int n;
 u32 nb;                                              // 塊の数
 u64 l0= 0;                                           // 空でない塊の番号の 64 分木。l3 の bit が塊、上の段の bit は下の段の語
 std::vector<u64> l1, l2, l3;
 std::vector<u32, alloc_internal::Alloc<u32>> tab;    // 0: 空、ONE | lo: lo だけ、ほか: 塊の番号 + 1
 std::vector<Block> blocks;
 std::vector<u32> spare;  // 空になって回収した塊の番号
 // 0 でない m の立っている bit の位置 j のうち、j xor t が最小のもの (t は 6 bit)。上の bit から順に、t と同じ側に
 // 立っている bit があればそちらへ絞る (FastSet の下り方と同じ)。
 static u32 pick(u64 m, u32 t) {
  constexpr u64 K[6]= {0x5555555555555555, 0x3333333333333333, 0x0F0F0F0F0F0F0F0F, 0x00FF00FF00FF00FF, 0x0000FFFF0000FFFF, 0x00000000FFFFFFFF};
  for(int k= 5; k >= 0; --k) {
   const u64 c= m & (K[k] ^ (0 - u64(t >> k & 1)));
   m= c ? c : m;
  }
  return u32(__builtin_ctzll(m));
 }
 static int ctz(u64 m) { return __builtin_ctzll(m); }
 static int clz(u64 m) { return __builtin_clzll(m); }
 // 塊 b が空でなくなった。
 void mark(u32 b) {
  u64& w3= l3[b >> 6];
  const bool e3= !w3;
  w3|= u64(1) << (b & 63);
  if(!e3) return;
  b>>= 6;
  u64& w2= l2[b >> 6];
  const bool e2= !w2;
  w2|= u64(1) << (b & 63);
  if(!e2) return;
  b>>= 6;
  u64& w1= l1[b >> 6];
  const bool e1= !w1;
  w1|= u64(1) << (b & 63);
  if(!e1) return;
  l0|= u64(1) << (b >> 6);
 }
 // 塊 b が空になった。
 void unmark(u32 b) {
  if(l3[b >> 6]&= ~(u64(1) << (b & 63))) return;
  b>>= 6;
  if(l2[b >> 6]&= ~(u64(1) << (b & 63))) return;
  b>>= 6;
  if(l1[b >> 6]&= ~(u64(1) << (b & 63))) return;
  l0&= ~(u64(1) << (b >> 6));
 }
 // b 以上で最小の空でない塊 (b < nb)。無ければ -1。
 int block_next(u32 b) const {
  u32 i= b >> 6;
  if(const u64 d= l3[i] >> (b & 63)) return int(b) + ctz(d);
  u32 j= i >> 6;
  if(const u64 d= (i & 63) == 63 ? 0 : l2[j] >> ((i & 63) + 1)) {
   i+= 1 + ctz(d);
   return int(i * 64) + ctz(l3[i]);
  }
  u32 k= j >> 6;
  if(const u64 d= (j & 63) == 63 ? 0 : l1[k] >> ((j & 63) + 1)) {
   j+= 1 + ctz(d), i= j * 64 + ctz(l2[j]);
   return int(i * 64) + ctz(l3[i]);
  }
  const u64 d= k == 63 ? 0 : l0 >> (k + 1);
  if(!d) return -1;
  k+= 1 + ctz(d), j= k * 64 + ctz(l1[k]), i= j * 64 + ctz(l2[j]);
  return int(i * 64) + ctz(l3[i]);
 }
 // b 以下で最大の空でない塊 (b < nb)。無ければ -1。
 int block_prev(u32 b) const {
  u32 i= b >> 6;
  if(const u64 d= l3[i] << (63 - (b & 63))) return int(b) - clz(d);
  u32 j= i >> 6;
  if(const u64 d= (i & 63) ? l2[j] << (64 - (i & 63)) : 0) {
   i-= 1 + clz(d);
   return int(i * 64) + 63 - clz(l3[i]);
  }
  u32 k= j >> 6;
  if(const u64 d= (j & 63) ? l1[k] << (64 - (j & 63)) : 0) {
   j-= 1 + clz(d), i= j * 64 + 63 - clz(l2[j]);
   return int(i * 64) + 63 - clz(l3[i]);
  }
  const u64 d= k ? l0 << (64 - k) : 0;
  if(!d) return -1;
  k-= 1 + clz(d), j= k * 64 + 63 - clz(l1[k]), i= j * 64 + 63 - clz(l2[j]);
  return int(i * 64) + 63 - clz(l3[i]);
 }
 static bool vacant(const Block& b) { return !(b.w[0] | b.w[1] | b.w[2] | b.w[3] | b.w[4] | b.w[5] | b.w[6] | b.w[7]); }
 u32 take() {
  if(!spare.empty()) {
   const u32 id= spare.back();
   spare.pop_back();
   return id;
  }
  blocks.push_back(Block{});
  return u32(blocks.size() - 1);
 }
 // 塊 b の中で、lo 以上で最小の値。無ければ -1。
 int low_next(u32 b, u32 lo) const {
  const u32 e= tab[b];
  if(e == 0) return -1;
  if(e & ONE) return (e ^ ONE) >= lo ? int(e ^ ONE) : -1;
  const Block& k= blocks[e - 1];
  u32 i= lo >> 6;
  if(const u64 d= k.w[i] >> (lo & 63)) return int(lo) + __builtin_ctzll(d);
  for(++i; i < 8; ++i)
   if(k.w[i]) return int(i * 64) + __builtin_ctzll(k.w[i]);
  return -1;
 }
 // 塊 b の中で、lo 以下で最大の値。無ければ -1。
 int low_prev(u32 b, u32 lo) const {
  const u32 e= tab[b];
  if(e == 0) return -1;
  if(e & ONE) return (e ^ ONE) <= lo ? int(e ^ ONE) : -1;
  const Block& k= blocks[e - 1];
  int i= int(lo >> 6);
  if(const u64 d= k.w[i] << (63 - (lo & 63))) return int(lo) - __builtin_clzll(d);
  for(--i; i >= 0; --i)
   if(k.w[i]) return i * 64 + 63 - __builtin_clzll(k.w[i]);
  return -1;
 }
 // y xor t が最小の要素 y。空なら -1。
 int xor_pick(u32 t) const {
  if(!l0) return -1;
  u32 b= pick(l0, t >> 27);
  b= b << 6 | pick(l1[b], t >> 21 & 63);
  b= b << 6 | pick(l2[b], t >> 15 & 63);
  b= b << 6 | pick(l3[b], t >> 9 & 63);
  const u32 e= tab[b];
  if(e & ONE) return int(b << 9 | (e ^ ONE));
  const Block& k= blocks[e - 1];
  u64 nz= 0;
  for(int i= 0; i < 8; ++i) nz|= u64(k.w[i] != 0) << i;
  const u32 wi= pick(nz, t >> 6 & 7);
  return int(b << 9 | wi << 6 | pick(k.w[wi], t & 63));
 }
public:
 // 空の集合。
 explicit SparseFastSet(int n= 0): n(n), nb((u32(n) + 511) >> 9), l1((nb >> 18) + 1), l2((nb >> 12) + 1), l3((nb >> 6) + 1), tab(nb) {}
 bool contains(int i) const {
  const u32 e= tab[u32(i) >> 9], lo= u32(i) & 511;
  if(e == 0) return false;
  if(e & ONE) return (e ^ ONE) == lo;
  return blocks[e - 1].w[lo >> 6] >> (lo & 63) & 1;
 }
 void insert(int i) {
  const u32 b= u32(i) >> 9, lo= u32(i) & 511;
  u32& e= tab[b];
  if(e == 0) {
   e= ONE | lo, mark(b);
  } else if(e & ONE) {
   const u32 other= e ^ ONE;
   if(other == lo) return;
   const u32 id= take();
   blocks[id].w[lo >> 6]|= u64(1) << (lo & 63);
   blocks[id].w[other >> 6]|= u64(1) << (other & 63);
   e= id + 1;
  } else blocks[e - 1].w[lo >> 6]|= u64(1) << (lo & 63);
 }
 void erase(int i) {
  const u32 b= u32(i) >> 9, lo= u32(i) & 511;
  u32& e= tab[b];
  if(e == 0) return;
  if(e & ONE) {
   if((e ^ ONE) != lo) return;
  } else {
   Block& k= blocks[e - 1];
   k.w[lo >> 6]&= ~(u64(1) << (lo & 63));
   if(k.w[lo >> 6] || !vacant(k)) return;
   spare.push_back(e - 1);
  }
  e= 0, unmark(b);
 }
 // i 以上で最小の要素。無ければ -1。
 int next(int i) const {
  if(i < 0) i= 0;
  if(i >= n) return -1;
  const u32 b= u32(i) >> 9;
  if(const int r= low_next(b, u32(i) & 511); r >= 0) return int(b << 9) | r;
  const int c= b + 1 < nb ? block_next(b + 1) : -1;
  return c < 0 ? -1 : int(u32(c) << 9) | low_next(u32(c), 0);
 }
 // i 以下で最大の要素。無ければ -1。
 int prev(int i) const {
  if(i >= n) i= n - 1;
  if(i < 0) return -1;
  const u32 b= u32(i) >> 9;
  if(const int r= low_prev(b, u32(i) & 511); r >= 0) return int(b << 9) | r;
  const int c= b ? block_prev(b - 1) : -1;
  return c < 0 ? -1 : int(u32(c) << 9) | low_prev(u32(c), 511);
 }
 // y xor x が最小になる要素 y。空なら -1。
 int xor_min(int x) const { return xor_pick(u32(x)); }
 // y xor x が最大になる要素 y。空なら -1。
 int xor_max(int x) const { return xor_pick(~u32(x)); }
};
