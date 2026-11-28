#pragma once
#include <cassert>
#include <cstdint>
#include <utility>
#include <vector>
// 256 bit の塊を並べ、塊の列の上に Fenwick (塊ごとの bit 数と 1 の数) を載せた動的ビット列。位置を指定して
// 1 bit を挿し、消し、[0, k) の 1 の数を数える。塊が満杯 (256 bit) になったら 128 bit ずつに割り、空になったら
// 外す。64 bit の境目を越える bit は、塊の中の語の境目の累積を持たないので、Fenwick の下りで塊を探して
// 塊の中で数える。二分木の BBST より浅く、procon-judge の self-dwm-insert-kth などで速い
// (記録は algo-notes の notes/dynamic-wavelet-matrix-problems.md)。
namespace dynamic_bit_vector_internal {
using u32= unsigned;
using u64= unsigned long long;

[[gnu::always_inline]] inline u64 low_mask(int k) {
 if(k <= 0) return 0;
 if(k >= 64) return ~u64(0);
 return (u64(1) << k) - 1;
}

struct DynamicBitVector {
 static constexpr int W= 4, CAP= 64 * W;
 struct Block {
  u64 w[W];
  int len;
 };
 std::vector<Block> blk;
 std::vector<int> fcnt, fones;  // 1-indexed の Fenwick。f[i] は塊 [i-lowbit(i), i)
 int n= 0;
 int total_ones= 0;

 DynamicBitVector()= default;

 [[gnu::always_inline]] int size() const { return n; }
 [[gnu::always_inline]] static int block_ones(const Block& b) {
  int c= 0;
  for(int i= 0; i < W; ++i) c+= __builtin_popcountll(b.w[i] & low_mask(b.len - 64 * i));
  return c;
 }
 [[gnu::always_inline]] static int prefix_ones(const Block& b, int off) {
  int c= 0, i= 0;
  for(; i + 64 <= off; i+= 64) c+= __builtin_popcountll(b.w[i / 64]);
  if(i < off) c+= __builtin_popcountll(b.w[i / 64] & low_mask(off - i));
  return c;
 }
 [[gnu::always_inline]] static bool get_bit(const Block& b, int off) { return (b.w[off >> 6] >> (off & 63)) & 1; }

 void rebuild() {
  int m= (int)blk.size();
  fcnt.assign(m + 1, 0);
  fones.assign(m + 1, 0);
  total_ones= 0;
  for(int i= 0; i < m; ++i) {
   fcnt[i + 1]= blk[i].len;
   fones[i + 1]= block_ones(blk[i]);
   total_ones+= fones[i + 1];
  }
  for(int i= 1; i <= m; ++i) {
   int j= i + (i & -i);
   if(j <= m) fcnt[j]+= fcnt[i], fones[j]+= fones[i];
  }
 }

 // k 番目の bit を含む塊 b と、その塊の中の位置 off。k == n のときは b == m, off == 0。
 // acc_ones には塊 b より前の 1 の数が入る。
 [[gnu::always_inline]] void find(int k, int& b, int& off, int& acc_ones) const {
  int m= (int)blk.size();
  if(k >= n) {
   b= m, off= 0, acc_ones= total_ones;
   return;
  }
  b= 0;
  int acc_cnt= 0;
  acc_ones= 0;
  int step= 1;
  while((step << 1) <= m) step<<= 1;
  for(; step; step>>= 1) {
   int nb= b + step;
   if(nb <= m && acc_cnt + fcnt[nb] <= k) {
    b= nb;
    acc_cnt+= fcnt[b];
    acc_ones+= fones[b];
   }
  }
  off= k - acc_cnt;
 }

 [[gnu::always_inline]] int rank1(int k) const {
  int b, off, acc;
  find(k, b, off, acc);
  if(b == (int)blk.size()) return acc;
  return acc + prefix_ones(blk[b], off);
 }

 // 位置 k の bit と、[0, k) の 1 の数。
 [[gnu::always_inline]] std::pair<bool, int> access_rank(int k) const {
  int b, off, acc;
  find(k, b, off, acc);
  assert(b < (int)blk.size());
  return {get_bit(blk[b], off), acc + prefix_ones(blk[b], off)};
 }

 [[gnu::always_inline]] bool access(int k) const { return access_rank(k).first; }

 [[gnu::always_inline]] static void insert_bit(Block& b, int off, bool bit) {
  int word= off >> 6, sh= off & 63;
  for(int i= W - 1; i > word; --i) b.w[i]= (b.w[i] << 1) | (b.w[i - 1] >> 63);
  u64 lo= b.w[word] & low_mask(sh);
  u64 hi= b.w[word] >> sh;
  b.w[word]= lo | (u64(bit) << sh) | (sh + 1 < 64 ? hi << (sh + 1) : 0);
  ++b.len;
 }
 [[gnu::always_inline]] static void remove_bit(Block& b, int off) {
  int word= off >> 6, sh= off & 63;
  b.w[word]= (b.w[word] & low_mask(sh)) | ((sh + 1 < 64 ? (b.w[word] >> (sh + 1)) : 0) << sh);
  if(word + 1 < W) b.w[word]|= (b.w[word + 1] & 1) << 63;
  for(int i= word + 1; i < W; ++i) {
   b.w[i]>>= 1;
   if(i + 1 < W) b.w[i]|= (b.w[i + 1] & 1) << 63;
  }
  --b.len;
  b.w[W - 1]&= low_mask(b.len - 64 * (W - 1));
 }

 void split_block(int b) {
  Block old= blk[b];
  Block lo{}, hi{};
  lo.len= 128;
  hi.len= old.len - 128;
  lo.w[0]= old.w[0];
  lo.w[1]= old.w[1];
  hi.w[0]= old.w[2];
  hi.w[1]= old.w[3];
  blk[b]= lo;
  blk.insert(blk.begin() + b + 1, hi);
  rebuild();
 }

 // 位置 k に bit を挿し、挿入前の [0, k) の 1 の数を返す。
 int insert_rank(int k, bool bit) {
  if(k == n) {
   if(blk.empty()) {
    blk.push_back(Block{});
    blk[0].len= 0;
    rebuild();
   }
   int b= (int)blk.size() - 1;
   if(blk[b].len == CAP) {
    split_block(b);
    ++b;
   }
   int ones_before= total_ones;
   insert_bit(blk[b], blk[b].len, bit);
   ++n;
   total_ones+= bit;
   for(int i= b + 1; i <= (int)blk.size(); i+= i & -i) fcnt[i]+= 1, fones[i]+= bit;
   return ones_before;
  }
  int b, off, acc;
  find(k, b, off, acc);
  if(blk[b].len == CAP) {
   split_block(b);
   find(k, b, off, acc);
  }
  int ones_before= acc + prefix_ones(blk[b], off);
  insert_bit(blk[b], off, bit);
  ++n;
  total_ones+= bit;
  for(int i= b + 1; i <= (int)blk.size(); i+= i & -i) fcnt[i]+= 1, fones[i]+= bit;
  return ones_before;
 }

 // 位置 k の bit を消し、消す前の [0, k) の 1 の数を返す。
 std::pair<bool, int> erase_rank(int k) {
  int b, off, acc;
  find(k, b, off, acc);
  bool bit= get_bit(blk[b], off);
  int ones_before= acc + prefix_ones(blk[b], off);
  remove_bit(blk[b], off);
  --n;
  total_ones-= bit;
  for(int i= b + 1; i <= (int)blk.size(); i+= i & -i) fcnt[i]-= 1, fones[i]-= bit;
  if(blk[b].len == 0) {
   blk.erase(blk.begin() + b);
   rebuild();
  } else if(blk[b].len < 64 && b + 1 < (int)blk.size() && blk[b].len + blk[b + 1].len <= CAP) {
   int add= blk[b + 1].len;
   for(int i= 0; i < add; ++i) insert_bit(blk[b], blk[b].len, get_bit(blk[b + 1], i));
   blk.erase(blk.begin() + b + 1);
   rebuild();
  }
  return {bit, ones_before};
 }
};
}  // namespace dynamic_bit_vector_internal
