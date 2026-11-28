#pragma once
#include <cassert>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>
// 256 bit の塊を並べ、各 bit に重み W を持たせた動的ビット列。塊の列の上に Fenwick (bit 数、1 の数、
// 0 と 1 の重みの和) を載せる。位置を指定して bit と重みを挿し、消し、[0, k) の 1 の数と、
// [0, k) の 0/1 の重みの和を返す。重みの配列のずらしは memmove、塊の中の部分和は分岐なしのマスク和で行う。
// 塊の語の境目を越える bit は、境目ごとに越える重みを足し引きする。
// 設計と書き比べの記録は algo-notes の notes/dynamic-wavelet-matrix-problems.md。
namespace dynamic_bit_vector_sum_internal {
using u32= unsigned;
using u64= unsigned long long;

[[gnu::always_inline]] inline u64 low_mask(int k) {
 if(k <= 0) return 0;
 if(k >= 64) return ~u64(0);
 return (u64(1) << k) - 1;
}

template <class W> struct DynamicBitVectorSum {
 static constexpr int WORDS= 4, CAP= 64 * WORDS;
 struct Block {
  u64 w[WORDS];
  W wt[CAP];
  W p0[WORDS], p1[WORDS];  // 語の境目 [0, 64*i) の 0/1 の重みの和
  W tot0, tot1;            // 塊全体の 0/1 の重みの和
  int len;
 };
 std::vector<Block> blk;
 std::vector<int> fcnt, fones;
 std::vector<W> fsum0, fsum1;
 int n= 0;

 DynamicBitVectorSum()= default;

 [[gnu::always_inline]] int size() const { return n; }
 [[gnu::always_inline]] static int pop_ones(const Block& b) {
  int c= 0;
  for(int i= 0; i < WORDS; ++i) c+= __builtin_popcountll(b.w[i] & low_mask(b.len - 64 * i));
  return c;
 }
 [[gnu::always_inline]] static int prefix_ones(const Block& b, int off) {
  int c= 0, i= 0;
  for(; i + 64 <= off; i+= 64) c+= __builtin_popcountll(b.w[i / 64]);
  if(i < off) c+= __builtin_popcountll(b.w[i / 64] & low_mask(off - i));
  return c;
 }
 [[gnu::always_inline]] static bool get_bit(const Block& b, int off) { return (b.w[off >> 6] >> (off & 63)) & 1; }

 [[gnu::always_inline]] static void rebuild_block(Block& b) {
  W c0= 0, c1= 0;
  for(int i= 0; i < WORDS; ++i) {
   b.p0[i]= c0;
   b.p1[i]= c1;
   int from= 64 * i, to= 64 * (i + 1);
   if(to > b.len) to= b.len;
   for(int j= from; j < to; ++j) {
    if(get_bit(b, j)) c1+= b.wt[j];
    else c0+= b.wt[j];
   }
  }
  b.tot0= c0;
  b.tot1= c1;
 }

 void rebuild() {
  int m= (int)blk.size();
  fcnt.assign(m + 1, 0);
  fones.assign(m + 1, 0);
  fsum0.assign(m + 1, W());
  fsum1.assign(m + 1, W());
  for(int i= 0; i < m; ++i) {
   rebuild_block(blk[i]);
   fcnt[i + 1]= blk[i].len;
   fones[i + 1]= pop_ones(blk[i]);
   fsum0[i + 1]= blk[i].tot0;
   fsum1[i + 1]= blk[i].tot1;
  }
  for(int i= 1; i <= m; ++i) {
   int j= i + (i & -i);
   if(j <= m) fcnt[j]+= fcnt[i], fones[j]+= fones[i], fsum0[j]+= fsum0[i], fsum1[j]+= fsum1[i];
  }
 }

 // k 番目の bit を含む塊 b と、その塊の中の位置 off。k == n のときは b == m, off == 0。
 // acc_ones には塊 b より前の 1 の数が入る。
 [[gnu::always_inline]] void find(int k, int& b, int& off, int& acc_ones) const {
  int m= (int)blk.size();
  if(k >= n) {
   b= m, off= 0, acc_ones= 0;
   for(int i= m; i > 0; i-= i & -i) acc_ones+= fones[i];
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

 [[gnu::always_inline]] W fenwick_sum(const std::vector<W>& f, int b) const {
  W s= W();
  for(int i= b; i > 0; i-= i & -i) s+= f[i];
  return s;
 }

 [[gnu::always_inline]] int rank1(int k) const {
  int b, off, acc;
  find(k, b, off, acc);
  if(b == (int)blk.size()) return acc;
  return acc + prefix_ones(blk[b], off);
 }

 [[gnu::always_inline]] std::pair<bool, int> access_rank(int k) const {
  int b, off, acc;
  find(k, b, off, acc);
  assert(b < (int)blk.size());
  return {get_bit(blk[b], off), acc + prefix_ones(blk[b], off)};
 }

 [[gnu::always_inline]] bool access(int k) const { return access_rank(k).first; }

 // 塊 b の [0, off) の 0/1 の重みの和。
 [[gnu::always_inline]] static W prefix0(const Block& b, int off) {
  int word= off >> 6;
  if(word == WORDS) return b.tot0;
  int base= word * 64, lim= off - base;
  u64 mask= ~b.w[word];
  W s= b.p0[word];
  for(int i= 0; i < lim; ++i) s+= b.wt[base + i] & (-(W)((mask >> i) & 1));
  return s;
 }
 [[gnu::always_inline]] static W prefix1(const Block& b, int off) {
  int word= off >> 6;
  if(word == WORDS) return b.tot1;
  int base= word * 64, lim= off - base;
  u64 mask= b.w[word];
  W s= b.p1[word];
  for(int i= 0; i < lim; ++i) s+= b.wt[base + i] & (-(W)((mask >> i) & 1));
  return s;
 }
 [[gnu::always_inline]] W sum0_prefix(int k) const {
  int b, off, acc;
  find(k, b, off, acc);
  if(b == (int)blk.size()) return fenwick_sum(fsum0, b);
  return fenwick_sum(fsum0, b) + prefix0(blk[b], off);
 }
 [[gnu::always_inline]] W sum1_prefix(int k) const {
  int b, off, acc;
  find(k, b, off, acc);
  if(b == (int)blk.size()) return fenwick_sum(fsum1, b);
  return fenwick_sum(fsum1, b) + prefix1(blk[b], off);
 }
 [[gnu::always_inline]] W sum_all_prefix(int k) const { return sum0_prefix(k) + sum1_prefix(k); }
 [[gnu::always_inline]] W sum0(int l, int r) const { return sum0_prefix(r) - sum0_prefix(l); }
 [[gnu::always_inline]] W sum1(int l, int r) const { return sum1_prefix(r) - sum1_prefix(l); }
 [[gnu::always_inline]] W sum_all(int l, int r) const { return sum_all_prefix(r) - sum_all_prefix(l); }

 [[gnu::always_inline]] static void insert_bit(Block& b, int off, bool bit, W w) {
  int word= off >> 6, sh= off & 63, old_len= b.len;
  bool cross_bit[WORDS]= {};
  W cross_w[WORDS]= {};
  for(int i= word + 1; i < WORDS; ++i) {
   int pos= 64 * i - 1;
   if(pos < old_len) {
    cross_bit[i]= get_bit(b, pos);
    cross_w[i]= b.wt[pos];
   }
  }
  if(b.len > off) std::memmove(b.wt + off + 1, b.wt + off, (std::size_t)(b.len - off) * sizeof(W));
  for(int i= WORDS - 1; i > word; --i) b.w[i]= (b.w[i] << 1) | (b.w[i - 1] >> 63);
  u64 lo= b.w[word] & low_mask(sh);
  u64 hi= b.w[word] >> sh;
  b.w[word]= lo | (u64(bit) << sh) | (sh + 1 < 64 ? hi << (sh + 1) : 0);
  b.wt[off]= w;
  ++b.len;
  for(int i= word + 1; i < WORDS; ++i) {
   if(bit) b.p1[i]+= w;
   else b.p0[i]+= w;
   if(cross_w[i]) {
    if(cross_bit[i]) b.p1[i]-= cross_w[i];
    else b.p0[i]-= cross_w[i];
   }
  }
 }
 [[gnu::always_inline]] static void erase_bit(Block& b, int off) {
  int word= off >> 6, sh= off & 63, old_len= b.len;
  bool bit= get_bit(b, off);
  W w= b.wt[off];
  bool enter_bit[WORDS]= {};
  W enter_w[WORDS]= {};
  for(int i= word + 1; i < WORDS; ++i) {
   int pos= 64 * i;
   if(pos < old_len) {
    enter_bit[i]= get_bit(b, pos);
    enter_w[i]= b.wt[pos];
   }
  }
  b.w[word]= (b.w[word] & low_mask(sh)) | ((sh + 1 < 64 ? (b.w[word] >> (sh + 1)) : 0) << sh);
  if(word + 1 < WORDS) b.w[word]|= (b.w[word + 1] & 1) << 63;
  for(int i= word + 1; i < WORDS; ++i) {
   b.w[i]>>= 1;
   if(i + 1 < WORDS) b.w[i]|= (b.w[i + 1] & 1) << 63;
  }
  if(off + 1 < b.len) std::memmove(b.wt + off, b.wt + off + 1, (std::size_t)(b.len - off - 1) * sizeof(W));
  --b.len;
  b.w[WORDS - 1]&= low_mask(b.len - 64 * (WORDS - 1));
  for(int i= word + 1; i < WORDS; ++i) {
   if(bit) b.p1[i]-= w;
   else b.p0[i]-= w;
   if(enter_w[i]) {
    if(enter_bit[i]) b.p1[i]+= enter_w[i];
    else b.p0[i]+= enter_w[i];
   }
  }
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
  for(int i= 0; i < 128; ++i) lo.wt[i]= old.wt[i];
  for(int i= 128; i < old.len; ++i) hi.wt[i - 128]= old.wt[i];
  rebuild_block(lo);
  rebuild_block(hi);
  blk[b]= lo;
  blk.insert(blk.begin() + b + 1, hi);
  rebuild();
 }

 // 位置 k に bit と重みを挿し、挿入前の [0, k) の 1 の数を返す。
 int insert_rank(int k, bool bit, W w) {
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
   int ones_before= rank1(n);
   insert_bit(blk[b], blk[b].len, bit, w);
   ++n;
   for(int i= b + 1; i <= (int)blk.size(); i+= i & -i) {
    fcnt[i]+= 1;
    fones[i]+= bit;
    if(bit) fsum1[i]+= w;
    else fsum0[i]+= w;
   }
   return ones_before;
  }
  int b, off, acc;
  find(k, b, off, acc);
  if(blk[b].len == CAP) {
   split_block(b);
   find(k, b, off, acc);
  }
  int ones_before= acc + prefix_ones(blk[b], off);
  insert_bit(blk[b], off, bit, w);
  ++n;
  for(int i= b + 1; i <= (int)blk.size(); i+= i & -i) {
   fcnt[i]+= 1;
   fones[i]+= bit;
   if(bit) fsum1[i]+= w;
   else fsum0[i]+= w;
  }
  return ones_before;
 }

 struct EraseRes {
  bool bit;
  int ones_before;
  W weight;
 };
 // 位置 k の bit と重みを消し、消す前の [0, k) の 1 の数と、消した重みを返す。
 EraseRes erase_rank(int k) {
  int b, off, acc;
  find(k, b, off, acc);
  bool bit= get_bit(blk[b], off);
  int ones_before= acc + prefix_ones(blk[b], off);
  W w= blk[b].wt[off];
  erase_bit(blk[b], off);
  --n;
  for(int i= b + 1; i <= (int)blk.size(); i+= i & -i) {
   fcnt[i]-= 1;
   fones[i]-= bit;
   if(bit) fsum1[i]-= w;
   else fsum0[i]-= w;
  }
  if(blk[b].len == 0) {
   blk.erase(blk.begin() + b);
   rebuild();
  } else if(blk[b].len < 64 && b + 1 < (int)blk.size() && blk[b].len + blk[b + 1].len <= CAP) {
   int add= blk[b + 1].len;
   for(int i= 0; i < add; ++i) insert_bit(blk[b], blk[b].len, get_bit(blk[b + 1], i), blk[b + 1].wt[i]);
   blk.erase(blk.begin() + b + 1);
   rebuild();
  }
  return {bit, ones_before, w};
 }
};
}  // namespace dynamic_bit_vector_sum_internal
