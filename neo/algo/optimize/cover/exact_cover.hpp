#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>
// exact cover (Knuth の Algorithm X) の被覆をすべて列挙する。列は [0, primary) が主の列 (ちょうど 1 回覆う)、
// [primary, primary + secondary) が従の列 (高々 1 回覆う)。rows[i] は行 i が覆う列の番号の列で、同じ列は 2 回出ない。
// - 見つけた被覆ごとに、選んだ行の番号を selected に入れて out(selected) を呼ぶ。selected は探索で選んだ順。
// - out が bool を返す型なら、false を返した時点で探索を止める。void を返すなら全部を列挙する。
// - 主の列を 1 つも覆わない行 (空の行、従の列だけを覆う行) は選ばない。主の列が 0 列なら、空の被覆を 1 回だけ渡す。
// 列の選び方は、残っている行がいちばん少ない主の列 (MRV)。列と行をビット列で持つ: 列 c を覆う行のビット列 colbits[c]、
// 行 r が覆う列のビット列 rowbits[r]、行 r と列を共有する行 (r 自身を含む) のビット列 conflict[r] を作る。行 r を選ぶと、
// 残っている行を active &= ~conflict[r] で落とし、残っている主の列から rowbits[r] の列を落とす。行 r の候補は、選んだ主の
// 列を覆う行のビット列と active の積から取り出す。1 節の手数は、残っている主の列の数 × 行の数 / 64 語 (MRV の走査) と、
// 行を選ぶたびに 2 × 行の数 / 64 語 + 主の列の数 / 64 語。作業領域は行の数 R、列の数 C に対して
// (R^2 + 2RC) / 8 byte ほど (R = 2000、C = 500 で約 700 KB)。前計算に、行の長さの和 × R / 64 語かかる。
// 行の数が数千を超えると R^2 の記憶域と MRV の走査が重くなるので、行が多い疎な入力には dancing links のほうが向く。
namespace exact_cover_internal {
template <class F>
[[gnu::always_inline]] inline bool emit(const F& out, std::vector<int>& sel) {
 if constexpr (std::is_same_v<std::invoke_result_t<const F&, std::vector<int>&>, bool>) {
  return !out(sel);
 } else {
  out(sel);
  return false;
 }
}
}  // namespace exact_cover_internal
template <class F>
void exact_cover(int primary, int secondary, const std::vector<std::vector<int>>& rows, const F& out) {
 assert(primary >= 0 && secondary >= 0);
 const int C= primary + secondary;
 const int nrows= int(rows.size());
 std::vector<int> orig;
 orig.reserve(nrows);
 std::vector<int> seen(C, -1);
 for(int i= 0; i < nrows; ++i) {
  bool usable= false;
  for(int c: rows[i]) {
   assert(0 <= c && c < C && seen[c] != i);
   seen[c]= i;
   if(c < primary) usable= true;
  }
  if(usable) orig.push_back(i);
 }
 std::vector<int> sel;
 sel.reserve(std::min(primary, nrows));
 if(primary == 0) {
  exact_cover_internal::emit(out, sel);
  return;
 }
 const int R= int(orig.size());
 if(R == 0) return;
 const int W= (R + 63) >> 6, CW= (C + 63) >> 6, PW= (primary + 63) >> 6;
 std::vector<std::uint64_t> colbits(std::size_t(C) * W, 0), rowbits(std::size_t(R) * CW, 0);
 for(int r= 0; r < R; ++r)
  for(int c: rows[orig[r]]) {
   colbits[std::size_t(c) * W + (r >> 6)]|= std::uint64_t(1) << (r & 63);
   rowbits[std::size_t(r) * CW + (c >> 6)]|= std::uint64_t(1) << (c & 63);
  }
 std::vector<std::uint64_t> conflict(std::size_t(R) * W, 0);
 for(int r= 0; r < R; ++r) {
  std::uint64_t* cr= conflict.data() + std::size_t(r) * W;
  const std::uint64_t* rb= rowbits.data() + std::size_t(r) * CW;
  for(int w= 0; w < CW; ++w)
   for(std::uint64_t x= rb[w]; x; x&= x - 1) {
    const std::uint64_t* cc= colbits.data() + std::size_t((w << 6) + __builtin_ctzll(x)) * W;
    for(int t= 0; t < W; ++t) cr[t]|= cc[t];
   }
 }
 const int maxd= std::min(primary, R) + 1;
 std::vector<std::uint64_t> act(std::size_t(maxd) * W), pr(std::size_t(maxd) * PW);
 for(int w= 0; w < W; ++w) act[w]= ~std::uint64_t(0);
 if(R & 63) act[W - 1]= (std::uint64_t(1) << (R & 63)) - 1;
 for(int c= 0; c < primary; ++c) pr[c >> 6]|= std::uint64_t(1) << (c & 63);
 auto dfs= [&](auto&& self, int depth) -> bool {
  const std::uint64_t* a= act.data() + std::size_t(depth) * W;
  const std::uint64_t* p= pr.data() + std::size_t(depth) * PW;
  bool any= false;
  for(int w= 0; w < PW; ++w) any= any || p[w];
  if(!any) return exact_cover_internal::emit(out, sel);
  int best= -1, bestcnt= 0x7fffffff;
  for(int w= 0; w < PW && bestcnt > 1; ++w) {
   for(std::uint64_t x= p[w]; x; x&= x - 1) {
    const int c= (w << 6) + __builtin_ctzll(x);
    const std::uint64_t* cc= colbits.data() + std::size_t(c) * W;
    int cnt= 0;
    for(int t= 0; t < W; ++t) cnt+= __builtin_popcountll(cc[t] & a[t]);
    if(cnt == 0) return false;
    if(cnt < bestcnt) {
     bestcnt= cnt, best= c;
     if(cnt == 1) break;
    }
   }
  }
  const std::uint64_t* cb= colbits.data() + std::size_t(best) * W;
  std::uint64_t* na= act.data() + std::size_t(depth + 1) * W;
  std::uint64_t* np= pr.data() + std::size_t(depth + 1) * PW;
  for(int w= 0; w < W; ++w)
   for(std::uint64_t x= cb[w] & a[w]; x; x&= x - 1) {
    const int r= (w << 6) + __builtin_ctzll(x);
    const std::uint64_t* cr= conflict.data() + std::size_t(r) * W;
    for(int t= 0; t < W; ++t) na[t]= a[t] & ~cr[t];
    const std::uint64_t* rb= rowbits.data() + std::size_t(r) * CW;
    for(int t= 0; t < PW; ++t) np[t]= p[t] & ~rb[t];
    sel.push_back(orig[r]);
    if(self(self, depth + 1)) return true;
    sel.pop_back();
   }
  return false;
 };
 dfs(dfs, 0);
}
