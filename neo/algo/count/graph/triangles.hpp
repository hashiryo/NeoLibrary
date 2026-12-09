#pragma once
#include <algorithm>
#include <numeric>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 単純無向グラフ (多重辺と自己ループは無い前提) の三角形を 1 つずつ渡す。三角形 {a, b, c} ごとに f(a, b, c) をちょうど 1 回
// 呼ぶ。3 頂点の順は、内部で頂点を (次数, 番号) の順位に並べ、順位が最大の頂点 c の回で 1 回だけ呼ぶ決まりで、c の回の中は
// c へ入る辺の相手 a の順位の昇順、a から出る辺の相手 b の順位の昇順 (どの三角形も a < b < c の順位になる)。f に渡すのは
// 入力の頂点の番号で、呼ぶ順は c、a、b のどれも内部の順位の昇順。
// 中身は、procon-judge の yosupo-enumerate-triangles (N, M <= 1e5) で書き比べた bitset_hybrid の提出と同じ形。行き先の多い
// 頂点 (出次数が 4 · ceil(n / 64) を超える頂点) だけ、行き先を bitset で持つ。c の回では、まず c へ入る辺の相手 a を印の
// 配列に置き、重い a の走査の手間が見合えば c へ入る辺の bitset も作る。a と c の共通の行き先は、a の bitset と c へ入る辺の
// bitset の AND の popcount で大きさを見てから、bit を拾うか、bit を拾わずに短い方の列 (c へ入る辺か a から出る辺) を走査して
// membership を引くかを選ぶ。まばらなグラフでは印の配列の走査だけになる。値や重みは持たない (和などは f の中で足す)。
// 前処理 (次数の順位、CSR、bitset) も呼び出しの中で行う。O(N log N + M log M + M · ceil(N / 64) + M√M)。
// f は三角形の数だけ呼ばれるので、1 回の呼び出しを軽くしておく (呼ぶ側のループに展開させるため always_inline)。
template <EdgeRange Es, class F> [[gnu::always_inline]] inline void for_each_triangle(int n, const Es& es, const F& f) {
 const int m= (int)es.size();
 std::vector<int> deg(n, 0);
 for(const auto& [u, v]: es) ++deg[u], ++deg[v];
 // (次数, 番号) の順位。
 std::vector<int> ord(n), rank(n);
 std::iota(ord.begin(), ord.end(), 0);
 std::sort(ord.begin(), ord.end(), [&](int p, int q) { return deg[p] != deg[q] ? deg[p] < deg[q] : p < q; });
 for(int i= 0; i < n; ++i) rank[ord[i]]= i;
 // 向きを付けた辺を (小, 大) の順に並べ、in と out の CSR を組む。行き先はどちらも昇順に詰まる。
 std::vector<int> ea(m), eb(m), ord2(m);
 for(int i= 0; i < m; ++i) {
  const auto& [u, v]= es[i];
  int p= rank[u], q= rank[v];
  if(p > q) std::swap(p, q);
  ea[i]= p, eb[i]= q, ord2[i]= i;
 }
 std::sort(ord2.begin(), ord2.end(), [&](int p, int q) { return ea[p] != ea[q] ? ea[p] < ea[q] : eb[p] < eb[q]; });
 std::vector<int> out_head(n + 1, 0), in_head(n + 1, 0);
 for(int i= 0; i < m; ++i) ++out_head[ea[i] + 1], ++in_head[eb[i] + 1];
 for(int i= 0; i < n; ++i) out_head[i + 1]+= out_head[i], in_head[i + 1]+= in_head[i];
 std::vector<int> out_list(m), in_list(m);
 {
  std::vector<int> op(out_head.begin(), out_head.end() - 1), ip(in_head.begin(), in_head.end() - 1);
  for(int t= 0; t < m; ++t) {
   const int i= ord2[t];
   out_list[op[ea[i]]++]= eb[i];
   in_list[ip[eb[i]]++]= ea[i];
  }
 }
 // 行き先の多い頂点だけ bitset を持つ。1 回の AND (words 語) に見合うかで決める。
 const int words= (n + 63) >> 6;
 std::vector<int> bits_head(n, -1);
 std::vector<unsigned long long> bits_pool;
 const long long thr= (long long)words * 4;
 for(int a= 0; a < n; ++a) {
  if(out_head[a + 1] - out_head[a] <= thr) continue;
  bits_head[a]= (int)bits_pool.size();
  bits_pool.resize(bits_pool.size() + words, 0ULL);
  unsigned long long* dst= bits_pool.data() + bits_head[a];
  for(int j= out_head[a]; j < out_head[a + 1]; ++j) dst[out_list[j] >> 6]|= 1ULL << (out_list[j] & 63);
 }
 std::vector<unsigned int> mark(n, 0);
 std::vector<unsigned long long> in_bits(words), cur(words);
 unsigned int st= 0;
 for(int c= 0; c < n; ++c) {
  const int ih= in_head[c], ie= in_head[c + 1], ilen= ie - ih;
  if(ilen == 0) continue;
  ++st;
  for(int i= ih; i < ie; ++i) mark[in_list[i]]= st;
  // 重い a の走査の手間が bitset の下ごしらえに見合うなら、in(c) の bitset も作る。
  long long heavy_scan= 0;
  int heavy_cnt= 0;
  for(int i= ih; i < ie; ++i) {
   const int a= in_list[i];
   if(bits_head[a] >= 0) heavy_scan+= out_head[a + 1] - out_head[a], ++heavy_cnt;
  }
  const bool use_bits= heavy_cnt >= 1 && heavy_scan > (long long)words * 4;
  if(use_bits) {
   std::fill(in_bits.begin(), in_bits.end(), 0ULL);
   for(int i= ih; i < ie; ++i) {
    const int a= in_list[i];
    in_bits[a >> 6]|= 1ULL << (a & 63);
   }
  }
  const int vc= ord[c];
  for(int i= ih; i < ie; ++i) {
   const int a= in_list[i];
   const int bh= bits_head[a], olen= out_head[a + 1] - out_head[a], va= ord[a];
   if(bh >= 0 && use_bits) {
    const unsigned long long* src= bits_pool.data() + bh;
    long long cnt= 0;
    for(int t= 0; t < words; ++t) {
     cur[t]= src[t] & in_bits[t];
     cnt+= __builtin_popcountll(cur[t]);
    }
    if(words + 2 * cnt < std::min(ilen, olen)) {
     // 共通部分が短い: 立っている bit を拾う。
     for(int t= 0; t < words; ++t) {
      unsigned long long w= cur[t];
      const int base= t << 6;
      while(w) {
       const int b= base + __builtin_ctzll(w);
       f(va, ord[b], vc);
       w&= w - 1;
      }
     }
    } else if(ilen < olen) {
     // c に入る辺を走査し、a の bitset で membership を引く。
     for(int t2= ih; t2 < ie; ++t2) {
      const int b= in_list[t2];
      if((src[b >> 6] >> (b & 63)) & 1ULL) f(va, ord[b], vc);
     }
    } else {
     for(int j= out_head[a], je= out_head[a + 1]; j < je; ++j) {
      const int b= out_list[j];
      if(mark[b] == st) f(va, ord[b], vc);
     }
    }
   } else {
    for(int j= out_head[a], je= out_head[a + 1]; j < je; ++j) {
     const int b= out_list[j];
     if(mark[b] == st) f(va, ord[b], vc);
    }
   }
  }
 }
}
