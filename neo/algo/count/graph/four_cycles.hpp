#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (頂点 n 個、多重辺も可、自己ループは無い前提) の各辺を含む C4 (4 辺の閉路) の個数。答えの ans[i] は、4 辺
// i, x, y, z が C4 に同型な部分グラフを作る x, y, z の非順序組の数。同じ両端の辺は重み (本数) にまとめて単純な重みつき
// グラフにしてから数え、圧縮した辺の答えを元の辺に配る。4 辺の組合せの数なので答えは long long が要る (多重辺が重なると
// 4.2e14 ほどになる)。
// 数え方は、頂点を (次数, 番号) の順に並べ、各 C4 を 4 頂点のうち順位が最大の頂点 v の回で 1 回だけ数える。v の下位の
// 隣接 w と、w の下位の隣接 x を回り、2 歩の道 v→w→x ごとに、w 以外を通る v→x の 2 歩の道の重みを辺 (v,w) と (w,x) に配る。
// 2 歩の道は 2 回走査し、1 回目で c[x] = Σ_w w(v,w) w(w,x) を足し、2 回目で w を通る分 w(v,w) w(w,x) を引いて配る (c は
// 世代の印 tag で戻さずに使う)。隣接は順位の (小, 大) の out と in の CSR に置き、out の列は行き先の昇順に並べる (短い列は
// 挿入ソート)。前処理 (圧縮、次数、順位、CSR、整列) も呼び出しの中で行う。全体で O(N + M log M + M√M)。
// 単純 (同じ両端の辺が無い) で、2 歩の道を歩くより bitset の popcount が安いときは、1 回目の走査を
// c[x] = |N(x) ∩ N(v) ∩ [0, v)| の popcount に置き換える。bitset の道に入るのは、次の 3 つをすべて満たすとき。
//   1. 圧縮した辺の重みがすべて 1 (同じ両端の辺が無い)。
//   2. n · ceil(n / 64) · 8 <= 2^26 (頂点ごとの bitset の表が 64 MiB 以下)。
//   3. Σ_w (入次数(w) + 出次数(w)) · 出次数(w) > 4 · n^3 / 192 (2 回の走査の手間が、popcount を並べる手間の 4 倍を超える。
//      右辺は Σ_v v · ceil(v / 64) ≈ n^3 / 192 語の AND と popcount)。
// procon-judge の yosupo-counting-c4 (N, M <= 3e5) で書き比べた simple_bitset の提出を、前処理も含めて写したもの。
namespace four_cycles_internal {
struct Ent {
 int to, w, eid;
};
}  // namespace four_cycles_internal
template <EdgeRange Es> std::vector<long long> four_cycles_per_edge(int n, const Es& es) {
 using Ent= four_cycles_internal::Ent;
 const int m= (int)es.size();
 // 同じ両端の辺をまとめて、重み (本数) つきの単純なグラフにする。
 std::vector<int> lo(m), hi(m), ord(m);
 for(int i= 0; i < m; ++i) {
  const auto& [u, v]= es[i];
  lo[i]= u < v ? u : v, hi[i]= u < v ? v : u, ord[i]= i;
 }
 std::sort(ord.begin(), ord.end(), [&](int x, int y) { return lo[x] != lo[y] ? lo[x] < lo[y] : hi[x] < hi[y]; });
 std::vector<int> ca, cb, cw, edge_class(m, 0);
 for(int i= 0; i < m; ++i) {
  const int e= ord[i];
  if(ca.empty() || ca.back() != lo[e] || cb.back() != hi[e]) ca.push_back(lo[e]), cb.push_back(hi[e]), cw.push_back(0);
  ++cw.back(), edge_class[e]= (int)ca.size() - 1;
 }
 const int k= (int)ca.size();
 bool simple= true;
 for(int i= 0; i < k; ++i)
  if(cw[i] != 1) simple= false;
 // 次数と (次数, 番号) の順位 (数え上げのソート)。
 std::vector<int> deg(n, 0);
 for(int i= 0; i < k; ++i) ++deg[ca[i]], ++deg[cb[i]];
 int mx= 0;
 for(int v= 0; v < n; ++v)
  if(deg[v] > mx) mx= deg[v];
 std::vector<int> bkt(mx + 1, 0);
 for(int v= 0; v < n; ++v) ++bkt[deg[v]];
 for(int d= 0, s= 0; d <= mx; ++d) {
  const int t= bkt[d];
  bkt[d]= s, s+= t;
 }
 std::vector<int> rank(n);
 for(int v= 0; v < n; ++v) rank[v]= bkt[deg[v]]++;
 // 順位での両端 (小, 大) と、out と in の CSR。
 std::vector<int> ea(k), eb(k), oh(n + 1, 0), ih(n + 1, 0);
 for(int i= 0; i < k; ++i) {
  int p= rank[ca[i]], q= rank[cb[i]];
  if(p > q) std::swap(p, q);
  ea[i]= p, eb[i]= q, ++oh[p + 1], ++ih[q + 1];
 }
 for(int v= 0; v < n; ++v) oh[v + 1]+= oh[v], ih[v + 1]+= ih[v];
 std::vector<Ent> outl(k), inl(k);
 {
  std::vector<int> op(oh.begin(), oh.end() - 1), ip(ih.begin(), ih.end() - 1);
  for(int i= 0; i < k; ++i) {
   outl[op[ea[i]]++]= Ent{eb[i], cw[i], i};
   inl[ip[eb[i]]++]= Ent{ea[i], cw[i], i};
  }
 }
 // out の列を行き先の昇順に。短い列は挿入ソート。
 for(int v= 0; v < n; ++v) {
  Ent* p= outl.data() + oh[v];
  const int len= oh[v + 1] - oh[v];
  if(len <= 8) {
   for(int i= 1; i < len; ++i) {
    const Ent t= p[i];
    int j= i - 1;
    while(j >= 0 && p[j].to > t.to) p[j + 1]= p[j], --j;
    p[j + 1]= t;
   }
  } else
   std::sort(p, p + len, [](const Ent& s, const Ent& t) { return s.to < t.to; });
 }
 std::vector<int> ptr(n, 0), tag(n, 0);
 std::vector<long long> c(n, 0), res(k, 0);
 // bitset の道に入るかを見る。
 const int words= (n + 63) >> 6;
 std::vector<unsigned long long> nb;
 bool use_bits= simple;
 if(use_bits && (long long)n * words * 8 <= (1LL << 26)) {
  long long walk= 0;  // 2 回の走査の手間
  for(int w= 0; w < n; ++w) walk+= (long long)(ih[w + 1] - ih[w] + oh[w + 1] - oh[w]) * (oh[w + 1] - oh[w]);
  const long long popcnt_cost= (long long)n * n * n / 192;
  if(walk > 4 * popcnt_cost) {
   nb.assign((std::size_t)n * words, 0ULL);
   for(int v= 0; v < n; ++v) {
    unsigned long long* dst= nb.data() + (std::size_t)v * words;
    for(int j= ih[v]; j < ih[v + 1]; ++j) dst[inl[j].to >> 6]|= 1ULL << (inl[j].to & 63);
    for(int j= oh[v]; j < oh[v + 1]; ++j) dst[outl[j].to >> 6]|= 1ULL << (outl[j].to & 63);
   }
  } else
   use_bits= false;
 } else
  use_bits= false;
 if(use_bits) {
  // 1 回目を popcount で、2 回目を 2 歩の道の走査で。
  const unsigned long long* bs= nb.data();
  for(int v= 0; v < n; ++v) {
   const int vb= ih[v], ve= ih[v + 1];
   if(ve - vb >= 2) {
    const int fullw= v >> 6, partb= v & 63;
    const unsigned long long lastmask= (partb == 0) ? 0ULL : ((1ULL << partb) - 1);
    const unsigned long long* bv= bs + (std::size_t)v * words;
    for(int x= 0; x < v; ++x) {
     const unsigned long long* bx= bs + (std::size_t)x * words;
     long long s= 0;
     for(int t= 0; t < fullw; ++t) s+= __builtin_popcountll(bx[t] & bv[t]);
     if(partb) s+= __builtin_popcountll(bx[fullw] & bv[fullw] & lastmask);
     c[x]= s;
    }
    for(int i= vb; i < ve; ++i) {
     const int w= inl[i].to;
     long long t= 0;
     for(int j= ih[w], je= ih[w + 1]; j < je; ++j) {
      const long long val= c[inl[j].to] - 1;
      t+= val;
      res[inl[j].eid]+= val;
     }
     for(int j= oh[w], je= oh[w] + ptr[w]; j < je; ++j) {
      const long long val= c[outl[j].to] - 1;
      t+= val;
      res[outl[j].eid]+= val;
     }
     res[inl[i].eid]+= t;
    }
   }
   for(int i= vb; i < ve; ++i) ++ptr[inl[i].to];
  }
 } else {
  // 1 回目: c[x] に道の重みの積を足す。2 回目: w を通る分を引いて辺に配る。
  int st= 0;
  for(int v= 0; v < n; ++v) {
   const int vb= ih[v], ve= ih[v + 1];
   if(ve - vb >= 2) {
    ++st;
    for(int i= vb; i < ve; ++i) {
     const int w= inl[i].to;
     const long long w1= inl[i].w;
     for(int j= ih[w], je= ih[w + 1]; j < je; ++j) {
      const int x= inl[j].to;
      const long long p= w1 * inl[j].w;
      if(tag[x] != st) tag[x]= st, c[x]= p;
      else c[x]+= p;
     }
     for(int j= oh[w], je= oh[w] + ptr[w]; j < je; ++j) {
      const int x= outl[j].to;
      const long long p= w1 * outl[j].w;
      if(tag[x] != st) tag[x]= st, c[x]= p;
      else c[x]+= p;
     }
    }
    for(int i= vb; i < ve; ++i) {
     const int w= inl[i].to;
     const long long w1= inl[i].w;
     long long t= 0;
     for(int j= ih[w], je= ih[w + 1]; j < je; ++j) {
      const int x= inl[j].to;
      const long long w2= inl[j].w, val= c[x] - w1 * w2;
      t+= val * w2;
      res[inl[j].eid]+= val * w1;
     }
     for(int j= oh[w], je= oh[w] + ptr[w]; j < je; ++j) {
      const int x= outl[j].to;
      const long long w2= outl[j].w, val= c[x] - w1 * w2;
      t+= val * w2;
      res[outl[j].eid]+= val * w1;
     }
     res[inl[i].eid]+= t;
    }
   }
   for(int i= vb; i < ve; ++i) ++ptr[inl[i].to];
  }
 }
 std::vector<long long> ans(m, 0);
 for(int e= 0; e < m; ++e) ans[e]= res[edge_class[e]];
 return ans;
}
