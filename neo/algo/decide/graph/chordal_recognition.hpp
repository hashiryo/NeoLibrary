#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/core/graph/adjacency.hpp"
// 弦グラフ (長さ 4 以上の誘導閉路を持たない無向グラフ) の判定。弦グラフなら完全除去順序 (PEO) を、
// そうでなければ長さ 4 以上の誘導閉路を返す。最大基数探索 (MCS) を 2n+1 の配列バケット
// (重みごとの双方向リスト) で O(N+M) に行い、PEO の検査は「x より後ろの隣接のうち最も早いもの」
// 1 本との比較で済ませ、非弦のときは証人 (x, z, y) から x と N(x)\{z} を避けた BFS で誘導閉路を作る。
// 重みが上がるときに古いバケットから抜くので、同じ頂点が何度も積まれない。遅延バケット
// (抜かずに取り出しで捨てる形) より、CI の x64 で n = m = 2e5 の 22 ケースが 33.0 対 28.4 ms。
// 入力の自己ループと多重辺は落として単純グラフとして扱う。記録は algo-notes の notes/heavy-algorithms.md。
struct ChordalRecognition {
 bool chordal = true;
 std::vector<int> order;  // 弦グラフのときの PEO (長さ n)
 std::vector<int> cycle;  // 弦グラフでないときの誘導閉路 (巡回順、始点は繰り返さない)
};
template <EdgeRange Es>
inline ChordalRecognition chordal_recognition(int n, const Es& edges) {
 ChordalRecognition res;
 std::vector<int> st(n + 1), to(2 * edges.size());
 build_csr<Dir::both, int>(n, edges, [](std::size_t, int, int to) { return to; }, st.data(), to.data());
 for(int i= 0; i < n; ++i) std::sort(to.begin() + st[i], to.begin() + st[i + 1]);
 // 自己ループと多重辺を落として単純グラフにする。自己ループは弦性に効かず、多重辺は MCS の重みが頂点の数より
 // 大きくなってバケット (n + 2 個) の外を読む。並べた列の重複と自分自身を前へ詰めるだけなので、隣接は昇順のまま。
 int w= 0;
 for(int i= 0; i < n; ++i) {
  const int b= st[i], e= st[i + 1];
  st[i]= w;
  for(int k= b; k < e; ++k)
   if(to[k] != i && (k == b || to[k] != to[k - 1])) to[w++]= to[k];
 }
 st[n]= w;
 auto adjacent= [&](int u, int v) { return std::binary_search(to.begin() + st[u], to.begin() + st[u + 1], v); };

 // MCS。重みが上がるときに古いバケットから抜いて、新しいバケットの先頭に積む。
 std::vector<int> weight(n, 0), pos(n, -1), head(n + 2, -1), nxt(n, -1), prv(n, -1);
 for(int v= n - 1; v >= 0; --v) {
  nxt[v]= head[0], prv[v]= -1;
  if(head[0] >= 0) prv[head[0]]= v;
  head[0]= v;
 }
 auto erase= [&](int v) {
  if(prv[v] >= 0) nxt[prv[v]]= nxt[v];
  else head[weight[v]]= nxt[v];
  if(nxt[v] >= 0) prv[nxt[v]]= prv[v];
 };
 auto push_front= [&](int w, int v) {
  prv[v]= -1, nxt[v]= head[w];
  if(head[w] >= 0) prv[head[w]]= v;
  head[w]= v;
 };
 std::vector<int> ord;
 ord.reserve(n);
 int maxw= 0;
 for(int i= 0; i < n; ++i) {
  while(maxw >= 0 && head[maxw] < 0) --maxw;
  const int x= head[maxw];
  erase(x);
  pos[x]= i, ord.push_back(x);
  for(int k= st[x]; k < st[x + 1]; ++k)
   if(const int y= to[k]; pos[y] < 0) {
    erase(y), ++weight[y], push_front(weight[y], y);
    if(weight[y] > maxw) maxw= weight[y];
   }
 }

 // x より前に選ばれた隣接のうち最も遅いもの z を取り、z より前の隣接 y が z に隣接して
 // いなければ (y, x, z) が証人になる。
 std::vector<int> que(n);
 for(int x: ord) {
  int prev_pos= -1;
  for(int k= st[x]; k < st[x + 1]; ++k)
   if(const int y= to[k]; pos[y] < pos[x] && pos[y] > prev_pos) prev_pos= pos[y];
  if(prev_pos < 0) continue;
  const int z= ord[prev_pos];
  for(int k= st[x]; k < st[x + 1]; ++k) {
   const int y= to[k];
   if(pos[y] >= pos[z] || adjacent(z, y)) continue;
   // y から z へ、x と N(x)\{z} を避けた幅優先。見つけた道 z..y に y-x を足す。
   std::vector<char> banned(n, 0);
   char* bnp= banned.data();
   const int* stp= st.data();
   const int* top= to.data();
   bnp[x]= 1;
   for(int j= stp[x]; j < stp[x + 1]; ++j)
    if(const int v= top[j]; v != z) bnp[v]= 1;
   std::vector<int> from(n, -1);
   int* fromp= from.data();
   int* quep= que.data();
   std::size_t qs= 0, qe= 0;
   fromp[y]= y, quep[qe++]= y;
   while(qs < qe) {
    const int u= quep[qs++];
    if(u == z) break;
    for(int j= stp[u]; j < stp[u + 1]; ++j)
     if(const int v= top[j]; !bnp[v] && fromp[v] < 0) fromp[v]= u, quep[qe++]= v;
   }
   if(from[z] < 0) continue;
   res.chordal= false;
   for(int u= z; u != y; u= from[u]) res.cycle.push_back(u);
   res.cycle.push_back(y), res.cycle.push_back(x);
   return res;
  }
 }
 res.order.assign(ord.rbegin(), ord.rend());
 return res;
}
