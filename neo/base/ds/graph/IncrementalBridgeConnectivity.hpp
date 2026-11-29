#pragma once
#include <utility>
#include <vector>
// 辺を 1 本ずつ足しながら、橋と二辺連結成分を保つ。口は今の Library と同じ。
//   IncrementalBridgeConnectivity(n): 頂点 0 から n - 1 で、辺は無い。
//   add_edge(u, v): 辺を 1 本足す。多重辺と自己ループもよい。
//   two_edge_connected(u, v): u と v が同じ二辺連結成分か (同じ成分なら、どの 1 本の辺を抜いても連結)。
//   connected(u, v): u と v が同じ連結成分か。
//   leader(v): v の二辺連結成分の代表。同じ成分なら同じ値。
//   size(v): v の二辺連結成分の頂点数。
// 各頂点は、連結成分の union-find (cp)、二辺連結成分の union-find (bp)、橋の森の親 (bbf) を持つ。辺を足して閉路ができると、
// その道の頂点を 1 つの二辺連結成分に縮める。閉路の道は、両端から z に番号を付けて歩き、出会った所で止める。union-find は
// どちらも小さい方を大きい方に付けるので、ならし O(log n) で、配列は int 4 本だけ。今の Library の実装をそのまま写した。
class IncrementalBridgeConnectivity {
 std::vector<int> cp, bp, bbf, z;
 int t;
 // 連結成分の根。cp は根に -大きさを持つ。
 inline int crt(int v) { return cp[v] < 0 ? v : cp[v]= crt(cp[v]); }
 // 橋の森の親。根なら -1。
 [[gnu::always_inline]] inline int par(int v) { return bbf[v] < 0 ? -1 : leader(bbf[v]); }
public:
 explicit IncrementalBridgeConnectivity(int n): cp(n, -1), bp(n, -1), bbf(n, -1), z(n), t(0) {}
 // 二辺連結成分の代表。bp は根に -大きさを持つ。
 inline int leader(int v) { return bp[v] < 0 ? v : bp[v]= leader(bp[v]); }
 [[gnu::always_inline]] inline int size(int v) { return -bp[leader(v)]; }
 [[gnu::always_inline]] inline bool two_edge_connected(int u, int v) { return leader(u) == leader(v); }
 [[gnu::always_inline]] inline bool connected(int u, int v) { return crt(u) == crt(v); }
 void add_edge(int u, int v) {
  int a= crt(u= leader(u)), b= crt(v= leader(v));
  if(a == b)
   for(++t, a= u, b= v;;) {
    if(z[a] == t) {
     // 閉路の道を 1 つの二辺連結成分に縮める。u と v の側から道を上り、bp の大きい方の根を a に残す。
     for(int w: {u, v})
      for(int p; w= leader(w), w != a; bp[a]+= bp[w], bp[w]= a, w= p)
       if(p= bbf[w], bbf[w]= bbf[a]; bp[a] > bp[w]) std::swap(w, a);
     return;
    }
    if(z[a]= t, a= par(a); b != -1) std::swap(a, b);
   }
  // 別の連結成分どうしをつなぐ。連結成分の大きい方の根を残し、小さい方の橋の森を大きい方の側へ付け替える。
  if(cp[a] < cp[b]) std::swap(u, v), cp[a]+= cp[b], cp[b]= a;
  else cp[b]+= cp[a], cp[a]= b;
  for(int p; u != -1; u= p) p= par(u), bbf[u]= v, v= u;
 }
};
