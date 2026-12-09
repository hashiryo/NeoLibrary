#pragma once
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 有向グラフの接続行列 A について A x = b を解く。辺 i は es[i] の [0] から [1] への向きで、A の列 i は頂点 [1] に +1、頂点 [0] に
// -1 を持つ。つまり (A x)[v] は、v に入る辺の x の和から、v から出る辺の x の和を引いたもの。T は環の元の型 (整数、bool (GF(2))、
// ZMod など)。b は長さ n で、中の計算で書き換えるので値で受ける。
// 各連結成分で DFS をして全域森を作り、葉から根へ、頂点に残っている b を森の辺に流して x を決める。森にない辺の x は 0。根に
// 残った b が 0 でなければ解が無いので、空の列を返す。解が複数あるときは、この森から決まる 1 つ (森にない辺が 0 のもの) を返す。
// 計算量は頂点と辺の数の和に比例する。
template <EdgeRange Es, class T>
inline std::vector<T> incidence_matrix_equation(int n, const Es& es, std::vector<T> b) {
 const int m= int(es.size());
 assert(int(b.size()) == n);
 std::vector<T> x(m);
 // 各頂点に接する辺の番号を、辺の番号の昇順に並べた CSR を作る。
 std::vector<int> deg(n + 1, 0), dat(2 * std::size_t(m)), cur(n), it(n), pre(n, -2);
 for(int i= 0; i < m; ++i) {
  auto [u, v]= es[i];
  ++deg[int(u) + 1], ++deg[int(v) + 1];
 }
 for(int i= 0; i < n; ++i) deg[i + 1]+= deg[i], cur[i]= deg[i], it[i]= deg[i];
 for(int i= 0; i < m; ++i) {
  auto [u, v]= es[i];
  dat[cur[int(u)]++]= i, dat[cur[int(v)]++]= i;
 }
 // pre[v] は v に下りるのに使った辺の番号 (根は -1)、-2 はまだ訪れていない頂点。it[v] は v の隣接のうちまだ見ていない先頭。
 for(int s= 0, v; s < n; ++s)
  if(pre[s] == -2)
   for(pre[v= s]= -1;;) {
    if(it[v] == deg[v + 1]) {
     const int e= pre[v];
     if(e < 0) {
      if(b[v] != T()) return {};  // 解が無い
      break;
     }
     // v に残っている b を、v に下りた辺 e に流して根の側へ返す。
     const T tmp= b[v];
     auto [u0, w0]= es[e];
     const int u= int(u0), w= int(w0);
     v= u ^ w ^ v;
     if constexpr(std::is_same_v<T, bool>) {
      x[e]= tmp;
      b[v]= b[v] ^ tmp;
     } else {
      x[e]= w == v ? -tmp : tmp;
      b[v]+= tmp;
     }
    } else {
     const int e= dat[it[v]++];
     auto [u0, w0]= es[e];
     const int w= int(u0) ^ int(w0) ^ v;
     if(pre[w] == -2) pre[v= w]= e;
    }
   }
 return x;
}
