#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 木と Prüfer 列 (長さ n - 2 の列) の相互変換。頂点は 0 から n - 1 の番号で、n 頂点の木と長さ n - 2 の列は 1 対 1 に
// 対応する (Cayley の公式: n 頂点の木は n^{n-2} 個)。木の数え上げを列の数え上げに変える入口になる。
//   template <EdgeRange Es> std::vector<int> prufer_code(int n, const Es& edges);
//   std::vector<int> prufer_code(const Tree& tree);
//   std::vector<std::pair<int, int>> prufer_decode(const std::vector<int>& code);
// 符号化は、次数 1 の頂点のうち番号が最小のものを n - 2 回剥がし、剥がした頂点の隣を並べる。頂点ごとに次数と残った
// 隣の番号の xor を持ち、次数 1 の頂点では xor がそのまま唯一の隣になる。
// 番号が最小の葉は、次の 2 つの小さい方を取って辿る。
//   - pending: 走査の添字より小さい所で新たに葉になった頂点 (剥がすたびに高々 1 個できる)
//   - scan:    走査の添字から上へ進み、最初に見つかる葉。走査の添字は戻らない
// 剥がした葉の隣が走査の添字より小さい所で葉になったときだけ pending に積み、そうでなければ走査がそのうち見つける。
// 走査の添字は前にしか進まないので、全体で O(n)。新しく葉になった頂点を毎回番号の小さい側から走査し直す形
// (添字を戻す形) は、二分木のような形で O(n^2) になる。
// 復号も同じ辿り方で、列の値から次数を足してから葉を剥がす。返す辺は剥がした順で (葉, 隣) の順、最後の 1 本が
// 残る 2 頂点を結ぶ辺になる。
// 前提は木 (連結、自己ループと多重辺なし)。長さ 0 の列は n = 1 とも読めるので、復号は n >= 2 のときだけ使う。
namespace prufer_code_internal {
// 走査の添字 scan と、scan より小さい所で新たに葉になった pending から、番号が最小の葉を次々に取る。
//   init: 最初の葉まで scan を進める
//   next: 葉を 1 つ取り、次数を 1 減らしたあとで次の葉を決める (f(葉) で隣を読む)
// 葉を取るとき deg[葉] は 1 で、隣が f(葉)。deg は剥がした頂点を 0 にして扱う。
template <class F> void peel(int n, std::vector<int>& deg, const F& f) {
 int scan= 0;
 while(deg[scan] != 1) ++scan;
 assert(scan < n);
 int ptr= scan, pending= -1;
 for(int i= 0; i < n - 2; ++i) {
  const int leaf= ptr;
  assert(leaf < n && deg[leaf] == 1);
  const int p= f(i, leaf);
  deg[leaf]= 0, --deg[p];
  if(deg[p] == 1 && p < scan) pending= p;
  if(leaf == scan) {
   scan= leaf + 1;
   while(scan < n && deg[scan] != 1) ++scan;
  }
  if(pending >= 0) ptr= pending, pending= -1;
  else {
   while(scan < n && deg[scan] != 1) ++scan;
   ptr= scan;
  }
 }
}
}  // namespace prufer_code_internal
// 辺の列から Prüfer 列へ。n = 1 と 2 では空の列を返す。
template <EdgeRange Es> std::vector<int> prufer_code(int n, const Es& edges) {
 assert(n >= 1);
 assert((long long)edges.size() == n - 1);
 std::vector<int> deg(n, 0), xr(n, 0);
 for(const auto& [a, b]: edges) ++deg[a], ++deg[b], xr[a]^= b, xr[b]^= a;
 std::vector<int> code(n >= 2 ? std::size_t(n - 2) : 0);
 if(n <= 2) return code;
 prufer_code_internal::peel(n, deg, [&](int i, int leaf) {
  const int p= xr[leaf];
  code[i]= p, xr[p]^= leaf;
  return p;
 });
 return code;
}
// 骨格 Tree から Prüfer 列へ。親を辿って次数と xor を組む。森 (根が複数) は木でないので渡さない。
inline std::vector<int> prufer_code(const Tree& tree) {
 const int n= int(tree.size());
 assert(n >= 1);
 std::vector<int> deg(n, 0), xr(n, 0);
 for(int v= 0; v < n; ++v) {
  const int p= tree.parent(v);
  if(p >= 0) ++deg[v], ++deg[p], xr[v]^= p, xr[p]^= v;
 }
 std::vector<int> code(n >= 2 ? std::size_t(n - 2) : 0);
 if(n <= 2) return code;
 prufer_code_internal::peel(n, deg, [&](int i, int leaf) {
  const int p= xr[leaf];
  code[i]= p, xr[p]^= leaf;
  return p;
 });
 return code;
}
// Prüfer 列から辺の列へ。頂点は 0 から code.size() + 1 の番号で、返す辺は code.size() + 1 本。
inline std::vector<std::pair<int, int>> prufer_decode(const std::vector<int>& code) {
 const int n= int(code.size()) + 2;
 std::vector<int> deg(n, 1);
 for(const int c: code) ++deg[c];
 std::vector<std::pair<int, int>> edges(n - 1);
 prufer_code_internal::peel(n, deg, [&](int i, int leaf) {
  const int p= code[i];
  edges[i]= {leaf, p};
  return p;
 });
 // 残った 2 頂点 (どちらも次数 1) を結ぶ。番号の大きい側から探す。
 int hi= -1, lo= -1;
 for(int v= n - 1; v >= 0 && lo < 0; --v)
  if(deg[v] == 1) {
   if(hi < 0) hi= v;
   else lo= v;
  }
 assert(lo >= 0);
 edges[n - 2]= {lo, hi};
 return edges;
}
