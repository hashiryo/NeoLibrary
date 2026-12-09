#pragma once
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (頂点 n 個) の彩色多項式 P(G, x) = p_0 + p_1 x + ... + p_n x^n の係数の並び (長さ n + 1) を、環 K の上で返す。
// 辺は es に (u, v) の組で渡す (要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよい)。多重辺はかまわない。
// 自己ループがあるグラフは彩色できないので、零多項式 (すべて 0) を返す。n が 0 なら P = 1。
// K は環 (ZMod など)。法は法のまま計算するので、素数でなくてもよい。
//
// 方式は、彩色多項式を (x)_j = x(x-1)...(x-j+1) 基底で持つ。f_j[S] を「S を j 個の空でない独立集合に分ける分け方の数」と
// すると P(G[S], x) = Σ_j f_j[S] (x)_j で、S の 1 頂点 v の色の組 (独立集合) C による場合分けで f_j[S] = Σ_{C ∋ v} f_{j-1}[S \ C]
// になる。S ごとに係数の列を 1 本の領域に積み、次の短縮を先に試す。
// - すべての隣と隣り合う頂点 v (汎用頂点) は、独立集合の中で 1 人だけになるので、f[S] は f[S \ v] を 1 つずらしたもの。
// - 隣がクリークな頂点 v (単体的頂点) は、隣に使われていない色だけが使えるので、P(G[S]) = (x - d) P(G[S \ v])。
//   次数 d の頂点で、f_j[S] = f_{j-1}[S \ v] + (j - d) f_j[S \ v]。
// - S が連結でなければ、成分ごとの多項式の積。
// どれも効かなければ、次数が最大の頂点 v の色の組 (v を含む独立集合 C) をすべて試す。どれかの短縮が効くたびに S の
// 部分集合に戻るので、実際に降りる状態は 2^n よりずっと少ないことが多い。最後に (x)_j 基底をベキ基底へ O(n^2) で直す。
// 記憶域は、S ごとに popcount(S) + 1 語で、全部で 2^n + n 2^{n-1} 語 (n = 20 で 2^24 語) を上限に取る。
// 手間は最悪で O(3^n n) だが、上の短縮で実際はずっと小さい (Library Checker の n <= 20 の全ケースで数 ms〜数十 ms)。
namespace chromatic_polynomial_internal {
template <class K> class Solver {
public:
 Solver(int n, const std::uint32_t* adj): memo_(std::size_t(1) << n, 0) {
  for(int v= 0; v < n; ++v) adj_[v]= adj[v];
  // S ごとに popcount(S) + 1 語。全部の S についての和が上限。予約しておくと、途中で領域が動かない。
  std::size_t bound= std::size_t(1) << (n - 1);
  bound*= std::size_t(n + 2);
  arena_.reserve(bound);
  arena_.push_back(K(1));  // 空グラフの多項式は 1
 }
 // S の係数の並び (長さ popcount(S) + 1) の、領域での位置を返す。
 std::uint32_t get(std::uint32_t S) {
  if(S == 0) return 0;
  if(memo_[S]) return memo_[S] - 1;
  const int pc= __builtin_popcount(S);
  const std::uint32_t off= (std::uint32_t)arena_.size();
  arena_.resize(off + pc + 1);
  // 次数が最大の頂点を探しながら、汎用頂点と単体的頂点を探す。
  int best= -1, bestd= -1;
  for(std::uint32_t t= S; t; t&= t - 1) {
   const int v= __builtin_ctz(t);
   const std::uint32_t nb= adj_[v] & S;
   const int d= __builtin_popcount(nb);
   if(d > bestd) bestd= d, best= v;
   if(d == pc - 1) {  // 汎用頂点: f[S] は f[S \ v] を 1 つずらしたもの
    const K* in= vec(get(S ^ (1u << v)));
    K* ov= &arena_[off];
    ov[0]= K(0);
    for(int j= 1; j <= pc; ++j) ov[j]= in[j - 1];
    memo_[S]= off + 1;
    return off;
   }
   bool clique= true;
   for(std::uint32_t m= nb; m; m&= m - 1) {
    const int u= __builtin_ctz(m);
    if((adj_[u] & nb) != (nb & ~(1u << u))) {
     clique= false;
     break;
    }
   }
   if(clique) {  // 単体的頂点: (x - d) を掛ける
    const K* in= vec(get(S ^ (1u << v)));
    K* ov= &arena_[off];
    ov[0]= K(0);
    for(int j= 1; j <= pc; ++j)
     if(j <= d) ov[j]= K(0);
     else {
      K x= in[j - 1];
      if(j <= pc - 1) x+= in[j] * K(j - d);
      ov[j]= x;
     }
    memo_[S]= off + 1;
    return off;
   }
  }
  // 連結成分に分かれるか。
  std::uint32_t comp= S & (~S + 1), frontier= comp;
  while(frontier) {
   const int v= __builtin_ctz(frontier);
   frontier&= frontier - 1;
   const std::uint32_t nw= adj_[v] & S & ~comp;
   comp|= nw, frontier|= nw;
  }
  if(comp != S) {  // 成分ごとの多項式の積
   std::uint32_t masks[32];
   std::uint32_t coff[32];
   int nc= 0;
   std::uint32_t remain= S;
   while(remain) {
    std::uint32_t c= std::uint32_t(1) << __builtin_ctz(remain), fr= c;
    while(fr) {
     const int x= __builtin_ctz(fr);
     fr&= fr - 1;
     const std::uint32_t nw= adj_[x] & remain & ~c;
     c|= nw, fr|= nw;
    }
    remain&= ~c, masks[nc]= c, ++nc;
   }
   for(int i= 0; i < nc; ++i) coff[i]= get(masks[i]);
   // 成分ごとの係数の並びを、(x)_j 基底のまま掛ける。cur = A (x)_t を順に作り、out += B[t] cur。
   std::vector<K> acc(vec(coff[0]), vec(coff[0]) + __builtin_popcount(masks[0]) + 1);
   int da= (int)acc.size() - 1;
   for(int i= 1; i < nc; ++i) {
    const K* b= vec(coff[i]);
    const int db= __builtin_popcount(masks[i]);
    std::vector<K> cur= acc, out(da + db + 1, K(0));
    for(int t= 0; t <= db; ++t) {
     for(int j= 0; j <= da + t; ++j) out[j]+= cur[j] * b[t];
     if(t == db) break;
     std::vector<K> nxt(da + t + 2, K(0));  // cur *= (x - t)
     for(int j= 0; j <= da + t; ++j) nxt[j + 1]+= cur[j], nxt[j]+= cur[j] * K(j - t);
     cur.swap(nxt);
    }
    acc.swap(out), da+= db;
   }
   K* ov= &arena_[off];
   for(int j= 0; j <= pc; ++j) ov[j]= acc[j];
   memo_[S]= off + 1;
   return off;
  }
  // 次数が最大の頂点の色の組 (独立集合 C) をすべて試す。
  K acc[32]= {};
  auto enum_classes= [&](auto&& self, std::uint32_t rem, std::uint32_t cand) -> void {
   if(cand == 0) {
    const K* cv= vec(get(rem));
    const int mc= __builtin_popcount(rem);
    for(int j= 0; j <= mc; ++j) acc[j + 1]+= cv[j];
    return;
   }
   const int u= __builtin_ctz(cand);
   const std::uint32_t b= std::uint32_t(1) << u;
   self(self, rem, cand ^ b);
   self(self, rem & ~b, cand & ~adj_[u] & ~b);
  };
  const std::uint32_t vbit= std::uint32_t(1) << best;
  enum_classes(enum_classes, S & ~vbit, S & ~adj_[best] & ~vbit);
  K* ov= &arena_[off];
  for(int j= 0; j <= pc; ++j) ov[j]= acc[j];
  memo_[S]= off + 1;
  return off;
 }
 const K* vec(std::uint32_t off) const { return arena_.data() + off; }
private:
 std::uint32_t adj_[32];
 std::vector<std::uint32_t> memo_;  // 0 は未計算、それ以外は位置 + 1
 std::vector<K> arena_;
};
}  // namespace chromatic_polynomial_internal
template <class K, EdgeRange Es> std::vector<K> chromatic_polynomial(int n, const Es& es) {
 assert(0 <= n && n <= 22);  // 記憶域が n 2^n 語なので、使うのは n <= 20 ほどまで
 std::vector<K> res(n + 1, K(0));
 if(n == 0) {
  res[0]= K(1);  // 空グラフの多項式は 1
  return res;
 }
 std::uint32_t adj[32]= {};
 for(const auto& [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v) return res;  // 自己ループがあれば彩色できない
  adj[u]|= std::uint32_t(1) << v, adj[v]|= std::uint32_t(1) << u;
 }
 chromatic_polynomial_internal::Solver<K> solver(n, adj);
 const std::uint32_t off= solver.get((std::uint32_t(1) << n) - 1);
 const K* f= solver.vec(off);
 // (x)_j 基底からベキ基底へ。term は (x)_j。
 std::vector<K> term(1, K(1));
 for(int j= 0; j <= n; ++j) {
  for(int i= 0; i < (int)term.size(); ++i) res[i]+= f[j] * term[i];
  if(j == n) break;
  std::vector<K> nt(term.size() + 1, K(0));
  for(int i= 0; i < (int)term.size(); ++i) nt[i + 1]+= term[i], nt[i]-= term[i] * K(j);
  term.swap(nt);
 }
 return res;
}
