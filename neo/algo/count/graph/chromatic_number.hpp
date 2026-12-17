#pragma once
#include <cassert>
#include <cstddef>
#include <memory>
#include "neo/algo/decide/graph/bipartite_coloring.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフ (頂点 n 個) の彩色数 (彩色に要る色の最小数) を返す。頂点が 0 個なら 0。
// 辺は es に (u, v) の組で渡す (要素を構造化束縛で 2 つの端点に分けられる並びなら何でもよい)。
// 多重辺はかまわない。自己ループがあるグラフは彩色できないので n + 1 を返す (定義の外の入力の印)。
//
// 方式は、まず貪欲に求めたクリークの大きさ w (下界) と、DSATUR の貪欲彩色の色数 κ (上界) を出す。
// w = κ なら χ = w = κ なので、2^n の計算をせずに w を返す。そうでなければ、
// 独立集合の数 I(S) を 2^n の DP で求め、k 個の独立集合で V を覆う組の数
//   N_k = Σ_{S⊆V} (−1)^{n−|S|} I(S)^k
// を、k = w から κ − 1 まで順に試して、初めて 0 でない k を返す (どれも 0 なら κ を返す)。
// N_k は「順序付きの k 個の独立集合の組で、和集合が V になるもの」の数 (包除原理) なので、
// k 彩色できるときだけ正になる。色の名前を区別しない彩色の個数ではない。
// I(S) は、S の最小の頂点 v について I(S) = I(S \ {v}) + I(S \ {v} \ N(v)) で求める。
// I(S)^w は二乗の繰り返しで作り、k を 1 増やすときは g(S) = (−1)^{n−|S|} I(S)^k に I(S) を掛けるだけなので、
// 全体で O(2^n n) 時間、O(2^n) の記憶域になる。貪欲の 2 つは O(n^3) と O(n^2) だが、n <= 20 では 2^n の計算よりずっと軽い。
// 和が 0 かは法 2^61 − 1 (Mersenne 素数) の剰余で見る。真の値が正でも法の倍数なら 0 に見える。
// 誤りの確からしさは、試す k (κ − w 個以下) のそれぞれで 1/(2^61 − 1) ほど (値が法の上で一様とみなす見積もり)。
// 2^61 − 1 は I(S) (2^25 以下) より大きく、I(S)^k の積からこの法で 0 になる理由は無い。
// 0 でないと出たら真に 0 でないので、誤って小さい答えを返すことはない。誤りは答えが大きくなる側だけで、
// 上界の κ で頭打ちになる。
// 易しいグラフは 2^n の計算に入る前に見分ける。辺が無ければ 1、二部グラフなら 2 (bipartite_coloring を使う)、
// 完全グラフなら n。
namespace chromatic_number_internal {
using u64= unsigned long long;
// 法 2^61 − 1 (Mersenne 素数)。積を 128 bit で取り、2^61 で折り返す。
inline constexpr u64 MOD= (u64(1) << 61) - 1;
inline u64 mul_mod(u64 a, u64 b) {
 const unsigned __int128 t= (unsigned __int128)a * b;
 const u64 r= u64(t & MOD) + u64(t >> 61);
 return r >= MOD ? r - MOD : r;
}
// 128 bit の和 (< 2^n · (2^61 − 1)) を法 2^61 − 1 に落とす。
inline u64 reduce128(unsigned __int128 x) {
 const u64 r= u64(x & MOD) + u64(x >> 61);
 const u64 s= (r & MOD) + (r >> 61);
 return s >= MOD ? s - MOD : s;
}
// 貪欲なクリークの大きさ (彩色数の下界)。各始点から、候補の中で候補に隣接する頂点の多いものを加えて伸ばす。
inline int greedy_clique_size(int n, const int* adj) {
 int best= 1;
 for(int s= 0; s < n; ++s) {
  int cand= adj[s], sz= 1;
  while(cand) {
   int v= -1, bd= -1;
   for(int t= cand; t; t&= t - 1) {
    const int u= __builtin_ctz(t), d= __builtin_popcount(adj[u] & cand);
    if(d > bd) bd= d, v= u;
   }
   ++sz, cand&= adj[v];
  }
  if(sz > best) best= sz;
 }
 return best;
}
// DSATUR の貪欲彩色の色数 (彩色数の上界)。飽和度 (隣が使っている色の数) の大きい頂点から、
// 同点は次数の大きい順に選び、使える最小の色を置く。
inline int greedy_colors(int n, const int* adj) {
 int col[25], sat[25]= {};
 for(int v= 0; v < n; ++v) col[v]= -1;
 int nc= 0;
 for(int it= 0; it < n; ++it) {
  int v= -1;
  for(int u= 0; u < n; ++u) {
   if(col[u] >= 0) continue;
   if(v < 0) {
    v= u;
    continue;
   }
   const int su= __builtin_popcount(sat[u]), sv= __builtin_popcount(sat[v]);
   const int du= __builtin_popcount(adj[u]), dv= __builtin_popcount(adj[v]);
   if(su > sv || (su == sv && du > dv)) v= u;
  }
  const int c= __builtin_ctz(~sat[v]);
  col[v]= c;
  if(c + 1 > nc) nc= c + 1;
  for(int t= adj[v]; t; t&= t - 1) sat[__builtin_ctz(t)]|= 1 << c;
 }
 return nc;
}
}  // namespace chromatic_number_internal
template <EdgeRange Es>
inline int chromatic_number(int n, const Es& es) {
 using namespace chromatic_number_internal;
 assert(0 <= n && n <= 25);  // 記憶域が 2^n なので、使うのは n <= 20 ほどまで
 if(n == 0) return 0;
 int adj[25]= {};
 bool any= false;
 for(const auto& [u, v]: es) {
  assert(0 <= u && u < n && 0 <= v && v < n);
  if(u == v) return n + 1;
  adj[u]|= 1 << v, adj[v]|= 1 << u, any= true;
 }
 if(!any) return 1;
 if(!bipartite_coloring(n, es).empty()) return 2;
 const int N= 1 << n, full= N - 1;
 bool complete= true;
 for(int v= 0; v < n; ++v)
  if(adj[v] != (full ^ (1 << v))) {
   complete= false;
   break;
  }
 if(complete) return n;
 // 貪欲なクリークの大きさ w (下界) と、DSATUR の貪欲彩色の色数 κ (上界)。w = κ なら w が答え。
 const int w= greedy_clique_size(n, adj), kappa= greedy_colors(n, adj);
 if(w == kappa) return w;
 // 独立集合の数 I(S)。S の最小の頂点 v を取るか取らないかで分ける。
 // g(S) には I(S)^w の二乗の繰り返しの途中を持つ。最初の二乗 (I^2) はこの走査に混ぜる。
 const std::unique_ptr<unsigned int[]> indep(new unsigned int[N]);  // 0 で埋めない (読む前に書く)
 const std::unique_ptr<u64[]> g(new u64[N]);  // 0 で埋めない (読む前に書く)
 indep[0]= 1, g[0]= 1;
 for(int s= 1; s < N; ++s) {
  const int rest= s & (s - 1);
  indep[s]= indep[rest] + indep[rest & ~adj[__builtin_ctz(s)]];
  g[s]= mul_mod(indep[s], indep[s]);
 }
 // 最上位ビットは I そのもの (次のビットから二乗しては掛ける)。
 int b= 30 - __builtin_clz(w);
 if((w >> b) & 1)
  for(int s= 0; s < N; ++s) g[s]= mul_mod(g[s], indep[s]);
 for(--b; b >= 0; --b) {
  for(int s= 0; s < N; ++s) g[s]= mul_mod(g[s], g[s]);
  if((w >> b) & 1)
   for(int s= 0; s < N; ++s) g[s]= mul_mod(g[s], indep[s]);
 }
 // k = w から κ − 1 まで見て、初めて 0 でない k を返す。どれも 0 なら κ を返す。
 // k = w の走査では、符号 (−1)^{n−|S|} を掛けて g を符号付きにしてから足す。
 for(int k= w; k < kappa; ++k) {
  unsigned __int128 acc= 0;
  if(k == w) {
   for(int s= 0; s < N; ++s) {
    if(__builtin_parity(s) ^ (n & 1)) g[s]= g[s] ? MOD - g[s] : 0;
    acc+= g[s];
   }
  } else {
   for(int s= 0; s < N; ++s) {
    g[s]= mul_mod(g[s], indep[s]);
    acc+= g[s];
   }
  }
  if(reduce128(acc) != 0) return k;
 }
 return kappa;
}
