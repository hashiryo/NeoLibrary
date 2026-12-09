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
// 方式は、独立集合の数 I(S) を 2^n の DP で求め、k 個の独立集合で V を覆う組の数
//   N_k = Σ_{S⊆V} (−1)^{n−|S|} I(S)^k
// が 0 でない最小の k を、3 から順に試して見つける。N_k は「順序付きの k 個の独立集合の組で、和集合が V に
// なるもの」の数 (包除原理) なので、k 彩色できるときだけ正になる。色の名前を区別しない彩色の個数ではない。
// I(S) は、S の最小の頂点 v について I(S) = I(S \ {v}) + I(S \ {v} \ N(v)) で求める。
// k を 1 増やすときは g(S) = (−1)^{n−|S|} I(S)^k に I(S) を掛けるだけなので、全体で O(2^n n) 時間、
// O(2^n) の記憶域になる。
// 和が 0 かは法 2^61 − 1 (Mersenne 素数) の剰余で見る。真の値が正でも法の倍数なら 0 に見える。
// 誤りの確からしさは、試す k (n − 3 個以下) のそれぞれで 1/(2^61 − 1) ほど (値が法の上で一様とみなす見積もり)。
// 2^61 − 1 は I(S) (2^25 以下) より大きく、I(S)^k の積からこの法で 0 になる理由は無い。
// 0 でないと出たら真に 0 でないので、誤って小さい答えを返すことはない (誤りは答えが大きくなる側だけ)。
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
 // 独立集合の数 I(S)。S の最小の頂点 v を取るか取らないかで分ける。
 const std::unique_ptr<unsigned int[]> indep(new unsigned int[N]);  // 0 で埋めない (読む前に書く)
 indep[0]= 1;
 for(int s= 1; s < N; ++s) {
  const int rest= s & (s - 1);
  indep[s]= indep[rest] + indep[rest & ~adj[__builtin_ctz(s)]];
 }
 // g(S) = (−1)^{n−|S|} I(S)^k を持ち、k を 1 増やすたびに I(S) を掛ける。
 std::unique_ptr<u64[]> g(new u64[N]);  // 0 で埋めない (読む前に書く)
 for(int s= 0; s < N; ++s) {
  const u64 x= indep[s];
  g[s]= (__builtin_parity(s) ^ (n & 1)) ? (x ? MOD - x : 0) : x;
 }
 // 二部でないと分かっているので 3 から試す。n 色は常に足りるので、n は試さずに返す。
 for(int k= 1; k + 1 < n; ++k) {
  unsigned __int128 acc= 0;
  for(int s= 0; s < N; ++s) {
   g[s]= mul_mod(g[s], indep[s]);
   acc+= g[s];
  }
  if(k + 1 >= 3 && reduce128(acc) != 0) return k + 1;
 }
 return n;
}
