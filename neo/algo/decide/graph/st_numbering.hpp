#pragma once
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
#ifdef __linux__
#include <sys/mman.h>
#endif
// 無向グラフの st 順序付け (st-numbering)。Lempel–Even–Cederbaum の方法。
// 頂点 s, t (s != t) に対し、s が 0 番、t が n - 1 番で、ほかの頂点はどれも前の番号の隣と後の番号の隣を両方持つ番号付けを返す。
// 返すのは頂点ごとの番号 (0 始まり) で、問題の出力の形に合わせる。st 順序が無ければ空を返す。
// 存在するのは、s と t を結ぶ辺を足したグラフ (既にあれば並行辺を足す) が 2 点連結なとき。
// s と t がもともと辺で結ばれた入力なら、元のグラフが 2 点連結なときと同じになる (n = 2 で辺が 1 本あるときは空にしない)。
// 自己ループは無いものとする (あっても答えは変わらない)。
//
// 中は、t から DFS をして (s は訪問済みのまま探索しない)、s を t の親として木の外に置いた DFS 木を組む。
// 同じ DFS で、頂点ごとの low (部分木から後ろ向きの辺 1 本で届く最小の先頭順) を求める。
// 親への辺も後ろ向きの辺として数えるので、low[子] <= 先頭順[親] が常に成り立つ。
// したがって par[w] が関節点なのは low[w] == 先頭順[par[w]] のときだけで、これと、t から全頂点に届かないこと、
// n = 2 で s と t が辺で結ばれていないことが、st 順序が無い条件のすべてになる。
// 番号は、s と t を結んだ二重連結リストに、先頭順で頂点 w を par[w] の前か後ろに挿して作る。
// どちらに挿すかは low[w] の先頭順を持つ頂点の印で選び、挿すたびに par[w] の印を反転させる。
// 最後に s からリストをたどった順が st 順序になる。DFS は再帰を使わず、頂点ごとの反復子と par で回す。
// 作業領域は 2 MB 以上なら、Linux では 2 MB 境界の mmap に置いて MADV_HUGEPAGE を頼む。
// procon-judge の yosupo-st-numbering で書き比べた、Library Checker の C++ 最速の提出 (yosupo_262729) と同じ方法。
namespace st_numbering_internal {
using u32= unsigned;
constexpr u32 NIL= ~u32(0);
// u32 の n 個分の作業領域。0 では埋めない。
class Buffer {
 static constexpr std::size_t H= std::size_t(1) << 21, P= 4096;
 u32* p= nullptr;
#ifdef __linux__
 std::size_t mapped= 0;  // mmap で取った大きさ
#endif
public:
 explicit Buffer(std::size_t n) {
#ifdef __linux__
  if(n * sizeof(u32) >= H) {
   const std::size_t bytes= (n * sizeof(u32) + P - 1) & ~(P - 1);
   void* m= mmap(nullptr, bytes + H, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
   if(m != MAP_FAILED) {
    char *q= static_cast<char*>(m), *a= reinterpret_cast<char*>((reinterpret_cast<std::uintptr_t>(q) + H - 1) & ~(H - 1));
    if(a != q) munmap(q, a - q);
    munmap(a + bytes, q + H - a);
    madvise(a, bytes, MADV_HUGEPAGE);
    p= reinterpret_cast<u32*>(a), mapped= bytes;
    return;
   }
  }
#endif
  p= new u32[n];
 }
 ~Buffer() {
#ifdef __linux__
  if(mapped) {
   munmap(p, mapped);
   return;
  }
#endif
  delete[] p;
 }
 Buffer(const Buffer&)= delete;
 Buffer& operator=(const Buffer&)= delete;
 u32* get() const { return p; }
};
}  // namespace st_numbering_internal
template <EdgeRange Es>
inline std::vector<int> st_numbering(int n, const Es& edges, int s, int t) {
 using namespace st_numbering_internal;
 if(n == 0) return {};
 if(n == 1) return {0};
 if(s == t) return {};
 assert(0 <= s && s < n && 0 <= t && t < n);
 const u32 N= n, S= s, T= t;
 const std::size_t m= edges.size();
 auto W= [](std::size_t x) { return (x + 15) & ~std::size_t(15); };
 Buffer buf(W(N + 1) + W(2 * m) + 8 * W(N));
 u32* cur= buf.get();
 auto take= [&](std::size_t x) {
  u32* r= cur;
  cur+= W(x);
  return r;
 };
 // start は隣接の CSR の区切り、adj は隣の頂点、pre は先頭順 (s が 0、t が 1)、par は DFS 木の親、
 // low は部分木から後ろ向きの辺 1 本で届く最小の先頭順、it は頂点ごとの反復子、ord は先頭順から頂点への表、
 // nxt と prv はリストの前後、bef は次の挿入が前 (1) か後ろ (0) か。
 u32 *start= take(N + 1), *adj= take(2 * m), *pre= take(N), *par= take(N), *low= take(N), *it= take(N), *ord= take(N), *nxt= take(N), *prv= take(N), *bef= take(N);
 // 隣接の CSR。数え上げのソートで組み、自己ループはそのまま入れて DFS で読み飛ばす。
 std::memset(start, 0, std::size_t(N + 1) * sizeof(u32));
 for(std::size_t i= 0; i < m; ++i) {
  const auto& [a0, b0]= edges[i];
  const u32 a= a0, b= b0;
  ++start[a], ++start[b];
 }
 for(u32 v= 0; v < N; ++v) start[v + 1]+= start[v];
 for(std::size_t i= m; i--;) {
  const auto& [a0, b0]= edges[i];
  const u32 a= a0, b= b0;
  adj[--start[a]]= b, adj[--start[b]]= a;
 }
 // t から DFS する。s は訪問済みのまま探索しない (s を t の親として木の外に置く)。親への辺も後ろ向きの辺として数える。
 std::memset(pre, 0xFF, std::size_t(N) * sizeof(u32));
 pre[S]= low[S]= 0, pre[T]= 1, low[T]= 0, par[T]= S, ord[0]= S, ord[1]= T;
 u32 cnt= 2;
 it[T]= start[T];
 for(u32 v= T; v != S;) {
  const u32 i= it[v];
  if(i < start[v + 1]) {
   const u32 w= adj[i];
   it[v]= i + 1;
   if(pre[w] == NIL) {
    pre[w]= low[w]= cnt, par[w]= v, ord[cnt]= w, ++cnt;
    it[w]= start[w];
    v= w;
   } else if(pre[w] < low[v]) low[v]= pre[w];
  } else {
   const u32 p= par[v];
   if(low[v] < low[p]) low[p]= low[v];
   v= p;
  }
 }
 // st 順序が無いとき。t から全頂点に届かない、par[w] が関節点 (low[w] == 先頭順[par[w]])、
 // n = 2 で s と t が辺で結ばれていない、のどれか。
 if(cnt != N) return {};
 for(u32 k= 2; k < cnt; ++k) {
  const u32 w= ord[k];
  if(low[w] >= pre[par[w]]) return {};
 }
 if(N == 2) {
  bool has= false;
  for(u32 i= start[S]; i < start[S + 1]; ++i) has|= (adj[i] == T);
  if(!has) return {};
 }
 // Lempel–Even–Cederbaum の挿入。先頭順で w を par[w] の前か後ろに挿し、挿すたびに par[w] の印を反転する。
 std::memset(bef, 0, std::size_t(N) * sizeof(u32));
 nxt[S]= T, nxt[T]= prv[S]= NIL, prv[T]= S, bef[S]= 1;
 for(u32 k= 2; k < cnt; ++k) {
  const u32 w= ord[k], p= par[w];
  if(bef[ord[low[w]]]) {
   const u32 q= prv[p];
   if(q == NIL) return {};
   nxt[q]= w, nxt[w]= p, prv[w]= q, prv[p]= w, bef[p]= 0;
  } else {
   const u32 q= nxt[p];
   if(q == NIL) return {};
   nxt[p]= w, nxt[w]= q, prv[w]= p, prv[q]= w, bef[p]= 1;
  }
 }
 // s からリストをたどる。t で終わる n 個の順列になったときだけ、頂点ごとの番号にして返す。
 std::vector<int> pos(N);
 u32 v= S, k= 0;
 for(; k < N; ++k) {
  if(v == NIL) return {};
  pos[v]= int(k);
  if(v == T) break;
  v= nxt[v];
 }
 if(k + 1 != N) return {};
 return pos;
}
