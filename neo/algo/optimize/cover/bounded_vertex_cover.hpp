#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// 大きさが k 以下の頂点被覆を 1 つ求める (FPT、パラメータ k)。頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び
// (EdgeRange)。頂点被覆とは、どの辺 {u, v} についても u か v を少なくとも 1 つ含む頂点の集合。大きさが k 以下の頂点被覆が
// あれば、その頂点の番号の列を返す (選んだ順で、昇順ではない)。無ければ std::nullopt。
// - 自己ループ (u == v) は無視し、多重辺は 1 本として扱う。端点が 0 <= v < n の外なら assert で止まる。
// - k < 0 なら std::nullopt。n = 0 なら空の列。辺が 1 本も無ければ k >= 0 で空の列。
// 算法は分枝と還元。根で次の還元を繰り返し、残りを kernel に縮めてから 2^k 分枝する。
// - 辺から貪欲にマッチングを作り、その大きさが k を超えたら std::nullopt (被覆はマッチングの辺ごとに違う頂点を 1 つ
//   含むので、被覆の大きさはマッチングの大きさ以上)。
// - 辺の行の数 (重複を数えた次数) が k を超える頂点だけで全辺を覆えるなら、その列を返す (CSR を作らずに済む)。
// - 次数 1 の頂点 v (隣 u) が残っていれば、u を選ぶ。v を u に替えても被覆のままなので、u を含む最小の被覆がある。
// - 次数が k より大きい頂点 u は必ず選ぶ。u を選ばなければ u の隣をすべて選ぶことになり、k 個を超える。根ではまとめて
//   取り、残る辺が無ければそこで返す。
// - 残った辺の数が k^2 を超えたら std::nullopt を返す (Buss の kernel)。残った辺の端点の次数は 2 以上 k 以下なので、
//   k 個の頂点で覆える辺は高々 k * k 本で、端点の数も k^2 以下。辺の数が、残る頂点の次数の大きいほうから k 個の和より
//   大きければ std::nullopt (グラフの各辺を被覆のどちらかの端点に割り当てると、辺の数は被覆の頂点の次数の和以上)。
// 分枝は、残った辺を 1 本選び、両端のどちらかを選ぶ 2 分枝。それぞれの節でも同じ還元 (次数 1、次数 > 残りの k、
// 辺の数 > 残りの k の 2 乗、次数の和の打ち切り、貪欲なマッチングの下界、頂点が 24 個以下のとき三角形の次数 2 の頂点の
// 2 つの隣を取る) を行う。枝の辺は、残っている頂点のうち次数が最大の頂点 (同じなら番号の小さいほう) と、
// その隣のうち次数が最大の頂点を結ぶ辺。
// 時間は、隣接の並べ替えに O(n + m log n)、根の還元に O(n k + m)、分枝に最悪 O(2^k k^3) (kernel の頂点は k^2 以下で、
// 1 節の還元は高々 k 回、そのつど残りの全頂点を走査するので O(k^3) 以下)。作業領域は O(n + m + k^2)。
// k の上限は置かず assert もしない。目安は k <= 20 で、k が 20 を超えても正しい答えを返すが、最悪 2^k の時間と
// k 段の再帰の深さになる。辺があるときは n - 1 頂点で覆えるので、k >= n - 1 ならすぐに返す。
namespace bounded_vertex_cover_internal {
// 還元のあとに残った kernel の探索。頂点は 0 から N - 1 の番号で、隣接は重複を落としたもの。状態は選んだ頂点の列
// cover で戻す (取り消しは最後に選んだ順に戻す)。
struct KernelSolver {
 int N, k, edges;
 std::vector<int> start, adj;
 std::vector<int> deg;
 std::vector<char> alive;
 std::vector<int> cover;
 std::vector<int> mseen;
 std::vector<int> hist;
 int stamp= 0;
 KernelSolver(int N_, std::vector<int> st, std::vector<int> ad, int k_): N(N_), k(k_), start(std::move(st)), adj(std::move(ad)) {
  deg.resize(N);
  edges= 0;
  for(int v= 0; v < N; ++v) deg[v]= start[v + 1] - start[v], edges+= deg[v];
  edges/= 2;
  alive.assign(N, 1);
  mseen.assign(N, 0);
  if(k_ <= 128) hist.assign(std::size_t(k_) + 1, 0);
 }
 [[gnu::always_inline]] void take(int u) {
  cover.push_back(u);
  alive[u]= 0;
  edges-= deg[u];
  --k;
  for(int i= start[u], e= start[u + 1]; i < e; ++i) {
   const int w= adj[i];
   if(alive[w]) --deg[w];
  }
 }
 [[gnu::always_inline]] void undo() {
  const int u= cover.back();
  cover.pop_back();
  alive[u]= 1;
  ++k;
  for(int i= start[u], e= start[u + 1]; i < e; ++i) {
   const int w= adj[i];
   if(alive[w]) ++deg[w];
  }
  edges+= deg[u];
 }
 // 次数 1 と次数 > k の還元を、当たるものがなくなるまで行う。予算が尽きたら false を返す。
 bool reduce() {
  while(true) {
   int v1= -1;
   for(int v= 0; v < N; ++v)
    if(alive[v] && deg[v] == 1) {
     v1= v;
     break;
    }
   if(v1 != -1) {
    int u= -1;
    for(int i= start[v1], e= start[v1 + 1]; i < e; ++i)
     if(alive[adj[i]]) {
      u= adj[i];
      break;
     }
    take(u);
    if(k < 0) return false;
    continue;
   }
   int ud= -1;
   for(int v= 0; v < N; ++v)
    if(alive[v] && deg[v] > k) {
     ud= v;
     break;
    }
   if(ud != -1) {
    take(ud);
    if(k < 0) return false;
    continue;
   }
   if(N <= 24) {
    int u1= -1, u2= -1;
    for(int v= 0; v < N && u1 == -1; ++v) {
     if(!alive[v] || deg[v] != 2) continue;
     int a= -1, b= -1;
     for(int i= start[v], e= start[v + 1]; i < e; ++i) {
      const int w= adj[i];
      if(alive[w]) {
       if(a == -1) a= w;
       else {
        b= w;
        break;
       }
      }
     }
     if(b == -1) continue;
     bool adjacent= false;
     for(int i= start[a], e= start[a + 1]; i < e; ++i)
      if(adj[i] == b) {
       adjacent= true;
       break;
      }
     if(adjacent) u1= a, u2= b;
    }
    if(u1 != -1) {
     take(u1);
     if(k < 0) return false;
     take(u2);
     if(k < 0) return false;
     continue;
    }
   }
   break;
  }
  return true;
 }
 // 生きている辺から貪欲にマッチングを作り、その大きさが残りの k を超えたら答えなし。
 bool greedy_cut() {
  if(++stamp == 0) {
   std::fill(mseen.begin(), mseen.end(), 0);
   stamp= 1;
  }
  int cnt= 0;
  for(int u= 0; u < N; ++u) {
   if(!alive[u] || deg[u] == 0 || mseen[u] == stamp) continue;
   for(int i= start[u], e= start[u + 1]; i < e; ++i) {
    const int v= adj[i];
    if(alive[v] && mseen[v] != stamp) {
     mseen[u]= mseen[v]= stamp;
     if(++cnt > k) return true;
     break;
    }
   }
  }
  return false;
 }
 // 生きている頂点の次数の大きいほうから k 個の和が残りの辺の数より小さければ答えなし (各辺は次数の和のうちの 1
 // つで覆われるので、被覆の頂点の次数の和は辺の数以上)。
 bool degree_sum_cut() {
  if(hist.empty()) return false;
  int alive_cnt= 0;
  for(int u= 0; u < N; ++u) alive_cnt+= alive[u] ? 1 : 0;
  if(k >= alive_cnt) return false;
  std::fill(hist.begin(), hist.begin() + k + 1, 0);
  for(int u= 0; u < N; ++u)
   if(alive[u]) ++hist[deg[u]];
  long long sum= 0;
  int need= k;
  for(int d= k; d >= 0 && need > 0; --d) {
   const int t= std::min(need, hist[d]);
   sum+= 1LL * t * d;
   need-= t;
  }
  return sum < edges;
 }
 bool dfs() {
  const int saved= int(cover.size());
  auto fail= [&]() {
   while(int(cover.size()) > saved) undo();
   return false;
  };
  if(!reduce()) return fail();
  if(edges == 0) return true;
  if(edges > (long long)k * k) return fail();
  if(degree_sum_cut()) return fail();
  if(greedy_cut()) return fail();
  // 枝の辺: 次数が最大の頂点と、その隣のうち次数が最大の頂点。
  int a= -1, b= -1;
  for(int v= 0; v < N; ++v)
   if(alive[v] && deg[v] >= 1 && (a == -1 || deg[v] > deg[a] || (deg[v] == deg[a] && v < a))) a= v;
  for(int i= start[a], e= start[a + 1]; i < e; ++i) {
   const int w= adj[i];
   if(alive[w] && (b == -1 || deg[w] > deg[b] || (deg[w] == deg[b] && w < b))) b= w;
  }
  const int bd[]= {a, b};
  for(const int u: bd) {
   take(u);
   if(k >= 0 && dfs()) return true;
   while(int(cover.size()) > saved) undo();
  }
  return false;
 }
};
}  // namespace bounded_vertex_cover_internal
template <EdgeRange Es> inline std::optional<std::vector<int>> bounded_vertex_cover(int n, const Es& es, int k) {
 assert(n >= 0);
 // 辺の端を数える。ここで端点の範囲を確かめる。同時に、生きている辺から貪欲にマッチングを作り、
 // その大きさが k を超えたら std::nullopt (大きさ k 以下の被覆はマッチングの大きさ以上の頂点を含む)。
 std::vector<int> start(n + 1, 0), len(n, 0);
 std::vector<char> used(n, 0);
 int m_lines= 0, matched= 0;
 for(auto [u, v]: es) {
  assert(unsigned(u) < unsigned(n) && unsigned(v) < unsigned(n));
  if(u == v) continue;
  ++len[u], ++len[v];
  ++m_lines;
  if(!used[u] && !used[v]) {
   used[u]= used[v]= 1;
   if(++matched > k) return std::nullopt;
  }
 }
 if(k < 0) return std::nullopt;
 if(n == 0) return std::vector<int>{};
 if(m_lines == 0) return std::vector<int>{};
 if(k >= n - 1) {
  // 辺があれば、どの頂点か 1 つを除いた列 (n - 1 頂点) は頂点被覆になる。
  std::vector<int> all(n - 1);
  for(int i= 0; i < n - 1; ++i) all[i]= i;
  return all;
 }
 // 辺の行の数 (重複を数えた次数) が k を超える頂点だけで全辺を覆えるなら、その列を返す。
 // 重複があっても、全辺を覆う大きさ k 以下の列なら答えとして正しい (CSR を作らずに済む)。
 {
  int heavy= 0;
  for(int v= 0; v < n; ++v)
   if(len[v] > k) {
    if(++heavy > k) break;
    start[v]= 1;  // 印。あとで接頭和を書くときに全部上書きする。
   }
  if(heavy > 0 && heavy <= k) {
   bool covered= true;
   for(auto [u, v]: es) {
    if(u == v) continue;
    if(!start[u] && !start[v]) {
     covered= false;
     break;
    }
   }
   if(covered) {
    std::vector<int> ans;
    ans.reserve(std::size_t(heavy));
    for(int v= 0; v < n; ++v)
     if(start[v]) ans.push_back(v);
    return ans;
   }
  }
 }
 // 隣接を CSR で作る。自己ループを飛ばして数えた端の数で平らな列を確保し、頂点ごとに並べて重複を落とす。
 start[0]= 0;  // 上の印で start[0] を 1 にした場合も含めて、接頭和の先頭を 0 に戻す。
 for(int v= 0; v < n; ++v) start[v + 1]= start[v] + len[v];
 std::vector<int> flat;
 flat.resize(std::size_t(start[n]));
 std::vector<int> cur(start.begin(), start.begin() + n);
 for(auto [u, v]: es) {
  if(u == v) continue;
  flat[cur[u]++]= v;
  flat[cur[v]++]= u;
 }
 std::vector<int>().swap(cur);
 int edges= 0;
 for(int v= 0; v < n; ++v) {
  const int s= start[v], d= len[v];
  if(d == 0) continue;
  int* p= flat.data() + s;
  if(d == 1) {
   edges+= 1;
   continue;
  }
  if(d == 2) {
   if(p[0] == p[1]) {
    len[v]= 1;
    edges+= 1;
   } else {
    len[v]= 2;
    edges+= 2;
   }
   continue;
  }
  if(d <= 6) {
   // 小さい次数は並べ替えずに重複だけ落とす (隣接の並びは答えに寄与しない)。
   int w= 0;
   for(int i= 0; i < d; ++i) {
    const int x= p[i];
    bool dup= false;
    for(int j= 0; j < w; ++j)
     if(p[j] == x) {
      dup= true;
      break;
     }
    if(!dup) p[w++]= x;
   }
   len[v]= w;
   edges+= w;
   continue;
  }
  if(d <= 24) {
   // 挿入 sort。もともと並んでいれば 1 回の比較で済む。
   for(int i= 1; i < d; ++i) {
    const int x= p[i];
    if(x >= p[i - 1]) continue;
    int j= i - 1;
    do {
     p[j + 1]= p[j];
     --j;
    } while(j >= 0 && p[j] > x);
    p[j + 1]= x;
   }
   int w= 1;
   for(int i= 1; i < d; ++i)
    if(p[i] != p[w - 1]) p[w++]= p[i];
   len[v]= w;
   edges+= w;
   continue;
  }
  // 次数の大きい頂点は、並んでいるかと重複を見る。並んでいて重複が無ければ書き換えない。
  {
   int prev= p[0];
   int dup_at= -1;
   for(int i= 1; i < d; ++i) {
    const int x= p[i];
    if(x < prev) {
     dup_at= -2;
     break;
    }
    if(x == prev) {
     dup_at= i;
     break;
    }
    prev= x;
   }
   if(dup_at == -1) {
    edges+= d;
    continue;
   }
   if(dup_at >= 0) {
    int w= dup_at;
    prev= p[dup_at - 1];
    for(int i= dup_at; i < d; ++i) {
     const int x= p[i];
     if(x != prev) {
      p[w++]= x;
      prev= x;
     }
    }
    len[v]= w;
    edges+= w;
    continue;
   }
  }
  std::sort(p, p + d);
  int w= 1;
  for(int i= 1; i < d; ++i)
   if(p[i] != p[w - 1]) p[w++]= p[i];
  len[v]= w;
  edges+= w;
 }
 edges/= 2;
 if(edges == 0) return std::vector<int>{};
 // 根の還元 (次数 1 と次数 > k)。答えに入れる頂点は残る予算を減らすので、高々 k 個しか選ばれない。
 // deg[v] は生きている頂点の残りの次数で、取った頂点は -1。
 std::vector<int> deg(len);
 std::vector<int> cover;
 cover.reserve(std::size_t(std::min(k, n)));
 std::vector<int> q;
 q.reserve(std::size_t(n));
 for(int v= 0; v < n; ++v)
  if(deg[v] == 1) q.push_back(v);
 auto take= [&](int u) {
  const int du= deg[u];
  cover.push_back(u);
  deg[u]= -1;
  edges-= du;
  --k;
  if(k < 0 || edges == 0) return;
  for(int i= start[u], e= i + len[u]; i < e; ++i) {
   const int w= flat[i];
   if(deg[w] >= 0) {
    --deg[w];
    if(deg[w] == 1) q.push_back(w);
   }
  }
 };
 auto has_edge= [&](int u, int v) {
  const int d= len[u];
  const int* p= flat.data() + start[u];
  if(d <= 6) {
   for(int i= 0; i < d; ++i)
    if(p[i] == v) return true;
   return false;
  }
  if(d <= 24) {
   for(int i= 0; i < d; ++i)
    if(p[i] == v) return true;
   return false;
  }
  return std::binary_search(p, p + d, v);
 };
 std::vector<int> forced;
 while(true) {
  // 次数が残りの k より大きい頂点は必ず取る。まとめて取り、残る辺が無ければそこで終える。
  forced.clear();
  long long sumdeg= 0;
  for(int v= 0; v < n; ++v)
   if(deg[v] > k) {
    if(int(forced.size()) == k) return std::nullopt;
    forced.push_back(v);
    sumdeg+= deg[v];
   }
  if(!forced.empty()) {
   long long inside= 0;
   if(forced.size() <= 64) {
    for(int i= 0; i < int(forced.size()); ++i)
     for(int j= i + 1; j < int(forced.size()); ++j)
      if(has_edge(forced[i], forced[j])) ++inside;
    for(const int u: forced) {
     cover.push_back(u);
     deg[u]= -1;
    }
   } else {
    for(const int u: forced) {
     cover.push_back(u);
     deg[u]= -2;  // この回に取った頂点 (前に取った頂点の -1 と区別する)。
    }
    long long cnt= 0;
    for(const int u: forced)
     for(int i= start[u], e= i + len[u]; i < e; ++i)
      if(deg[flat[i]] == -2) ++cnt;
    inside= cnt / 2;
   }
   k-= int(forced.size());
   edges-= int(sumdeg - inside);
   if(edges == 0) return cover;
   if(k == 0) return std::nullopt;
   // 次数を数え直す (取った頂点を飛ばして、生きている隣を数える)。
   long long sum= 0;
   for(int v= 0; v < n; ++v) {
    if(deg[v] < 0) continue;
    int cnt= 0;
    for(int i= start[v], e= i + len[v]; i < e; ++i)
     if(deg[flat[i]] >= 0) ++cnt;
    deg[v]= cnt;
    sum+= cnt;
   }
   edges= int(sum / 2);
   if(edges == 0) return cover;
   q.clear();
   for(int v= 0; v < n; ++v)
    if(deg[v] == 1) q.push_back(v);
   continue;
  }
  if(q.empty()) break;
  while(!q.empty()) {
   const int v= q.back();
   q.pop_back();
   if(deg[v] != 1) continue;
   int u= -1;
   for(int i= start[v], e= i + len[v]; i < e; ++i)
    if(deg[flat[i]] >= 0) {
     u= flat[i];
     break;
    }
   take(u);
   if(k < 0) return std::nullopt;
   if(edges == 0) return cover;
  }
 }
 if(edges == 0) return cover;
 if(edges > (long long)k * k) return std::nullopt;
 // 次数の大きいほうから k 個の和が残りの辺の数より小さければ答えなし。
 if(k <= 128) {
  int alive_cnt= 0;
  for(int v= 0; v < n; ++v) alive_cnt+= deg[v] >= 0 ? 1 : 0;
  if(k < alive_cnt) {
   std::vector<int> hist(std::size_t(k) + 1, 0);
   for(int v= 0; v < n; ++v)
    if(deg[v] >= 0) ++hist[deg[v]];
   long long sum= 0;
   int need= k;
   for(int d= k; d >= 0 && need > 0; --d) {
    const int t= std::min(need, hist[d]);
    sum+= 1LL * t * d;
    need-= t;
   }
   if(sum < edges) return std::nullopt;
  }
 }
 // 残った頂点を kernel に縮める。残る頂点の次数は 2 以上 k 以下なので、その数は k^2 以下。
 std::vector<int> id(n, -1), orig;
 orig.reserve(std::size_t(edges));
 for(int v= 0; v < n; ++v)
  if(deg[v] > 0) id[v]= int(orig.size()), orig.push_back(v);
 const int N= int(orig.size());
 std::vector<int> kstart(N + 1, 0);
 for(int i= 0; i < N; ++i) kstart[i + 1]= kstart[i] + deg[orig[i]];
 std::vector<int> kadj(kstart[N]);
 for(int i= 0; i < N; ++i) {
  const int v= orig[i];
  int pos= kstart[i];
  for(int j= start[v], e= j + len[v]; j < e; ++j)
   if(deg[flat[j]] >= 0) kadj[pos++]= id[flat[j]];
  assert(pos == kstart[i + 1]);
 }
 bounded_vertex_cover_internal::KernelSolver solver(N, std::move(kstart), std::move(kadj), k);
 if(!solver.dfs()) return std::nullopt;
 for(const int u: solver.cover) cover.push_back(orig[u]);
 return cover;
}
