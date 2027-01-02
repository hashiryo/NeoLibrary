#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <deque>
#include <memory>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/algo/optimize/clique/sparse_independent_set.hpp"
#include "neo/algo/optimize/matching/BipartiteMatching.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 無向グラフの最大クリーク、最大独立集合、最小頂点被覆、クリークの列挙と、重み付きの最大クリーク、最大独立集合。
// 頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)。自己ループは無視し、多重辺は 1 本として扱う。
// - max_clique(n, es): 最大クリークを 1 つ返す。
// - max_independent_set(n, es): 最大独立集合を 1 つ返す。二部グラフは最大マッチングから求める。それ以外は、
//   補グラフの最大クリークと sparse_independent_set.hpp の branch-and-reduce (max_independent_set_sparse) のうち、
//   n と辺の本数から選んだほうで解く。
// - min_vertex_cover(n, es): 最小頂点被覆を 1 つ返す (最大独立集合の補集合)。
// - enumerate_cliques(n, es, out): 空でないクリークを 1 つずつ out(clique) に渡す。
// - max_weight_clique(n, es, w): 重みの和が最大のクリークを 1 つ返す。w は各頂点の重み (0 以上) の並びで、大きさは n。
//   重みが 0 の頂点は探索から除く。重みがすべて 0 のときは空の列を返す。
// - max_weight_independent_set(n, es, w): 重みの和が最大の独立集合を 1 つ返す。補グラフの最大重みクリークとして求める。
// 返す頂点の並びは探索で選んだ順で、番号の昇順ではない。最大のものは複数あることがあり、そのうちの 1 つを返す。
//
// 最大クリークは、候補の頂点を貪欲に彩色し、色の数を上界にする分枝限定 (BBMC, San Segundo 2011) で求める。
// 重み付きの max_weight_clique も同じ探索を使い、色ごとの最大の重みの和を上界にする。
// 隣接と候補はビット列で持つ。1 行の語数は 1、2、4、8、16、64、512 のうち頂点の数に足りるものをテンプレート引数で選び、短い行のループを展開させる。
// 頂点は根で 1 回だけ並べ直す。重みなしでは、次数の小さい頂点から順に外した順の逆に並べ、その順に彩色した色の順に並べ直す。
// 二部グラフの独立集合のように、形のあるグラフでは、この並べ方でないと上界が緩んで終わらないことがある。
// 重み付きでは、次数の大きい順 (同じなら重みの大きい順、番号の小さい順) に並べる。
// 節では、上界が今の最良を超えない色までの頂点を分枝の候補から外し、残りを色の大きいほうから試す。
// 頂点が 512 個を超えるグラフの最大クリークは、次数の小さい頂点から順に外し、外した頂点ごとに、あとに残っていた隣だけの小さい問題を解く。
// どのクリークも、最初に外れる頂点の問題に入る。小さい問題の大きさは縮退数以下なので、疎な大きいグラフでも解ける。
// 計算量は最悪 2^n。作業領域は隣接のビット列の n^2 / 8 byte ほど (分けて解くときは縮退数の 2 乗)。
// クリークの列挙は、次数の小さい頂点から順に外していく順で、外す頂点を必ず含むクリークだけを深さ優先で作るので、どのクリークも 1 回だけ出る。
namespace clique_internal {
using u128= __uint128_t;
using u64= unsigned long long;
// f(0), …, f(W - 1)。W が 8 以下なら、添字を定数にして展開する (gcc は -O2 で短いループを展開せず、ビット列がメモリに置かれたままになる)。
template <int W, class F> [[gnu::always_inline]] inline void each_word(F&& f) {
 if constexpr(W <= 8) [&]<int... I>(std::integer_sequence<int, I...>) __attribute__((always_inline)) { (f(std::integral_constant<int, I>()), ...); }(std::make_integer_sequence<int, W>());
 else
  for(int i= 0; i < W; ++i) f(i);
}
// W 語のビット列。
template <int W> struct Bits {
 std::array<u64, W> a{};
 [[gnu::always_inline]] bool any() const {
  u64 r= 0;
  each_word<W>([&](auto i) __attribute__((always_inline)) { r|= a[i]; });
  return r;
 }
 int count() const {
  int r= 0;
  for(u64 x: a) r+= __builtin_popcountll(x);
  return r;
 }
 [[gnu::always_inline]] void set(int i) { a[i >> 6]|= u64(1) << (i & 63); }
 [[gnu::always_inline]] void reset(int i) { a[i >> 6]&= ~(u64(1) << (i & 63)); }
 // *this = x & y
 [[gnu::always_inline]] void meet(const Bits& x, const Bits& y) {
  each_word<W>([&](auto i) __attribute__((always_inline)) { a[i]= x.a[i] & y.a[i]; });
 }
};
// n 頂点に足りる語数 W を選んで f.operator()<W>() を呼ぶ。
template <class F> auto with_words(int n, F&& f) {
 assert(n <= 512 * 64);
 if(n <= 64) return f.template operator()<1>();
 if(n <= 128) return f.template operator()<2>();
 if(n <= 256) return f.template operator()<4>();
 if(n <= 512) return f.template operator()<8>();
 if(n <= 1024) return f.template operator()<16>();
 if(n <= 4096) return f.template operator()<64>();
 return f.template operator()<512>();
}
// 重みなしのときの重み。
struct Unit {
 using S= int;
 [[gnu::always_inline]] S operator[](int) const { return 1; }
};
// 重みの和 sum の最良のクリーク。v は振り直した番号。
template <class S> struct Best {
 S sum= 0;
 std::vector<int> v;
};
// 頂点の番号を振り直した隣接 adj の上の分枝限定。w[v] は v の重みで、正であること。
template <int W, class Wt> class Search {
 using B= Bits<W>;
 using S= typename Wt::S;
 // 短いビット列は値で持ってレジスタに載せる。長いものは、深い再帰でスタックを使い切らないように、深さごとの領域に置く。
 static constexpr bool SMALL= W <= 8;
 struct Level {
  B P;
  std::unique_ptr<int[]> v;  // 分枝する頂点。後ろから試す
  std::unique_ptr<S[]> ub;   // v[i] を含み、v[i + 1] より後ろを含まないクリークの重みの上界
 };
 const std::vector<B>& adj;
 const Wt& w;
 Best<S>& best;
 std::vector<int> cur;
 std::deque<Level> levels;
 std::array<B, SMALL ? 1 : 2> tmp;
 Level& level(std::size_t d) {
  while(levels.size() <= d) levels.push_back({B{}, std::unique_ptr<int[]>(new int[adj.size()]), std::unique_ptr<S[]>(new S[adj.size()])});
  return levels[d];
 }
 // 候補 P を貪欲に彩色し、分枝する頂点の数を返す。sum は今のクリークの重み。
 [[gnu::always_inline]] int colour(const B& P, S sum, int* v, S* ub) {
  B u, q;
  B &U= SMALL ? u : tmp[0], &Q= SMALL ? q : tmp[SMALL ? 0 : 1];
  U= P;
  int m= 0, first= 0;
  for(S bound= sum;;) {
   if constexpr(SMALL) {
    if(!U.any()) return m;
   } else {
    while(first < W && !U.a[first]) ++first;
    if(first == W) return m;
   }
   // 番号の小さい頂点から、隣り合わないものを 1 つの色に集める。この中からクリークに入るのは 1 頂点まで。
   Q= U;
   S mx= 0;
   const int start= m;
   each_word<W>([&](auto i) __attribute__((always_inline)) {
    while(Q.a[i]) {
     const u64 b= Q.a[i] & -Q.a[i];
     const int x= i * 64 + __builtin_ctzll(b);
     const B& ax= adj[x];
     Q.a[i]^= b, U.a[i]^= b;
     if constexpr(SMALL) each_word<W>([&](auto j) __attribute__((always_inline)) {
      if constexpr(j >= i) Q.a[j]&= ~ax.a[j];
     });
     else
      for(int j= i; j < W; ++j) Q.a[j]&= ~ax.a[j];
     mx= std::max(mx, w[x]), v[m++]= x;
    }
   });
   bound+= mx;
   if(bound <= best.sum) m= start;  // この色までの頂点だけでは最良を超えない
   else std::reverse(v + start, v + m), std::fill(ub + start, ub + m, bound);
  }
 }
 void expand(std::conditional_t<SMALL, B, B&> P, S sum, std::size_t dep) {
  Level& l= level(dep);
  int* const v= l.v.get();
  S* const ub= l.ub.get();
  for(int m= colour(P, sum, v, ub); m--;) {
   if(ub[m] <= best.sum) return;
   const int x= v[m];
   const S s= sum + w[x];
   cur.push_back(x);
   if(s > best.sum) best.sum= s, best.v= cur;
   B c;
   B& child= SMALL ? c : level(dep + 1).P;
   child.meet(P, adj[x]);
   if(child.any()) expand(child, s, dep + 1);
   cur.pop_back(), P.reset(x);
  }
 }
public:
 Search(const std::vector<B>& adj, const Wt& w, Best<S>& best): adj(adj), w(w), best(best) {}
 // 全頂点を彩色し、色の順に並べた頂点を p に書く。
 void colour_order(std::vector<int>& p) {
  Level& l= level(0);
  for(int i= 0; i < int(adj.size()); ++i) l.P.set(i);
  colour(l.P, 0, p.data(), l.ub.get());
  // 色の中は番号の小さい順に戻す。
  for(int i= 0, j= 0; i < int(p.size()); i= j) {
   while(j < int(p.size()) && l.ub[j] == l.ub[i]) ++j;
   std::reverse(p.begin() + i, p.begin() + j);
  }
 }
 // 初めの解を作る。番号の小さいほうから starts 個の頂点のそれぞれに、残る候補のうち重みのいちばん大きい頂点を足していく。
 void greedy(int starts) {
  B& cand= level(0).P;
  for(int s= 0; s < starts; ++s) {
   cur.assign(1, s), cand= adj[s];
   S sum= w[s];
   for(int x= s; x >= 0;) {
    x= -1;
    for(int i= 0; i < W; ++i)
     for(u64 y= cand.a[i]; y; y&= y - 1)
      if(const int z= i * 64 + __builtin_ctzll(y); x < 0 || w[x] < w[z]) {
       x= z;
       if constexpr(std::is_same_v<Wt, Unit>) {
        i= W;
        break;
       }
      }
    if(x >= 0) cur.push_back(x), sum+= w[x], cand.meet(cand, adj[x]);
   }
   if(sum > best.sum) best.sum= sum, best.v= cur;
  }
  cur.clear();
 }
 // 初めの解を作る。全頂点を候補にして、候補の中の次数がいちばん大きい頂点を足していく。重みなしで使う。
 // 完全二部グラフのように色の数が最大クリークの大きさと一致するグラフでは、ここで最大のものが見つかると、すぐ終わる。
 void greedy_by_degree() {
  const int n= int(adj.size());
  std::vector<int> deg(n);
  B &cand= level(0).P, &next= level(1).P;
  cand= B{};
  for(int i= 0; i < n; ++i) cand.set(i), deg[i]= adj[i].count();
  const auto each= [](const B& b, auto&& f) {
   for(int i= 0; i < W; ++i)
    for(u64 y= b.a[i]; y; y&= y - 1) f(i * 64 + __builtin_ctzll(y));
  };
  for(cur.clear(); cand.any(); cand= next) {
   int x= -1;
   each(cand, [&](int v) {
    if(x < 0 || deg[v] > deg[x]) x= v;
   });
   cur.push_back(x), next.meet(cand, adj[x]);
   if(!next.any()) break;
   for(int i= 0; i < W; ++i) cand.a[i]&= ~next.a[i];  // 候補から外れる頂点
   each(cand, [&](int v) {
    B c;
    c.meet(adj[v], next), each(c, [&](int u) { --deg[u]; });
   });
  }
  if(int(cur.size()) > best.sum) best.sum= int(cur.size()), best.v= cur;
  cur.clear();
 }
 // 全頂点の中で、prefix (どの頂点とも隣り合い、重みの和が sum の頂点の並び) に足せる最良のものを探す。
 void run(const std::vector<int>& prefix, S sum) {
  cur= prefix;
  if(sum > best.sum) best.sum= sum, best.v= cur;
  if(adj.empty()) return;
  B& all= level(0).P;
  all= B{};
  for(int i= 0; i < int(adj.size()); ++i) all.set(i);
  expand(all, sum, 0);
 }
};
// 振り直した番号の重み。
template <class Wt> struct Renumbered {
 using S= typename Wt::S;
 std::vector<S> w;
 [[gnu::always_inline]] S operator[](int v) const { return w[v]; }
};
template <class Wt> auto renumber(const Wt& w, const std::vector<int>& vs) {
 if constexpr(std::is_same_v<Wt, Unit>) return Unit();
 else {
  Renumbered<Wt> r;
  for(int v: vs) r.w.push_back(w[v]);
  return r;
 }
}
// 頂点 vs の中の最大クリークを、全体を 1 つの問題にして解く。COMP なら補グラフで解く。id[v] は vs の中の位置で、入らない頂点は -1。
template <int W, bool COMP, class Es, class Wt> std::vector<int> solve_whole(const Es& es, const Wt& w, std::vector<int>& vs, std::vector<int>& id) {
 const int k= int(vs.size());
 std::vector<Bits<W>> adj(k);
 // vs の並びで番号を振り直した隣接を組む。
 const auto build= [&] {
  for(int i= 0; i < k; ++i) id[vs[i]]= i;
  std::fill(adj.begin(), adj.end(), Bits<W>{});
  for(const auto& e: es) {
   const auto& [x, y]= e;
   const int a= id[int(x)], b= id[int(y)];
   if(a >= 0 && b >= 0 && a != b) adj[a].set(b), adj[b].set(a);
  }
  if constexpr(COMP) {
   Bits<W> all;
   for(int i= 0; i < k; ++i) all.set(i);
   for(int i= 0; i < k; ++i) {
    adj[i].set(i);
    for(int j= 0; j < W; ++j) adj[i].a[j]= all.a[j] & ~adj[i].a[j];
   }
  }
 };
 // vs[i] を、もとの vs[p[i]] にする。
 const auto permute= [&](const std::vector<int>& p) {
  std::vector<int> r;
  for(int i: p) r.push_back(vs[i]);
  vs.swap(r);
 };
 std::vector<int> p(k);
 build();
 if constexpr(std::is_same_v<Wt, Unit>) {
  // 次数の小さい頂点 (同じなら番号の小さい頂点) から順に外し、その逆の順に並べる。key は (次数, 番号)。
  std::vector<unsigned> key(k);
  for(int i= 0; i < k; ++i) key[i]= unsigned(adj[i].count()) << 15 | unsigned(i);
  for(int t= k; t--;) {
   unsigned mn= ~0u;
   for(unsigned x: key) mn= std::min(mn, x);
   const int v= int(mn & 32767);
   p[t]= v, key[v]= ~0u;
   for(int i= 0; i < W; ++i)
    for(u64 y= adj[v].a[i]; y; y&= y - 1)
     if(unsigned& x= key[i * 64 + __builtin_ctzll(y)]; x != ~0u) x-= 1u << 15;
  }
  permute(p), build();
  // その順に全頂点を彩色し、色の順に並べ直す。候補が減っても色の分かれ方が崩れにくく、上界が緩まない。
  Best<int> none;
  Search<W, Unit>(adj, w, none).colour_order(p);
 } else {
  std::vector<int> deg(k);
  for(int i= 0; i < k; ++i) deg[i]= adj[i].count(), p[i]= i;
  std::sort(p.begin(), p.end(), [&](int a, int b) { return deg[a] != deg[b] ? deg[a] > deg[b] : w[vs[a]] != w[vs[b]] ? w[vs[a]] > w[vs[b]] : a < b; });
 }
 permute(p), build();
 const auto nw= renumber(w, vs);
 Best<typename Wt::S> best;
 Search<W, std::decay_t<decltype(nw)>> search(adj, nw, best);
 search.greedy(W <= 2 ? std::min(k, 24) : 1);
 if constexpr(std::is_same_v<Wt, Unit>) search.greedy_by_degree();
 search.run({}, 0);
 for(int& v: best.v) v= vs[v];
 return best.v;
}
// 頂点 vs の中の最大クリークを、次数の小さい頂点から順に外し、外した頂点ごとに、あとに残っていた隣の中で解く。
template <class Es, class Wt> std::vector<int> solve_split(const Es& es, const Wt& w, const std::vector<int>& vs, const std::vector<int>& id) {
 const int k= int(vs.size());
 std::vector<int> head(k + 1), to;
 const auto each= [&](auto&& f) {
  for(const auto& e: es) {
   const auto& [x, y]= e;
   const int a= id[int(x)], b= id[int(y)];
   if(a >= 0 && b >= 0 && a != b) f(a, b), f(b, a);
  }
 };
 each([&](int a, int) { ++head[a + 1]; });
 std::partial_sum(head.begin(), head.end(), head.begin());
 to.resize(head[k]);
 {
  std::vector<int> p(head.begin(), head.end() - 1);
  each([&](int a, int b) { to[p[a]++]= b; });
 }
 // 次数ごとの区画に頂点を並べ、次数が 1 減るたびに区画の先頭と入れ替える (bin sort)。ord が外す順。
 std::vector<int> deg(k), ord(k), pos(k), bin(1);
 for(int v= 0; v < k; ++v) deg[v]= head[v + 1] - head[v];
 bin.resize(*std::max_element(deg.begin(), deg.end()) + 2);
 for(int d: deg) ++bin[d + 1];
 std::partial_sum(bin.begin(), bin.end(), bin.begin());
 for(int v= 0; v < k; ++v) ord[pos[v]= bin[deg[v]]++]= v;
 for(int d= int(bin.size()) - 1; d; --d) bin[d]= bin[d - 1];
 bin[0]= 0;
 for(int i= 0; i < k; ++i)
  for(int v= ord[i], j= head[v]; j < head[v + 1]; ++j)
   if(const int u= to[j]; deg[u] > deg[v]) {
    const int p= bin[deg[u]]++, x= ord[p];
    std::swap(ord[p], ord[pos[u]]), pos[x]= pos[u], pos[u]= p, --deg[u];
   }
 // 頂点ごとに、あとで外れる隣を、外れるのが遅い順に並べる (先頭ほど密な所の頂点)。
 std::vector<int> end(head.begin(), head.end() - 1), mark(k, -1);
 {
  const std::vector<int> all= to;
  for(int i= k; i--;)
   for(int v= ord[i], j= head[v]; j < head[v + 1]; ++j)
    if(const int u= all[j]; pos[u] < i && (end[u] == head[u] || to[end[u] - 1] != v)) to[end[u]++]= v;
 }
 Best<typename Wt::S> best;
 std::vector<int> ans;
 for(int i= k; i--;) {
  const int v= ord[i], m= end[v] - head[v];
  typename Wt::S sum= w[vs[v]];
  for(int j= head[v]; j < end[v]; ++j) sum+= w[vs[to[j]]];
  if(sum <= best.sum) continue;
  with_words(m, [&]<int W>() {
   std::vector<Bits<W>> adj(m);
   std::vector<int> sub(to.begin() + head[v], to.begin() + end[v]);
   for(int a= 0; a < m; ++a) mark[sub[a]]= a;
   for(int a= 0; a < m; ++a)
    for(int j= head[sub[a]]; j < end[sub[a]]; ++j)
     if(const int b= mark[to[j]]; b >= 0) adj[a].set(b), adj[b].set(a);
   for(int x: sub) mark[x]= -1;
   for(int& x: sub) x= vs[x];
   const auto nw= renumber(w, sub);
   const auto before= best.sum;
   Search<W, std::decay_t<decltype(nw)>>(adj, nw, best).run({}, w[vs[v]]);
   if(best.sum > before) {
    ans.assign(1, vs[v]);
    for(int x: best.v) ans.push_back(sub[x]);
   }
  });
 }
 return ans;
}
// 重みの和が最大のクリーク (COMP なら独立集合) を 1 つ、元の番号で返す。w[v] は v の重みで、0 の頂点は使わない。
template <bool COMP, EdgeRange Es, class Wt> std::vector<int> solve(int n, const Es& es, const Wt& w) {
 std::vector<int> vs, id(n, -1);
 for(int v= 0; v < n; ++v)
  if(w[v] > 0) id[v]= int(vs.size()), vs.push_back(v);
 for(const auto& e: es) {
  const auto& [x, y]= e;
  assert(0 <= int(x) && int(x) < n && 0 <= int(y) && int(y) < n), (void)x, (void)y;
 }
 if(vs.empty()) return {};
 if constexpr(!COMP)
  if(vs.size() > 512) return solve_split(es, w, vs, id);
 return with_words(int(vs.size()), [&]<int W>() { return solve_whole<W, COMP>(es, w, vs, id); });
}
// 二部でないグラフの最大独立集合を sparse_independent_set.hpp の branch-and-reduce で解くかどうか。m は es の長さ。
// n が補グラフのビット列の上限 (512 * 64 語) を超えるとき、平均次数 2m/n が 4 以下のとき、
// n が 4096 以上で辺の密度 m / (n(n - 1) / 2) が 1% 以下のときに使う。測った表は md/algo/optimize/clique/clique.md にある。
[[gnu::always_inline]] inline bool use_sparse_independent_set(int n, std::size_t m) {
 if(n > 512 * 64) return true;
 if(m <= 2 * std::size_t(n)) return true;
 return n >= 4096 && 200ull * m <= 1ull * n * (n - 1);
}
// 1 行 w 語の bitset a の、頂点 v の行の先頭。
[[gnu::always_inline]] inline const u128* row(const std::vector<u128>& a, int w, int v) { return a.data() + std::size_t(v) * w; }
// 1 行の 1 の数。
[[gnu::always_inline]] inline int count_row(const u128* a, int w) {
 int c= 0;
 for(int i= 0; i < w; ++i) c+= __builtin_popcountll(u64(a[i] >> 64)) + __builtin_popcountll(u64(a[i]));
 return c;
}
// 辺の並びから、1 行 ceil(n / 128) 語の隣接の bitset を組む (列挙で使う)。自己ループは無視し、多重辺は同じ辺として扱う。
template <EdgeRange Es> inline std::vector<u128> build(int n, const Es& es) {
 const int w= (n + 127) >> 7;
 std::vector<u128> adj(std::size_t(n) * w);
 for(const auto& e: es) {
  const auto& [a0, b0]= e;
  const int a= int(a0), b= int(b0);
  assert(0 <= a && a < n && 0 <= b && b < n);
  if(a == b) continue;
  adj[std::size_t(a) * w + (b >> 7)]|= u128(1) << (b & 127);
  adj[std::size_t(b) * w + (a >> 7)]|= u128(1) << (a & 127);
 }
 return adj;
}
}  // namespace clique_internal
// 最大クリークを 1 つ返す。頂点の並びは選んだ順で、番号の昇順ではない。
template <EdgeRange Es> inline std::vector<int> max_clique(int n, const Es& es) { return clique_internal::solve<false>(n, es, clique_internal::Unit()); }
// 最大独立集合を 1 つ返す。二部グラフは最大マッチングから多項式時間で求める。それ以外は、n が大きいときと辺が少ないときに
// branch-and-reduce、残りは補グラフの最大クリークで解く。返す頂点の並びは番号の昇順とは限らない。
template <EdgeRange Es> inline std::vector<int> max_independent_set(int n, const Es& es) {
 // 二部グラフの辺は、多重辺を除けば n^2 / 4 本以下。それより多いときは塗り分けを試さず、下の解き方に回す。
 if(es.size() <= std::size_t(n) * n / 4)
  if(const std::vector<int> color= bipartite_coloring(n, es); !color.empty()) return BipartiteMatching(color, es).max_independent_set();
 if(clique_internal::use_sparse_independent_set(n, es.size())) return max_independent_set_sparse(n, es);
 return clique_internal::solve<true>(n, es, clique_internal::Unit());
}
// 最小頂点被覆を 1 つ返す。番号の昇順。大きさは n - (最大独立集合の大きさ) で、補集合が最大独立集合になる。
template <EdgeRange Es> inline std::vector<int> min_vertex_cover(int n, const Es& es) {
 std::vector<char> in(n, 0);
 for(int v: max_independent_set(n, es)) in[v]= 1;
 std::vector<int> ret;
 for(int v= 0; v < n; ++v)
  if(!in[v]) ret.push_back(v);
 return ret;
}
// 空でないクリークを 1 つずつ out(clique) に渡す。clique は選んだ順で、番号の昇順ではない。空のクリークは渡さない。
template <EdgeRange Es, class F> inline void enumerate_cliques(int n, const Es& es, const F& out) {
 using clique_internal::u128;
 const int w= (n + 127) >> 7;
 const std::vector<u128> adj= clique_internal::build(n, es);
 std::vector<u128> buf;
 std::vector<int> deg(n), clique, nbd;
 for(int u= 0; u < n; ++u) deg[u]= clique_internal::count_row(clique_internal::row(adj, w, u), w);
 // 縮退の順に頂点を外す。外す頂点を必ず含むクリークを、外したあとも残る頂点の中の隣接だけから作る。
 int nn= 0;
 auto dfs= [&](auto& dfs, int k) -> void {
  out(clique);
  for(int i= k; i < nn; ++i) {
   const int v= nbd[i];
   const u128* a= clique_internal::row(adj, w, v);
   bool all= 1;
   for(int j= 0; j < w; ++j) all&= (a[j] & buf[j]) == buf[j];
   if(!all) continue;
   clique.push_back(v);
   buf[v >> 7]|= u128(1) << (v & 127);
   dfs(dfs, i + 1);
   clique.pop_back();
   buf[v >> 7]^= u128(1) << (v & 127);
  }
 };
 std::vector<char> unused(n, 1);
 for(int _= n; _--;) {
  int v= 0, min_d= n;
  for(int i= n; i--;)
   if(unused[i] && min_d > deg[i]) v= i, min_d= deg[i];
  clique.assign(1, v);
  buf.assign(w, 0);
  buf[v >> 7]|= u128(1) << (v & 127);
  nbd.clear();
  const u128* a= clique_internal::row(adj, w, v);
  for(int i= 0; i < n; ++i)
   if(((a[i >> 7] >> (i & 127)) & 1) & unused[i]) nbd.push_back(i);
  nn= int(nbd.size());
  dfs(dfs, 0);
  unused[v]= 0;
  for(const int u: nbd) --deg[u];
 }
}
// 重み付きの最大クリークと最大独立集合。
// 頂点は 0 から n - 1 の番号で、es は辺 {u, v} の並び (EdgeRange)、w は各頂点の重み (0 以上) の並びで、大きさは n。
// 返すのは重みの和が最大のクリーク (独立集合) の頂点の列で、並びは探索で選んだ順 (番号の昇順ではない)。
// 和が最大のものは複数あることがあり、そのうちの 1 つを返す。
// 重みが 0 の頂点は、含んでも和が増えないので探索から除く。そのため重みがすべて 0 のときは空の列を返す。
// 自己ループは無視し、多重辺は 1 本として扱う。端点が 0 <= v < n の外、w の大きさが n でない、負の重みがあるときは assert で止まる。
// 探索は上の max_clique と同じもので、色の数の代わりに、色ごとの最大の重みの和を上界にする。計算量は最悪 2^n。
namespace weighted_clique_internal {
struct Weights {
 using S= long long;
 const std::vector<long long>& w;
 [[gnu::always_inline]] S operator[](int v) const { return w[v]; }
};
template <bool COMP, EdgeRange Es> std::vector<int> solve(int n, const Es& es, const std::vector<long long>& w) {
 assert(w.size() == std::size_t(n));
 for(int v= 0; v < n; ++v) assert(w[v] >= 0);
 return clique_internal::solve<COMP>(n, es, Weights{w});
}
}  // namespace weighted_clique_internal
// 重み付きの最大クリークを 1 つ返す。重みは 0 以上で、和が最大のクリークの頂点の列を選んだ順 (昇順でない) に返す。
template <EdgeRange Es> inline std::vector<int> max_weight_clique(int n, const Es& es, const std::vector<long long>& w) { return weighted_clique_internal::solve<false>(n, es, w); }
// 重み付きの最大独立集合を 1 つ返す。補グラフの最大重みクリーク。頂点の並びは選んだ順 (昇順でない)。
template <EdgeRange Es> inline std::vector<int> max_weight_independent_set(int n, const Es& es, const std::vector<long long>& w) { return weighted_clique_internal::solve<true>(n, es, w); }
