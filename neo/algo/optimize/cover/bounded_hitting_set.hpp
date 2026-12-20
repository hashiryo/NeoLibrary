#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>
// 大きさが k 以下の hitting set を 1 つ求める (FPT、パラメータ k)。頂点は 0 から n - 1 の番号で、sets は
// ハイパー辺の並び。各ハイパー辺は頂点の列 (std::vector<int> など) で、大きさ 0 の辺も受ける。
// hitting set とは、どの辺についてもその辺の頂点を少なくとも 1 つ含む頂点の集合。大きさが k 以下の
// hitting set があれば、その頂点の番号の列を返す (選んだ順で、昇順ではない)。無ければ std::nullopt。
// - 辺の中の重複する頂点は 1 つとして扱い、1 要素の辺 (自己ループに当たるもの) の頂点は必ず選ぶ。
// - 空の辺があれば std::nullopt。頂点の番号が 0 <= v < n の外なら assert で止まる。
// - k < 0 なら std::nullopt。辺が 1 本も無ければ k >= 0 で空の列。n = 0 で辺があれば std::nullopt。
// 算法は d を辺の最大の大きさとして O(d^k (n + m)) ほど。根で次の還元を繰り返す。
// - 同じ辺をまとめ、辺 A が辺 B の部分集合なら B を落とす (A を当てれば B も当たる)。
// - 大きさ 1 の辺の頂点を取る。取った頂点を含む辺は消す。
// - 次数 (属する辺の数) が 1 の頂点 v は、その辺のほかの頂点 u で置き換えられる (v を含む辺はその 1 本だけ
//   なので、v の代わりに u を選んでも当たる辺が減らない)。v を辺から消す。辺が 1 要素になればその頂点を取る。
// - 大きさ 2 の辺が k 本を超えて接する頂点 v は必ず取る (v を取らないと、その辺のほかの頂点をすべて取ることに
//   なり k 個を超える)。d = 2 の「次数 > k なら取る」の一般化。
// - 互いに頂点を共有しない辺を k + 1 本集められたら std::nullopt。
// 残りを分枝する。残った辺のうち最小の大きさの辺を選び、その頂点を次数の大きい順に 1 つ取る分枝を試す
// (高々 d 分枝)。予算 k で当てられる辺の数は、次数の大きいほうから k 個の頂点の次数の和以下なので、
// 残る辺の数がそれを超えたら枝を切る。
// 時間は、前処理 (辺の並べ替えと部分集合の判定) に O(d 2^d m + m log m)、還元に O(d^2 (n + m))、分枝に
// 最悪 O(d^k (n + m))。作業領域は O(n + d m)。
// k の上限は置かず assert もしない。目安は辺の大きさ d に合わせて k <= 20 (d = 2)、k <= 12 (d = 3)、
// k <= 8 (d >= 4) ほどで、k が大きくても正しい答えを返すが、最悪 d^k の時間と k 段の再帰の深さになる。
namespace bounded_hitting_set_internal {
inline uint64_t edge_hash(const int* a, int s) {
 uint64_t h= 0x9e3779b97f4a7c15ULL ^ uint64_t(s);
 for(int i= 0; i < s; ++i) h= (h ^ uint64_t(a[i] + 0x9e3779b9)) * 0xbf58476d1ce4e5b9ULL;
 h^= h >> 31;
 h*= 0x94d049bb133111ebULL;
 h^= h >> 31;
 return h;
}
// 根の還元のあとに残った辺を分枝で探す。辺は縮まない (頂点を取ると、その頂点を含む辺が消えるだけ)。
struct KernelSolver {
 static constexpr int BMAX= 32;
 int N, K, rem, maxdeg;
 std::vector<int> koff, klen, kvals;
 std::vector<int> vstart, vedges;
 std::vector<int> deg, dcnt;
 std::vector<char> alive;
 std::vector<int> bpos;
 std::vector<std::vector<int>> bucket;
 std::vector<int> big;
 std::vector<int> chosen, log;
 void init(int N_, std::vector<int>&& koff_, std::vector<int>&& klen_, std::vector<int>&& kvals_, std::vector<int>&& vstart_, std::vector<int>&& vedges_, std::vector<int>&& deg_, int k, std::vector<int>&& chosen_) {
  N= N_, koff= std::move(koff_), klen= std::move(klen_), kvals= std::move(kvals_);
  vstart= std::move(vstart_), vedges= std::move(vedges_), deg= std::move(deg_);
  chosen= std::move(chosen_);
  K= int(klen.size()), rem= K;
  alive.assign(K, 1);
  bpos.resize(K);
  bucket.assign(BMAX + 1, {});
  for(int e= 0; e < K; ++e) {
   std::vector<int>& b= klen[e] <= BMAX ? bucket[klen[e]] : big;
   bpos[e]= int(b.size());
   b.push_back(e);
  }
  dcnt.assign(K + 2, 0);
  maxdeg= 0;
  for(const int d: deg) {
   ++dcnt[d];
   if(d > maxdeg) maxdeg= d;
  }
  chosen.reserve(chosen.size() + std::size_t(k));
  log.reserve(K);
 }
 [[gnu::always_inline]] std::vector<int>& bucket_of(int e) {
  return klen[e] <= BMAX ? bucket[klen[e]] : big;
 }
 [[gnu::always_inline]] void bucket_remove(int e) {
  std::vector<int>& b= bucket_of(e);
  const int p= bpos[e], last= b.back();
  b[p]= last, bpos[last]= p;
  b.pop_back();
 }
 [[gnu::always_inline]] void bucket_add(int e) {
  std::vector<int>& b= bucket_of(e);
  bpos[e]= int(b.size());
  b.push_back(e);
 }
 [[gnu::always_inline]] void deg_inc(int v) {
  const int d= ++deg[v];
  ++dcnt[d];
  if(d > maxdeg) maxdeg= d;
 }
 [[gnu::always_inline]] void deg_dec(int v) {
  const int d= deg[v]--;
  --dcnt[d];
  ++dcnt[d - 1];
  if(d == maxdeg && dcnt[maxdeg] == 0)
   while(maxdeg > 0 && dcnt[maxdeg] == 0) --maxdeg;
 }
 // 予算 budget で辺をすべて当てられるかを分枝で探す。見つかったら true で、chosen に選んだ頂点が積まれる。
 bool dfs(int budget) {
  if(rem == 0) return true;
  if(budget == 0) return false;
  // 予算 budget で当てられる辺は、次数の大きいほうから budget 個の頂点の次数の和以下。
  if(rem > (long long)budget * maxdeg) return false;
  {
   long long sum= 0;
   int need= budget;
   int steps= 0;
   for(int d= maxdeg; d > 0 && need > 0; --d) {
    const int c= dcnt[d];
    if(c == 0) continue;
    const int t= c < need ? c : need;
    sum+= (long long)t * d;
    need-= t;
    if(++steps > 512) {
     sum= rem;
     break;
    }
   }
   if(sum < rem) return false;
  }
  // 最小の大きさの残った辺を 1 本選ぶ。
  int e= -1;
  for(int s= 2; s <= BMAX; ++s)
   if(!bucket[s].empty()) {
    e= bucket[s].back();
    break;
   }
  if(e == -1) e= big.back();
  const int s= klen[e];
  int buf[16];
  std::vector<int> vbuf;
  int* vs= buf;
  if(s > 16) {
   vbuf.resize(s);
   vs= vbuf.data();
  }
  for(int i= 0; i < s; ++i) vs[i]= kvals[koff[e] + i];
  // 次数の大きい順 (同じなら番号の小さい順) に並べる。辺の頂点は番号の昇順なので、安定な挿入でよい。
  for(int i= 1; i < s; ++i) {
   const int v= vs[i];
   int j= i;
   while(j > 0 && deg[vs[j - 1]] < deg[v]) vs[j]= vs[j - 1], --j;
   vs[j]= v;
  }
  for(int i= 0; i < s; ++i) {
   const int v= vs[i];
   const std::size_t logsz= log.size();
   chosen.push_back(v);
   for(int j= vstart[v], je= vstart[v + 1]; j < je; ++j) {
    const int f= vedges[j];
    if(!alive[f]) continue;
    alive[f]= 0;
    --rem;
    bucket_remove(f);
    log.push_back(f);
    for(int t= koff[f], te= t + klen[f]; t < te; ++t) deg_dec(kvals[t]);
   }
   if(dfs(budget - 1)) return true;
   while(log.size() > logsz) {
    const int f= log.back();
    log.pop_back();
    alive[f]= 1;
    ++rem;
    bucket_add(f);
    for(int t= koff[f], te= t + klen[f]; t < te; ++t) deg_inc(kvals[t]);
   }
   chosen.pop_back();
  }
  return false;
 }
};
}  // namespace bounded_hitting_set_internal
template <class Sets> inline std::optional<std::vector<int>> bounded_hitting_set(int n, const Sets& sets, int k) {
 assert(n >= 0);
 // 辺を平らな列に写し、辺の中の重複する頂点を落とす。
 std::vector<int> off{0}, len, vals;
 {
  std::vector<int> tmp;
  bool has_empty= false;
  for(const auto& s: sets) {
   tmp.clear();
   for(const auto& x: s) {
    const int v= int(x);
    assert(0 <= v && v < n);
    tmp.push_back(v);
   }
   std::sort(tmp.begin(), tmp.end());
   tmp.erase(std::unique(tmp.begin(), tmp.end()), tmp.end());
   if(tmp.empty()) has_empty= true;
   vals.insert(vals.end(), tmp.begin(), tmp.end());
   off.push_back(int(vals.size()));
   len.push_back(int(tmp.size()));
  }
  const int m= int(len.size());
  if(k < 0) return std::nullopt;
  if(has_empty) return std::nullopt;
  if(m == 0) return std::vector<int>{};
 }
 // 同じ辺をまとめ、部分集合でない辺だけを残す。大きさの昇順に処理すると、辺 B の真部分集合はどれも
 // 先に処理を終えて表に入っているか、そのまた部分集合に落とされているので、表を引くだけでよい。
 std::vector<int> ord(len.size());
 {
  const int m= int(len.size());
  int mx= 0;
  for(const int s: len) mx= std::max(mx, s);
  if(mx <= 64) {
   int cnt[65]= {};
   for(const int s: len) ++cnt[s];
   int sum= 0;
   for(int i= 0; i <= mx; ++i) {
    const int c= cnt[i];
    cnt[i]= sum, sum+= c;
   }
   for(int i= 0; i < m; ++i) ord[cnt[len[i]]++]= i;
  } else {
   for(int i= 0; i < m; ++i) ord[i]= i;
   std::sort(ord.begin(), ord.end(), [&](int a, int b) { return len[a] < len[b]; });
  }
 }
 std::vector<int> kept;
 {
  const int m= int(len.size());
  int cap= 16;
  while(cap < 2 * m) cap<<= 1;
  const int mask= cap - 1;
  std::vector<uint64_t> hkeys(cap, 0);
  std::vector<int> hvals(cap, -1);
  auto lookup= [&](const int* a, int s, uint64_t h) -> int {
   int p= int(h) & mask;
   while(hvals[p] != -1) {
    if(hkeys[p] == h) {
     const int e= hvals[p];
     if(len[e] == s) {
      const int* b= vals.data() + off[e];
      bool same= true;
      for(int i= 0; i < s; ++i)
       if(a[i] != b[i]) {
        same= false;
        break;
       }
      if(same) return e;
     }
    }
    p= (p + 1) & mask;
   }
   return -1;
  };
  auto insert= [&](int e, uint64_t h) {
   int p= int(h) & mask;
   while(hvals[p] != -1) p= (p + 1) & mask;
   hkeys[p]= h, hvals[p]= e;
  };
  int size_cnt[9]= {};
  std::vector<int> mark(n, 0);
  int stamp= 0;
  long long large_budget= 4000000;
  kept.reserve(m);
  for(const int e: ord) {
   const int s= len[e];
   if(s == 0) continue;
   const int* a= vals.data() + off[e];
   const uint64_t h= bounded_hitting_set_internal::edge_hash(a, s);
   bool drop= false;
   if(s <= 8) {
    bool any_proper= false;
    for(int t= 1; t < s; ++t)
     if(size_cnt[t] > 0) {
      any_proper= true;
      break;
     }
    if(any_proper)
     for(int sub_mask= 1; sub_mask < (1 << s) - 1; ++sub_mask) {
      const int t= __builtin_popcount((unsigned)sub_mask);
      if(size_cnt[t] == 0) continue;
      int sub[8], c= 0;
      for(int i= 0; i < s; ++i)
       if((sub_mask >> i) & 1) sub[c++]= a[i];
      if(lookup(sub, t, bounded_hitting_set_internal::edge_hash(sub, t)) != -1) {
       drop= true;
       break;
      }
     }
    if(!drop && size_cnt[s] > 0 && lookup(a, s, h) != -1) drop= true;
   } else {
    if(large_budget > 0) {
     large_budget-= s + 8;
     if(lookup(a, s, h) != -1) drop= true;
    }
    if(!drop && large_budget > 0) {
     ++stamp;
     for(int i= 0; i < s; ++i) mark[a[i]]= stamp;
     for(const int f: kept) {
      bool inside= true;
      for(int j= off[f], je= j + len[f]; j < je; ++j)
       if(mark[vals[j]] != stamp) {
        inside= false;
        break;
       }
      large_budget-= len[f];
      if(inside) {
       drop= true;
       break;
      }
      if(large_budget <= 0) break;
     }
    }
   }
   if(drop) continue;
   kept.push_back(e);
   insert(e, h);
   if(s <= 8) ++size_cnt[s];
  }
 }
 // 大きさ 1 の辺の頂点を取る。部分集合を落としていればこれらの頂点を含むほかの辺は残っていないが、
 // 大きい辺の部分集合の判定を省いた場合に備えて、その頂点を含む辺もここで落とす。
 std::vector<int> forced1;
 std::vector<char> is_forced(n, 0);
 for(const int e: kept)
  if(len[e] == 1) {
   const int v= vals[off[e]];
   forced1.push_back(v);
   is_forced[v]= 1;
  }
 if(int(forced1.size()) > k) return std::nullopt;
 k-= int(forced1.size());
 std::vector<int> chosen= std::move(forced1);
 // 残った辺 (大きさ 1 の辺と、その頂点を含む辺を除く) を詰め直す。
 std::vector<int> eoff{0}, elen, evals;
 eoff.reserve(kept.size() + 1), elen.reserve(kept.size());
 for(const int e: kept) {
  const int s= len[e];
  if(s == 1) continue;
  bool satisfied= false;
  for(int j= off[e], je= j + s; j < je; ++j)
   if(is_forced[vals[j]]) {
    satisfied= true;
    break;
   }
  if(satisfied) continue;
  evals.insert(evals.end(), vals.begin() + off[e], vals.begin() + off[e] + s);
  eoff.push_back(int(evals.size()));
  elen.push_back(s);
 }
 off.clear(), off.shrink_to_fit(), len.clear(), len.shrink_to_fit(), vals.clear(), vals.shrink_to_fit();
 const int Ecnt= int(elen.size());
 if(Ecnt == 0) return chosen;
 // 還元: 大きさ 1 の辺 (支配による縮小でできる)、次数 1 の頂点の支配、大きさ 2 の辺の次数 > k。
 std::vector<char> alive(Ecnt, 1);
 std::vector<int> curdeg(n, 0);
 for(const int v: evals) ++curdeg[v];
 long long rem_edges= Ecnt;
 std::vector<int> vstart(n + 1, 0);
 for(int v= 0; v < n; ++v) vstart[v + 1]= vstart[v] + curdeg[v];
 std::vector<int> vinc(evals.size());
 {
  std::vector<int> cur(vstart.begin(), vstart.begin() + n);
  for(int e= 0; e < Ecnt; ++e)
   for(int j= eoff[e], je= j + elen[e]; j < je; ++j) vinc[cur[evals[j]]++]= e;
 }
 auto has_vertex= [&](int e, int v) {
  return std::binary_search(evals.begin() + eoff[e], evals.begin() + eoff[e] + elen[e], v);
 };
 std::vector<int> forced_q, dom_q;
 dom_q.reserve(n);
 for(int v= 0; v < n; ++v)
  if(curdeg[v] == 1) dom_q.push_back(v);
 std::vector<char> taken(n, 0);
 for(const int v: chosen) taken[v]= 1;
 auto take_vertex= [&](int u) -> bool {
  chosen.push_back(u);
  if(--k < 0) return false;
  for(int j= vstart[u], je= vstart[u + 1]; j < je; ++j) {
   const int e= vinc[j];
   if(!alive[e] || !has_vertex(e, u)) continue;
   alive[e]= 0;
   --rem_edges;
   for(int t= eoff[e], te= t + elen[e]; t < te; ++t) {
    const int w= evals[t];
    if(--curdeg[w] == 1) dom_q.push_back(w);
   }
  }
  return true;
 };
 auto dom_process= [&]() {
  while(!dom_q.empty()) {
   const int v= dom_q.back();
   dom_q.pop_back();
   if(curdeg[v] != 1) continue;
   int found= -1;
   for(int j= vstart[v], je= vstart[v + 1]; j < je; ++j) {
    const int e= vinc[j];
    if(alive[e] && has_vertex(e, v)) {
     found= e;
     break;
    }
   }
   if(found == -1) {
    curdeg[v]= 0;
    continue;
   }
   const int e= found;
   const int L= elen[e];
   if(L <= 1) continue;
   int* a= evals.data() + eoff[e];
   int p= 0;
   while(a[p] != v) ++p;
   const int u= p == 0 ? a[1] : a[0];
   for(int i= p; i + 1 < L; ++i) a[i]= a[i + 1];
   elen[e]= L - 1;
   --curdeg[v];
   if(L - 1 == 1) forced_q.push_back(u);
  }
 };
 std::vector<int> mark(n, 0);
 int stamp= 0;
 auto find_two_edge_heavy= [&]() -> int {
  for(int v= 0; v < n; ++v) {
   if(curdeg[v] < 2) continue;
   ++stamp;
   int cnt= 0;
   for(int j= vstart[v], je= vstart[v + 1]; j < je; ++j) {
    const int e= vinc[j];
    if(!alive[e] || elen[e] != 2) continue;
    const int a0= evals[eoff[e]], a1= evals[eoff[e] + 1];
    if(a0 != v && a1 != v) continue;
    const int other= a0 == v ? a1 : a0;
    if(mark[other] != stamp) {
     mark[other]= stamp;
     if(++cnt > k) return v;
    }
   }
  }
  return -1;
 };
 while(true) {
  while(!forced_q.empty()) {
   const int u= forced_q.back();
   forced_q.pop_back();
   if(taken[u]) continue;
   taken[u]= 1;
   if(!take_vertex(u)) return std::nullopt;
   if(rem_edges == 0) return chosen;
  }
  dom_process();
  if(!forced_q.empty()) continue;
  if(rem_edges == 0) return chosen;
  if(k == 0) return std::nullopt;
  const int heavy= find_two_edge_heavy();
  if(heavy != -1) {
   forced_q.push_back(heavy);
   continue;
  }
  break;
 }
 // 互いに頂点を共有しない辺を k + 1 本集められたら答えは無い。短い辺から先に拾う。
 {
  std::vector<int> used(n, 0);
  int cnt= 0;
  auto try_add= [&](int e) {
   for(int j= eoff[e], je= j + elen[e]; j < je; ++j)
    if(used[evals[j]]) return false;
   ++cnt;
   if(cnt > k) return true;
   for(int j= eoff[e], je= j + elen[e]; j < je; ++j) used[evals[j]]= 1;
   return false;
  };
  for(int pass= 0; pass < 2; ++pass) {
   for(int e= 0; e < Ecnt; ++e) {
    if(!alive[e]) continue;
    if((elen[e] <= 8) != (pass == 0)) continue;
    if(try_add(e)) return std::nullopt;
   }
  }
 }
 // 残った辺の頂点を詰め、分枝のための隣接を作る。
 std::vector<int> vid(n, -1), orig;
 orig.reserve(n);
 for(int v= 0; v < n; ++v)
  if(curdeg[v] > 0) {
   vid[v]= int(orig.size());
   orig.push_back(v);
  }
 const int N= int(orig.size());
 if(k >= N) {
  chosen.insert(chosen.end(), orig.begin(), orig.end());
  return chosen;
 }
 std::vector<int> koff{0}, klen, kvals;
 klen.reserve(std::size_t(rem_edges));
 kvals.reserve(evals.size());
 for(int e= 0; e < Ecnt; ++e) {
  if(!alive[e]) continue;
  for(int j= eoff[e], je= j + elen[e]; j < je; ++j) kvals.push_back(vid[evals[j]]);
  koff.push_back(int(kvals.size()));
  klen.push_back(elen[e]);
 }
 const int K= int(klen.size());
 std::vector<int> kdeg(N, 0);
 for(const int x: kvals) ++kdeg[x];
 std::vector<int> kvstart(N + 1, 0);
 for(int i= 0; i < N; ++i) kvstart[i + 1]= kvstart[i] + kdeg[i];
 std::vector<int> kvedges(kvals.size());
 {
  std::vector<int> cur(kvstart.begin(), kvstart.begin() + N);
  for(int e= 0; e < K; ++e)
   for(int j= koff[e], je= koff[e + 1]; j < je; ++j) kvedges[cur[kvals[j]]++]= e;
 }
 bounded_hitting_set_internal::KernelSolver solver;
 const std::size_t fixed= chosen.size();
 solver.init(N, std::move(koff), std::move(klen), std::move(kvals), std::move(kvstart), std::move(kvedges), std::move(kdeg), k, std::move(chosen));
 if(!solver.dfs(k)) return std::nullopt;
 std::vector<int> res= std::move(solver.chosen);
 for(std::size_t i= fixed; i < res.size(); ++i) res[i]= orig[res[i]];
 return res;
}
