#pragma once
#include <algorithm>
#include <cassert>
#include <concepts>
#include <type_traits>
#include <vector>
// 時間の上のセグ木 (offline の削除)。寿命つきの要素を時刻のセグ木の節に載せ、DFS で節に入るときに足し、出るときに
// 戻すことで、消せない構造 (足すことだけができる構造) で、要素の消える時刻つきの問いに答える。構造は、積んだ履歴の
// 数 (time) と、time() が t だったときの状態に戻す (rollback) だけを持てばよく、足す操作は入口にラムダで渡す。
//   template <class X> struct Timed    { int begin, end; X x; };  // [begin, end) の間だけ生きている要素
//   template <class X> struct TimedAsk { int time; X x; };        // 時刻 time の問い
//   auto ans = offline_lifetimes(n_time, s, add, items, asks, answer);
// add(s, x) で要素 x を足し、answer(s, ask.x) を時刻 ask.time で呼び、答えを asks の順に返す。
// 時刻の軸は、問いの時刻だけを残して詰める。問いの無い時刻に足しても、どの答えも変わらない。
// 要素の寿命 [begin, end) は、問いを時刻の順に並べた列の [lower_bound(begin), lower_bound(end)) になるので、
// 要素は問いの番号のセグ木に載せる。葉が問いの数になり、要素の無い部分木は丸ごと答えを書いて降りない。
// 計算量は、add と rollback が要素 1 個につき O(log Q) 回で、全体で O(N log Q) 回と、答える呼び出しが Q 回。
template <class X>
struct Timed {
 int begin, end;
 X x;
};
template <class X>
struct TimedAsk {
 int time;
 X x;
};
// 積んだ履歴の数 (time) と、time() が t だったときの状態に戻す (rollback) を持つ。足す操作 (add) は含めないので、
// 構造は要素の型を知らずに済む。
template <class S>
concept Rollbackable= requires(S& s, int t) {
 { s.time() } -> std::convertible_to<int>;
 s.rollback(t);
};
// 時刻 [0, n_time) の上で、寿命つきの要素を足して戻しながら問いに答える。答えは answer が作り、asks の順に返る。
template <class S, class Add, class X, class Ask, class Answer>
auto offline_lifetimes(int n_time, S& s, const Add& add, const std::vector<Timed<X>>& items, const std::vector<TimedAsk<Ask>>& asks, const Answer& answer) {
 static_assert(Rollbackable<S>);
 using A= std::invoke_result_t<const Answer&, S&, const Ask&>;
 std::vector<A> ans(asks.size());
 if(asks.empty()) return ans;
 const int m= (int)asks.size();
 // 問いを時刻の順に並べ、時刻の軸を問いの番号 (0..m-1) に詰める。
 std::vector<int> ord(m);
 for(int i= 0; i < m; ++i) ord[i]= i;
 std::sort(ord.begin(), ord.end(), [&](int a, int b) { return asks[a].time < asks[b].time; });
 // 時刻が t 以上の最初の問いの番号を引く。時刻の範囲が要素と問いに比べて小さければ、表を 1 回作って引く。
 // 範囲が大きければ (時刻がとびとびなど)、二分探索にする。
 std::vector<int> first_ge;
 if((long long)n_time <= 4LL * ((long long)m + (long long)items.size())) {
  first_ge.assign(n_time + 1, 0);
  int i= m;
  for(int t= n_time; t-- > 0;) {
   while(i > 0 && asks[ord[i - 1]].time == t) --i;
   first_ge[t]= i;
  }
  first_ge[n_time]= m;
 }
 auto first_ge_of= [&](int t) -> int {
  if(!first_ge.empty()) return first_ge[t];
  return (int)(std::lower_bound(ord.begin(), ord.end(), t, [&](int id, int v) { return asks[id].time < v; }) - ord.begin());
 };
 // 要素の寿命を問いの番号の区間 [ib, ie) に直す。どの問いの時刻にも生きていない要素は落とす。
 std::vector<int> alive;
 std::vector<int> ib(items.size()), ie(items.size());
 alive.reserve(items.size());
 for(int i= 0; i < (int)items.size(); ++i) {
  assert(0 <= items[i].begin && items[i].begin <= items[i].end && items[i].end <= n_time);
  ib[i]= first_ge_of(items[i].begin);
  ie[i]= first_ge_of(items[i].end);
  if(ib[i] < ie[i]) alive.push_back(i);
 }
 int size= 1;
 while(size < m) size<<= 1;
 const int nodes= 2 * size;
 // 各要素を、覆う節 (高々 2 log2(size) 個) に 1 個ずつ配る。まず節ごとの数を数え、前詰めの位置を出す。
 std::vector<int> cnt(nodes, 0);
 for(int id: alive) {
  int l= ib[id] + size, r= ie[id] + size;
  while(l < r) {
   if(l & 1) ++cnt[l++];
   if(r & 1) ++cnt[--r];
   l>>= 1, r>>= 1;
  }
 }
 // 部分木の要素数 (0 なら、その部分木の問いは今の状態のまま答えられる)。
 std::vector<int> sub= cnt;
 for(int v= size - 1; v >= 1; --v) sub[v]+= sub[2 * v] + sub[2 * v + 1];
 // 節 v の要素は bucket[start[v]] から bucket[start[v + 1]] の手前まで。
 std::vector<int> start(nodes + 1, 0);
 for(int v= 0; v < nodes; ++v) start[v + 1]= start[v] + cnt[v];
 std::vector<int> bucket(start[nodes]);
 {
  std::vector<int> cur(start.begin(), start.end() - 1);
  for(int id: alive) {
   int l= ib[id] + size, r= ie[id] + size;
   while(l < r) {
    if(l & 1) bucket[cur[l]++]= id, ++l;
    if(r & 1) bucket[cur[--r]++]= id;
    l>>= 1, r>>= 1;
   }
  }
 }
 // DFS。節に入るときに time() を取り、出るときに rollback(t) で節に入る前まで戻す。
 auto dfs= [&](auto&& self, int v, int lo, int hi) -> void {
  if(lo >= m) return;
  if(sub[v] == 0) {
   for(int i= lo; i < hi && i < m; ++i) ans[ord[i]]= answer(s, asks[ord[i]].x);
   return;
  }
  const int t= s.time();
  for(int k= start[v]; k < start[v + 1]; ++k) add(s, items[bucket[k]].x);
  if(v >= size) {
   if(lo < m) ans[ord[lo]]= answer(s, asks[ord[lo]].x);
  } else {
   const int mid= (lo + hi) >> 1;
   self(self, 2 * v, lo, mid);
   self(self, 2 * v + 1, mid, hi);
  }
  s.rollback(t);
 };
 dfs(dfs, 1, 0, size);
 return ans;
}
