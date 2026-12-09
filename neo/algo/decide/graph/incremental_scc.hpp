#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>
#include "neo/algo/decide/graph/strongly_connected_components.hpp"
#include "neo/base/core/graph/EdgeRange.hpp"
// 有向グラフに辺を 1 本ずつ足していくとき、辺ごとに「両端が初めて同じ強連結成分に入る時刻」を求める。
// 辺 i (0 始まり) は時刻 i に足され、返す列の i 番目がその辺の時刻になる。
// 時刻 j は辺 0..j を足した状態で、返す時刻は i 以上 m 未満、最後まで強連結にならなければ m。
// 自己ループの両端は同じ頂点なので、返す時刻は i。
// 方式はオフラインの分割統治。時刻の区間 (lo, hi] を真ん中の mid で切り、時刻 mid までの辺で強連結成分を求め、
// 頂点を成分に縮める。辺の両端が同じ成分で、その辺の時刻が mid 以下なら左の (lo, mid] に送る。
// 両端が違う成分なら、その辺の時刻は mid より後なので、両端を成分の代表に付け替えて右の (mid, hi] に送る。
// 時刻が mid より後の辺は mid では存在しないが、両端が同じ成分ならその辺の時刻は mid 以下なので左に送る。
// 区間が 1 つになったら、そこに残った辺の時刻はその値に決まる。
// 最初に時刻 m - 1 の強連結成分を 1 回求め、最後まで別の成分にいる辺を m にして、成分ごとに分けて解く。
// 各段の強連結成分の和は O((n + m) log m) で、隣接は strongly_connected_components が組む。
// 縮めたグラフで全部の頂点が別の成分で、時刻 mid 以下の自己ループの辺が無ければ、時刻 mid までの辺はどの 2 頂点も
// 強連結にしないので、どの辺の時刻も mid より後になる。そのときは振り分けをせず、右の区間 (mid, hi] に進む。
namespace incremental_scc_internal {
struct TimedEdge {
 int from, to, time;  // time は辺の番号 (足した時刻) で、そのまま返す列の番号になる
};
class Solver {
 std::vector<int>& res_;
 std::vector<int> map_, inv_;      // 縮めたグラフの頂点番号と、元の頂点との対応
 std::vector<int> label_, rep_;    // 成分の番号と、成分ごとの代表の頂点
 std::vector<std::array<int, 2>> graph_;  // 強連結成分分解に渡す、縮めたグラフの辺
 // 辺の両端を 0 以上に縮めて、縮めた頂点の数を返す。
 int compress(const TimedEdge* e, std::size_t cnt) {
  int size= 0;
  for(std::size_t i= 0; i < cnt; ++i) {
   const TimedEdge x= e[i];
   if(map_[x.from] < 0) map_[x.from]= size, inv_[size++]= x.from;
   if(map_[x.to] < 0) map_[x.to]= size, inv_[size++]= x.to;
  }
  return size;
 }
 void clear_map(int size) {
  for(int i= 0; i < size; ++i) map_[inv_[i]]= -1;
 }
 // e[0..cnt) の辺の時刻を、時刻の区間 (lo, hi] の中で決める。other は同じ大きさ以上の作業場所。
 void divide(TimedEdge* e, std::size_t cnt, TimedEdge* other, int lo, int hi) {
  while(cnt) {
   int first_future= -1, last= 0;
   for(std::size_t i= 0; i < cnt; ++i) {
    const int t= e[i].time;
    if(t > lo && (first_future < 0 || t < first_future)) first_future= t;
    if(t > last) last= t;
   }
   if(first_future < 0) return;  // ここへは来ない (どの辺の時刻も lo より後だから)
   if(first_future - 1 > lo) lo= first_future - 1;
   if(last < hi) hi= last;
   if(hi == lo + 1) {  // どの辺の時刻も hi に決まる
    for(std::size_t i= 0; i < cnt; ++i) res_[e[i].time]= hi;
    return;
   }
   const int mid= lo + (hi - lo) / 2;
   const int vertices= compress(e, cnt);
   graph_.clear();
   for(std::size_t i= 0; i < cnt; ++i)
    if(e[i].time <= mid) graph_.push_back({map_[e[i].from], map_[e[i].to]});
   StronglyConnectedComponents scc= strongly_connected_components(vertices, graph_);
   if(scc.count == vertices) {  // 縮めたグラフの自己ループが無ければ、全部そのまま右に送る (振り分けを飛ばす)
    bool loop= false;
    for(std::size_t i= 0; i < cnt && !loop; ++i)
     if(e[i].time <= mid && map_[e[i].from] == map_[e[i].to]) loop= true;
    if(!loop) {
     clear_map(vertices), lo= mid;
     continue;
    }
   }
   label_= std::move(scc.comp);
   rep_.resize(scc.count);
   for(int c= 0; c < scc.count; ++c) rep_[c]= -1;
   for(int v= 0; v < vertices; ++v)
    if(rep_[label_[v]] < 0) rep_[label_[v]]= v;  // 縮めたグラフの頂点番号で持つ
   // 左に送る辺は前から、右に送る辺は後ろから詰める。重ならない。
   std::size_t left= 0, right= cnt;
   for(std::size_t i= 0; i < cnt; ++i) {
    const TimedEdge x= e[i];
    const int a= label_[map_[x.from]], b= label_[map_[x.to]];
    if(x.time > mid) other[--right]= {inv_[rep_[a]], inv_[rep_[b]], x.time};
    else if(a == b) other[left++]= x;
    else other[--right]= {inv_[rep_[a]], inv_[rep_[b]], x.time};
   }
   clear_map(vertices);
   divide(other, left, e, lo, mid);
   TimedEdge* keep= e;
   e= other + right, other= keep;
   cnt-= right, lo= mid;
  }
 }
 public:
 Solver(int n, std::vector<int>& res): res_(res), map_(n, -1), inv_(n), label_(n), rep_(n) {}
 // 辺の時刻の区間 (lo, hi] を解く。other は同じ大きさ以上の作業場所。
 void run(TimedEdge* e, std::size_t cnt, TimedEdge* other, int lo, int hi) { divide(e, cnt, other, lo, hi); }
};
}
// es の辺 i は時刻 i に足される。返す列の i 番目は、辺 i の両端が同じ強連結成分に入る最初の時刻 j (i <= j < m) で、
// 最後まで入らなければ m。自己ループは i。
template <EdgeRange Es>
inline std::vector<int> incremental_scc_times(int n, const Es& es) {
 const std::size_t m= es.size();
 std::vector<int> res(m, int(m));
 std::vector<incremental_scc_internal::TimedEdge> all;
 std::vector<std::array<int, 2>> pairs;
 all.reserve(m), pairs.reserve(m);
 for(std::size_t i= 0; i < m; ++i) {
  const auto& [a, b]= es[i];
  if(a == b) res[i]= int(i);
  else all.push_back({int(a), int(b), int(i)}), pairs.push_back({int(a), int(b)});
 }
 if(all.empty()) return res;
 const std::size_t cnt= all.size();
 StronglyConnectedComponents scc= strongly_connected_components(n, pairs);
 std::vector<std::array<int, 2>>().swap(pairs);
 const int groups= scc.count;
 std::vector<int> start(groups + 1, 0), latest(groups, -1);
 for(std::size_t i= 0; i < cnt; ++i) {
  const incremental_scc_internal::TimedEdge& x= all[i];
  const int c= scc.comp[x.from];
  if(c != scc.comp[x.to]) continue;  // 最後まで別の成分
  ++start[c + 1], latest[c]= std::max(latest[c], x.time);
 }
 for(int c= 0; c < groups; ++c) start[c + 1]+= start[c];
 std::vector<incremental_scc_internal::TimedEdge> sorted(cnt);
 {
  std::vector<int> cur(start.begin(), start.end() - 1);
  for(std::size_t i= 0; i < cnt; ++i) {
   const incremental_scc_internal::TimedEdge& x= all[i];
   const int c= scc.comp[x.from];
   if(c == scc.comp[x.to]) sorted[cur[c]++]= x;
  }
 }
 std::vector<incremental_scc_internal::TimedEdge>().swap(all);
 std::vector<incremental_scc_internal::TimedEdge> scratch;
 incremental_scc_internal::Solver solver(n, res);
 for(int c= 0; c < groups; ++c) {
  const std::size_t size= std::size_t(start[c + 1] - start[c]);
  if(size == 0) continue;
  scratch.resize(size);
  solver.run(sorted.data() + start[c], size, scratch.data(), -1, latest[c]);
 }
 return res;
}
