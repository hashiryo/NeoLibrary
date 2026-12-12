#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/algo/decide/graph/series_parallel.hpp"
#include "neo/algo/optimize/slope/PiecewiseLinearConvex.hpp"
// 直並列の網 (木幅 2 以下) の最小費用 b-flow の値を求める。
// 頂点 v の収支 (出る量 - 入る量) を b_v に等しくする流れのうち、費用の和が最小のものを探す。b の和は 0。
// 辺は {from, to, 下限, 上限, 単位費用} で、流量は from から to へ下限以上上限以下、費用は線形 (1 単位あたり cost)。
// 流れが無ければ nullopt、木幅 3 以上でも nullopt。値だけを返し、流量とポテンシャルは返さない。
//
// 直並列の縮約の順に、辺ごとの費用関数 (流量 x に対する最小費用) を PiecewiseLinearConvex で合成する。
// 縮約の途中の辺は、from へ入る流量 x の関数 F と、内側に消した頂点の b の和 off を持つ (to から出る流量は x + off)。
//   次数 1 の頂点: 流れが b_v で決まるので、関数の値を足して頂点を外し、b_v + off を隣の b に移す。
//   直列: 合流する頂点 v について、F(x) = F0(x) + F1(x + off0 + b_v) を和で作る。
//   並列: 2 本の辺の関数を inf-convolution で畳む (流量を分け合う)。
// 辺の関数は 1 本だけ、その辺が消費される向きで持つ。向きは縮約の列から先に決めるので、逆向きの関数は要らない。
// 途中の辺の関数は、作った所から使う所まで持ち、使ったら捨てる (消費した子の関数は親に移る)。
// 状態は頂点番号と定義域と off だけを持ち、関数は別の置き場に置く。
// 和は小さい方を大きい方へ、inf-convolution は小さい方の区間をたどるので、辺の数 m に対して O(m log^2 m) の見込み。
namespace series_parallel_min_cost_flow_internal {
// 縮約の途中の辺の状態。leaf は元の辺の番号で、縮約が作った辺は -1。fn は関数の置き場の枠。
// lo, hi は from -> to の流量の定義域、off は内側に消した頂点の b の和。
template <class T> struct State {
 int from= 0, to= 0, leaf= -1, fn= -1;
 T lo= 0, hi= 0, off= 0;
};
}  // namespace series_parallel_min_cost_flow_internal
template <class T= long long> class SeriesParallelMinCostFlow {
 using D= std::conditional_t<std::is_integral_v<T>, std::conditional_t<(sizeof(T) < 8), long long, __int128_t>, long double>;
 using PLC= PiecewiseLinearConvex<T>;
 using State= series_parallel_min_cost_flow_internal::State<T>;
public:
 struct Edge {
  int from, to;
  T lower, upper, cost;
 };
 SeriesParallelMinCostFlow(int n, std::vector<T> b, std::vector<Edge> edges): n_(n), b_(std::move(b)), e_(std::move(edges)) {}
 // 最小費用。流れが無ければ nullopt
 std::optional<D> solve() const {
  const int m= (int)e_.size();
  if((int)b_.size() != n_) return std::nullopt;
  std::vector<std::array<int, 2>> es(m);
  for(int i= 0; i < m; ++i) {
   const Edge& x= e_[i];
   if(x.from < 0 || x.from >= n_ || x.to < 0 || x.to >= n_ || x.lower > x.upper) return std::nullopt;
   es[i]= {x.from, x.to};
  }
  const auto red= series_parallel_reduction(n_, es);
  if(!red) return std::nullopt;
  int total= m;
  for(const auto& st: red->steps)
   if(st.out >= 0) total= std::max(total, st.out + 1);
  // 各辺の端点。out は series なら残る 2 頂点、parallel なら e0 と同じ。
  std::vector<std::array<int, 2>> ep(total);
  for(int i= 0; i < m; ++i) ep[i]= {e_[i].from, e_[i].to};
  for(const auto& st: red->steps) {
   if(st.kind == 1) {
    const int v= st.v, e0= st.e[0], e1= st.e[1];
    ep[st.out]= {ep[e0][0] == v ? ep[e0][1] : ep[e0][0], ep[e1][0] == v ? ep[e1][1] : ep[e1][0]};
   } else if(st.kind == 2) ep[st.out]= ep[st.e[0]];
  }
  // 辺が消費される向き。0 は ep[0] -> ep[1]、1 はその逆。消費する側から逆順に決める。
  std::vector<char> dir(total, 0);
  for(int k= (int)red->steps.size() - 1; k >= 0; --k) {
   const auto& st= red->steps[k];
   if(st.kind == 0) continue;
   const int of= ep[st.out][dir[st.out]];
   const bool fwd= of == ep[st.out][0];
   for(int j= 0; j < 2; ++j) {
    const int e= st.e[j];
    const int need= st.kind == 1 ? (j == (fwd ? 0 : 1) ? of : st.v) : of;
    dir[e]= ep[e][0] == need ? 0 : 1;
   }
  }
  std::vector<State> cur(total);
  for(int i= 0; i < m; ++i) {
   cur[i].leaf= i, cur[i].from= ep[i][dir[i]], cur[i].to= ep[i][1 - dir[i]];
   cur[i].lo= dir[i] == 0 ? e_[i].lower : -e_[i].upper, cur[i].hi= dir[i] == 0 ? e_[i].upper : -e_[i].lower;
  }
  std::vector<PLC> pool;
  std::vector<int> free_ids;
  auto take= [&](int e) -> PLC {
   State& s= cur[e];
   if(s.leaf >= 0) {
    PLC f;
    const Edge& x= e_[s.leaf];
    if(dir[e] == 0) f.add_linear(x.cost), f.add_inf(false, x.lower), f.add_inf(true, x.upper);
    else f.add_linear(-x.cost), f.add_inf(false, -x.upper), f.add_inf(true, -x.lower);
    return f;
   }
   PLC f= std::move(pool[s.fn]);
   free_ids.push_back(s.fn), s.fn= -1;
   return f;
  };
  auto put= [&](PLC f) -> int {
   if(!free_ids.empty()) {
    const int id= free_ids.back();
    free_ids.pop_back(), pool[id]= std::move(f);
    return id;
   }
   pool.push_back(std::move(f));
   return (int)pool.size() - 1;
  };
  std::vector<char> removed(n_, 0);
  std::vector<T> b= b_;
  D ans= 0;
  // 自己ループは収支に効かないので、費用の最小を足して落とす (縮約も無視する)。
  for(int i= 0; i < m; ++i)
   if(e_[i].from == e_[i].to) ans+= e_[i].cost >= 0 ? D(e_[i].lower) * e_[i].cost : D(e_[i].upper) * e_[i].cost;
  for(const auto& st: red->steps) {
   if(st.kind == 0) {  // 次数 1 の頂点 v を外す
    const int v= st.v, e= st.e[0];
    const State& s= cur[e];
    PLC f= take(e);
    const T x= s.from == v ? b[v] : -b[v] - s.off;
    const auto val= f(x);
    if(!val) return std::nullopt;
    ans+= *val;
    const int u= s.from == v ? s.to : s.from;
    b[u]+= b[v] + s.off, b[v]= 0, removed[v]= 1;
   } else if(st.kind == 1) {  // 次数 2 の頂点 v を消し、2 本の辺を 1 本にする
    const int v= st.v, out= st.out;
    const int of= ep[out][dir[out]];
    const bool fwd= of == ep[out][0];
    const int eA= fwd ? st.e[0] : st.e[1], eB= fwd ? st.e[1] : st.e[0];
    const State& sA= cur[eA];
    const State& sB= cur[eB];
    const T sh= sA.off + b[v], flo= std::max(sA.lo, sB.lo - sh), fhi= std::min(sA.hi, sB.hi - sh);
    if(flo > fhi) return std::nullopt;
    PLC fA= take(eA), fB= take(eB);
    fB.shift(-sh), fA+= std::move(fB);
    State& so= cur[out];
    so.from= of, so.to= ep[out][1 - dir[out]], so.lo= flo, so.hi= fhi, so.off= sA.off + sB.off + b[v], so.leaf= -1, so.fn= put(std::move(fA));
    b[v]= 0, removed[v]= 1;
   } else {  // 同じ 2 頂点の 2 本の辺を 1 本にまとめる
    const int out= st.out, e0= st.e[0], e1= st.e[1];
    const State& s0= cur[e0];
    const State& s1= cur[e1];
    PLC f0= take(e0), f1= take(e1);
    f0.inf_convolve(std::move(f1));
    State& so= cur[out];
    so.from= ep[out][dir[out]], so.to= ep[out][1 - dir[out]], so.lo= s0.lo + s1.lo, so.hi= s0.hi + s1.hi, so.off= s0.off + s1.off, so.leaf= -1, so.fn= put(std::move(f0));
   }
  }
  for(int v= 0; v < n_; ++v)
   if(!removed[v] && b[v] != 0) return std::nullopt;
  return ans;
 }
private:
 int n_;
 std::vector<T> b_;
 std::vector<Edge> e_;
};
