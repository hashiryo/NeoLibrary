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
#include "neo/algo/optimize/flow/MinCostFlow.hpp"
#include "neo/algo/optimize/slope/PiecewiseLinearConvex.hpp"
// 直並列の網 (木幅 2 以下) の最小費用 b-flow を求める。頂点 v の収支 (出る量 - 入る量) を b_v に等しくする流れのうち、
// 費用の和が最小のものを探す。b の和は 0。辺は {from, to, 下限, 上限, 単位費用} で、流量は from から to へ下限以上上限以下、
// 費用は線形 (1 単位あたり cost)。流れが無ければ nullopt、木幅 3 以上でも nullopt。
//
// solve() のあと、費用の和 cost()、辺ごとの流量 flow(i)、相補性を満たすポテンシャル potential(v) を取り出せる (MinCostFlow と同じ形)。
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
//
// 流量とポテンシャルは、値の DP のあと縮約の列を逆にたどって決める。各ステップで、問いに要る子の関数をその部分木から
// 作り直す (小さい方の子だけを作り直すので、作り直す部分木は上へ行くたびに 2 倍以上になり、手間は O(m log^2 m) ほど)。
//   直列: 流量は同じ値で、傾き (劣微分の区間) を 2 つの子に分ける。両側とも無限になる端は、大きい方の子を作り直して問う。
//   並列: 2 つの子の argmin を同じ傾きで取り、流量をその共通部分で分ける。
// ポテンシャルは、決まった流量での各辺の関数の傾きから、辺の向きに沿って BFS で組む。
// 作り直す量の見積もりが大きい網 (鎖や木の形で、大きい方の子も作り直すことになるもの) では、ネットワーク単体法で求める。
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
 using Acc= piecewise_linear_convex_internal::Access<T>;
 using State= series_parallel_min_cost_flow_internal::State<T>;
public:
 struct Edge {
  int from, to;
  T lower, upper, cost;
 };
 SeriesParallelMinCostFlow(int n, std::vector<T> b, std::vector<Edge> edges): n_(n), b_(std::move(b)), e_(std::move(edges)) {}
 // 最小費用。流れが無ければ nullopt。解けたら cost()、flow(i)、potential(v) を引ける。
 std::optional<D> solve() const {
  const int m= (int)e_.size();
  solved_= false, flow_.clear(), pot_.clear(), cost_= 0;
  if((int)b_.size() != n_) return std::nullopt;
  std::vector<std::array<int, 2>> es(m);
  for(int i= 0; i < m; ++i) {
   const Edge& x= e_[i];
   if(x.from < 0 || x.from >= n_ || x.to < 0 || x.to >= n_ || x.lower > x.upper) return std::nullopt;
   es[i]= {x.from, x.to};
  }
  const auto red= series_parallel_reduction(n_, es);
  if(!red) return std::nullopt;
  // 分配は、各ステップで要る子の関数を部分木から作り直す。作り直す節の数の見積もりが大きいときは、
  // ネットワーク単体法で流量とポテンシャルを求める (値もそちらで出す)。
  {
   int lvsz= m;
   for(const auto& st: red->steps)
    if(st.out >= 0) lvsz= std::max(lvsz, st.out + 1);
   std::vector<int> lv(lvsz, 1);
   long long work= 0;
   for(const auto& st: red->steps)
    if(st.kind == 0) work+= lv[st.e[0]];
    else if(st.kind == 1) work+= std::min(lv[st.e[0]], lv[st.e[1]]), lv[st.out]= lv[st.e[0]] + lv[st.e[1]];
    else work+= (long long)lv[st.e[0]] + lv[st.e[1]], lv[st.out]= lv[st.e[0]] + lv[st.e[1]];
   if(work > 16LL * m) {
    MinCostFlow<T, T, true> mcf(n_);
    for(int v= 0; v < n_; ++v) mcf.add_supply(v, b_[v]);
    for(const Edge& x: e_) mcf.add_edge(x.from, x.to, x.lower, x.upper, x.cost);
    if(!mcf.solve()) return std::nullopt;
    D sum= 0;
    flow_.resize(m), pot_.resize(n_);
    for(int i= 0; i < m; ++i) flow_[i]= mcf.get_edge(i).flow, sum+= D(flow_[i]) * D(e_[i].cost);
    const auto p= mcf.potential();
    for(int v= 0; v < n_; ++v) pot_[v]= p[v];
    solved_= true, cost_= sum;
    return sum;
   }
  }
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
  if(!distribute(*red, cur, dir, ep, total, m)) return std::nullopt;
  solved_= true, cost_= ans;
  return ans;
 }
 // 直前の solve() の結果。解けていなければ 0。
 D cost() const { return cost_; }
 T flow(int i) const {
  assert(solved_ && 0 <= i && i < (int)flow_.size());
  return flow_[i];
 }
 T potential(int v) const {
  assert(solved_ && 0 <= v && v < (int)pot_.size());
  return pot_[v];
 }
private:
 // 縮約の列を逆にたどって流量を決め、葉の傾きからポテンシャルを組む。
 bool distribute(const SeriesParallelReduction& red, const std::vector<State>& cur, const std::vector<char>& dir, const std::vector<std::array<int, 2>>& ep, int total, int m) const {
  const int S= (int)red.steps.size();
  // peel は外す流量、series は子 B のずれ sh。producer は辺を作ったステップ、leaves は部分木の元の辺の数。
  std::vector<T> step_val(S, 0);
  std::vector<int> producer(total, -1), leaves(total, 0);
  for(int i= 0; i < m; ++i) leaves[i]= 1;
  {
   std::vector<T> bb= b_;
   for(int k= 0; k < S; ++k) {
    const auto& st= red.steps[k];
    if(st.kind == 0) {
     const State& s= cur[st.e[0]];
     step_val[k]= s.from == st.v ? bb[st.v] : -bb[st.v] - s.off;
     const int u= s.from == st.v ? s.to : s.from;
     bb[u]+= bb[st.v] + s.off, bb[st.v]= 0;
    } else {
     producer[st.out]= k, leaves[st.out]= leaves[st.e[0]] + leaves[st.e[1]];
     if(st.kind == 1) {
      const bool fwd= ep[st.out][dir[st.out]] == ep[st.out][0];
      step_val[k]= cur[fwd ? st.e[0] : st.e[1]].off + bb[st.v], bb[st.v]= 0;
     }
    }
   }
  }
  // 部分木の関数を作り直す。定義域は切らず、親から子をほどける形 (ramp の和) にする。
  auto build= [&](int e0) -> PLC {
   std::vector<std::pair<int, bool>> st;
   std::vector<PLC> vals;
   st.push_back({e0, false});
   while(!st.empty()) {
    const auto [e, expanded]= st.back();
    st.pop_back();
    const State& s= cur[e];
    if(s.leaf >= 0) {
     PLC f;
     if(dir[e] == 0) f.add_linear(e_[s.leaf].cost);
     else f.add_linear(-e_[s.leaf].cost);
     f.add_inf(false, s.lo), f.add_inf(true, s.hi);
     vals.push_back(std::move(f));
     continue;
    }
    const auto& stp= red.steps[producer[e]];
    if(!expanded) {
     st.push_back({e, true}), st.push_back({stp.e[1], false}), st.push_back({stp.e[0], false});
     continue;
    }
    PLC f1= std::move(vals.back());
    vals.pop_back();
    PLC f0= std::move(vals.back());
    vals.pop_back();
    if(stp.kind == 1) {
     const bool fwd= ep[stp.out][dir[stp.out]] == ep[stp.out][0];
     const int eA= fwd ? stp.e[0] : stp.e[1], eB= fwd ? stp.e[1] : stp.e[0];
     PLC fa= eA == stp.e[0] ? std::move(f0) : std::move(f1);
     PLC fb= eB == stp.e[0] ? std::move(f0) : std::move(f1);
     fb.shift(-step_val[producer[e]]), fa+= std::move(fb);
     vals.push_back(std::move(fa));
    } else {
     f0.add_inf(false, cur[stp.e[0]].lo), f0.add_inf(true, cur[stp.e[0]].hi);
     f1.add_inf(false, cur[stp.e[1]].lo), f1.add_inf(true, cur[stp.e[1]].hi);
     f0.inf_convolve(std::move(f1)), vals.push_back(std::move(f0));
    }
   }
   return std::move(vals.back());
  };
  std::vector<T> lflow(m, 0), lslope(m, 0);
  std::vector<char> seen(m, 0);
  // 劣微分の区間。定義域の端では片側が無限になるので、無限を旗で持つ。
  struct Iv {
   T lo= 0, hi= 0;
   bool lin= false, hin= false;
   bool has_lo() const { return !lin; }
   bool has_hi() const { return !hin; }
  };
  // 辺 e の関数 f の、流量 x での劣微分の区間 (作り直した関数は定義域で正しい)。
  auto exact_iv= [&](PLC& f, int e, T x) {
   const auto [l, r]= Acc::slope_range(f, x);
   Iv v;
   v.lo= l, v.hi= r, v.lin= x == cur[e].lo, v.hin= x == cur[e].hi;
   return v;
  };
  struct Frame {
   int e;
   T x, lam;
   Iv iv;
  };
  std::vector<Frame> work;
  // 葉まで降りる。各ステップで、要る子の関数を部分木から作り直して問いを立てる。
  auto descend= [&](int e0, T x0, T lam0, Iv iv0) {
   work.push_back({e0, x0, lam0, iv0});
   while(!work.empty()) {
    const Frame fr= work.back();
    work.pop_back();
    const State& s= cur[fr.e];
    if(s.leaf >= 0) {
     lflow[s.leaf]= dir[fr.e] == 0 ? fr.x : -fr.x, lslope[s.leaf]= fr.lam, seen[s.leaf]= 1;
     continue;
    }
    const auto& stp= red.steps[producer[fr.e]];
    if(stp.kind == 1) {  // 直列: 流量は同じで、傾きを 2 つの子に分ける
     const Iv piv= fr.iv;
     const T piv_lam= fr.lam;
     const bool fwd= ep[stp.out][dir[stp.out]] == ep[stp.out][0];
     const int eA= fwd ? stp.e[0] : stp.e[1], eB= fwd ? stp.e[1] : stp.e[0];
     const T sh= step_val[producer[fr.e]], xA= fr.x, xB= T(fr.x + sh);
     const bool smallB= leaves[eB] <= leaves[eA];
     const int es= smallB ? eB : eA, el= smallB ? eA : eB;
     const T xs= smallB ? xB : xA, xl= smallB ? xA : xB;
     PLC fs= build(es);
     const Iv ivs= exact_iv(fs, es, xs);
     // 大きい方の子の区間は、親と小さい方の区間から決まる ([P_e - P_s, Q_e - Q_s])。
     // 端が無限になる側は、大きい方の子の流量がその側の定義域の端にあるかで決まる。
     Iv ivl;
     ivl.lin= xl == cur[el].lo, ivl.hin= xl == cur[el].hi;
     const bool bad_lo= !ivl.lin && piv.lin && ivs.lin, bad_hi= !ivl.hin && piv.hin && ivs.hin;
     if(bad_lo || bad_hi) {
      // 引いても決まらない端がある。大きい方の関数を作り直して問う。
      PLC fl2= build(el);
      ivl= exact_iv(fl2, el, xl);
     } else {
      ivl.lo= T(piv.lo - ivs.lo), ivl.hi= T(piv.hi - ivs.hi);
     }
     // 傾きの分け方。小さい方の傾きを、両方の区間に入る範囲で選ぶ。
     bool has_lb= false, has_ub= false;
     T lb= 0, ub= 0;
     if(ivs.has_lo()) lb= ivs.lo, has_lb= true;
     if(ivl.has_hi()) {
      const T v= T(piv_lam - ivl.hi);
      if(!has_lb || v > lb) lb= v, has_lb= true;
     }
     if(ivs.has_hi()) ub= ivs.hi, has_ub= true;
     if(ivl.has_lo()) {
      const T v= T(piv_lam - ivl.lo);
      if(!has_ub || v < ub) ub= v, has_ub= true;
     }
     assert(!has_lb || !has_ub || lb <= ub);
     const T lams= has_lb ? lb : (has_ub ? ub : T(0)), laml= T(piv_lam - lams);
     work.push_back({es, xs, lams, ivs});
     work.push_back({el, xl, laml, ivl});
    } else {  // 並列: 2 つの子の argmin をそれぞれ出して、流量を共通の傾きの所で分ける
     const int e0= stp.e[0], e1= stp.e[1];
     PLC f0= build(e0), f1= build(e1);
     const auto [a0, a1]= Acc::argmin_at(f0, fr.lam, cur[e0].lo, cur[e0].hi);
     const auto [b0, b1]= Acc::argmin_at(f1, fr.lam, cur[e1].lo, cur[e1].hi);
     const T lb= std::max(a0, T(fr.x - b1)), ub= std::min(a1, T(fr.x - b0));
     assert(lb <= ub);
     (void)ub;
     const T x0= lb, x1= T(fr.x - x0);
     const Iv iv0= exact_iv(f0, e0, x0), iv1= exact_iv(f1, e1, x1);
     work.push_back({e0, x0, fr.lam, iv0});
     work.push_back({e1, x1, fr.lam, iv1});
    }
   }
  };
  // peel のステップを逆順にたどり、そこから伸びる部分木の流量を決める。
  for(int k= S - 1; k >= 0; --k) {
   const auto& st= red.steps[k];
   if(st.kind != 0) continue;
   const int e= st.e[0];
   const T x= step_val[k];
   PLC f= build(e);
   const Iv iv= exact_iv(f, e, x);
   const T lam= iv.has_lo() ? iv.lo : (iv.has_hi() ? iv.hi : T(0));
   descend(e, x, lam, iv);
  }
  for(int i= 0; i < m; ++i)
   if(e_[i].from != e_[i].to && !seen[i]) return false;
  // 自己ループは費用の符号で隅まで流す。ポテンシャルは、葉の傾きを元の辺の向きに直して BFS で組む。
  for(int i= 0; i < m; ++i)
   if(e_[i].from == e_[i].to) lflow[i]= e_[i].cost >= 0 ? e_[i].lower : e_[i].upper;
  std::vector<T> pot(n_, 0);
  {
   std::vector<int> head(n_, -1), nxt, to;
   std::vector<T> dlt;
   nxt.reserve(2 * std::size_t(m)), to.reserve(2 * std::size_t(m)), dlt.reserve(2 * std::size_t(m));
   auto add= [&](int a, int b, T d) {
    to.push_back(b), dlt.push_back(d), nxt.push_back(head[a]), head[a]= (int)to.size() - 1;
   };
   for(int i= 0; i < m; ++i) {
    const Edge& x= e_[i];
    if(x.from == x.to) continue;
    const int a= dir[i] == 0 ? x.from : x.to, b= dir[i] == 0 ? x.to : x.from;
    add(a, b, lslope[i]), add(b, a, T(-lslope[i]));
   }
   std::vector<char> vis(n_, 0);
   std::vector<int> stk;
   for(int r= 0; r < n_; ++r) {
    if(vis[r]) continue;
    vis[r]= 1, stk.push_back(r);
    while(!stk.empty()) {
     const int v= stk.back();
     stk.pop_back();
     for(int e= head[v]; e >= 0; e= nxt[e]) {
      const int w= to[e];
      if(vis[w]) continue;
      vis[w]= 1, pot[w]= T(pot[v] + dlt[e]), stk.push_back(w);
     }
    }
   }
  }

  flow_= std::move(lflow), pot_= std::move(pot);
  return true;
 }
 int n_;
 std::vector<T> b_;
 std::vector<Edge> e_;
 mutable bool solved_= false;
 mutable D cost_= 0;
 mutable std::vector<T> flow_, pot_;
};
