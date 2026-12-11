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
// 直並列の網 (木幅 2 以下) の最小費用 b-flow の値を求める。頂点 v の収支 (出る量 - 入る量) を b_v に
// 等しくする流れのうち、費用の和が最小のものを探す。b の和は 0。辺は {from, to, 下限, 上限, 単位費用} で、
// 流量は from から to へ下限以上上限以下、費用は線形 (1 単位あたり cost)。
// 流れが無ければ nullopt、木幅 3 以上でも nullopt。値だけを返し、流量とポテンシャルは返さない。
//
// 直並列の縮約の順に、辺ごとの費用関数 (流量 x に対する最小費用) を PiecewiseLinearConvex で合成する。
// 縮約の途中の辺は、from へ入る流量 x の関数 F と、内側に消した頂点の b の和 off を持つ
// (to から出る流量は x + off)。
//   次数 1 の頂点: 流れが b_v で決まるので、関数の値を足して頂点を外し、b_v + off を隣の b に移す。
//   直列: 合流する頂点 v について、F(x) = F0(x) + F1(x + off0 + b_v) を和で作る (逆向きも同様)。
//   並列: 2 本の辺の関数を inf-convolution で畳む (流量を分け合う)。
// 各辺は向きごとの 2 本の関数を持ち、向きをそろえるために作り直さない。和は小さい方を大きい方へ、
// inf-convolution は小さい方の区間をたどるので、辺の数 m に対して O(m log^2 m) の見込み。
template <class T= long long> class SeriesParallelMinCostFlow {
 using D= std::conditional_t<std::is_integral_v<T>, std::conditional_t<(sizeof(T) < 8), long long, __int128_t>, long double>;
 using PLC= PiecewiseLinearConvex<T>;
public:
 struct Edge {
  int from, to;
  T lower, upper, cost;
 };
 SeriesParallelMinCostFlow(int n, std::vector<T> b, std::vector<Edge> edges): n_(n), b_(std::move(b)), e_(std::move(edges)) {}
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
  std::vector<State> cur(total);
  for(int i= 0; i < m; ++i)
   cur[i].from= e_[i].from, cur[i].to= e_[i].to, cur[i].lo= e_[i].lower, cur[i].hi= e_[i].upper, cur[i].leaf= i;
  std::vector<char> removed(n_, 0);
  std::vector<T> b= b_;
  D ans= 0;
  // 自己ループは収支に効かないので、費用の最小を足して落とす (縮約も無視する)。
  for(int i= 0; i < m; ++i)
   if(e_[i].from == e_[i].to) ans+= e_[i].cost >= 0 ? D(e_[i].lower) * e_[i].cost : D(e_[i].upper) * e_[i].cost;
  auto materialize= [&](State& s) {
   if(s.built) return;
   s.built= true;
   if(s.leaf < 0) return;
   const Edge& x= e_[s.leaf];
   s.f.add_linear(x.cost), s.f.add_inf(false, x.lower), s.f.add_inf(true, x.upper);
   s.r.add_linear(-x.cost), s.r.add_inf(false, -x.upper), s.r.add_inf(true, -x.lower);
  };
  auto other= [&](int e, int v) { return cur[e].from == v ? cur[e].to : cur[e].from; };
  // 辺 e の、向き p -> q の流量に対する関数の定義域 [lo, hi]。same は p -> q が辺の向きと同じか。
  // 逆向きの流量 y は、元の向きの流量 x と y = -x - off の関係にある。
  auto dom_lo= [&](const State& s, bool same) { return same ? s.lo : -s.hi - s.off; };
  auto dom_hi= [&](const State& s, bool same) { return same ? s.hi : -s.lo - s.off; };
  for(const auto& st: red->steps) {
   if(st.kind == 0) {  // 次数 1 の頂点 v を外す
    const int v= st.v, e= st.e[0];
    State& s= cur[e];
    materialize(s);
    const T x= s.from == v ? b[v] : -b[v] - s.off;
    const auto val= s.f(x);
    if(!val) return std::nullopt;
    ans+= *val;
    const int u= s.from == v ? s.to : s.from;
    b[u]+= b[v] + s.off, b[v]= 0, removed[v]= 1;
   } else if(st.kind == 1) {  // 次数 2 の頂点 v を消し、2 本の辺を 1 本にする
    const int v= st.v, e0= st.e[0], e1= st.e[1], out= st.out;
    const int a= other(e0, v), c= other(e1, v);
    State& s0= cur[e0];
    State& s1= cur[e1];
    materialize(s0), materialize(s1);
    // out の向きは a -> c。a -> v と v -> c の向きの関数を、向きに合わせて取り出す。
    PLC f0, g0, f1, g1;
    if(s0.from == a) f0= std::move(s0.f), g0= std::move(s0.r);
    else f0= std::move(s0.r), g0= std::move(s0.f);
    if(s1.from == v) f1= std::move(s1.f), g1= std::move(s1.r);
    else f1= std::move(s1.r), g1= std::move(s1.f);
    // 直列の関数: F(x) = f0(x) + f1(x + b_v)。逆向きは G(y) = g1(y) + g0(y + b_v)。
    const T sh0= s0.off + b[v], sh1= s1.off + b[v];
    const T lo0= dom_lo(s0, s0.from == a), hi0= dom_hi(s0, s0.from == a);
    const T lo1= dom_lo(s1, s1.from == v), hi1= dom_hi(s1, s1.from == v);
    const T flo= std::max(lo0, lo1 - sh0), fhi= std::min(hi0, hi1 - sh0);
    const T lo0r= dom_lo(s0, s0.from == v), hi0r= dom_hi(s0, s0.from == v);
    const T lo1r= dom_lo(s1, s1.from == c), hi1r= dom_hi(s1, s1.from == c);
    const T rlo= std::max(lo1r, lo0r - sh1), rhi= std::min(hi1r, hi0r - sh1);
    if(flo > fhi || rlo > rhi) return std::nullopt;
    f1.shift(-sh0), f0+= std::move(f1);
    g0.shift(-sh1), g1+= std::move(g0);
    State& so= cur[out];
    so.from= a, so.to= c, so.lo= flo, so.hi= fhi, so.off= s0.off + s1.off + b[v], so.leaf= -1, so.built= true;
    so.f= std::move(f0), so.r= std::move(g1);
    b[v]= 0, removed[v]= 1;
   } else {  // 同じ 2 頂点の 2 本の辺を 1 本にまとめる
    const int e0= st.e[0], e1= st.e[1], out= st.out;
    State& s0= cur[e0];
    State& s1= cur[e1];
    materialize(s0), materialize(s1);
    const bool same= s1.from == s0.from;
    PLC f1, r1;
    if(same) f1= std::move(s1.f), r1= std::move(s1.r);
    else f1= std::move(s1.r), r1= std::move(s1.f);
    const T lo1= dom_lo(s1, same), hi1= dom_hi(s1, same);
    s0.f.inf_convolve(std::move(f1)), s0.r.inf_convolve(std::move(r1));
    s0.lo+= lo1, s0.hi+= hi1;
    State& so= cur[out];
    so.from= s0.from, so.to= s0.to, so.lo= s0.lo, so.hi= s0.hi, so.off= s0.off + s1.off, so.leaf= -1, so.built= true;
    so.f= std::move(s0.f), so.r= std::move(s0.r);
   }
  }
  for(int v= 0; v < n_; ++v)
   if(!removed[v] && b[v] != 0) return std::nullopt;
  return ans;
 }
private:
 struct State {
  int from= 0, to= 0, leaf= -1;
  T lo= 0, hi= 0, off= 0;  // off: 内側の頂点の b の和 (向きによらない)
  PLC f, r;  // f: from -> to の流量の費用、r: to -> from の流量の費用
  bool built= false;
 };
 int n_;
 std::vector<T> b_;
 std::vector<Edge> e_;
};
