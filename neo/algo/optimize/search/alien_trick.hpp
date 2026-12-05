#pragma once
#include <cassert>
#include <utility>
// ちょうど x 個を選ぶ制約つきの最小化を、個数の罰金 λ つきの最小化に置き換えて解く
// (Alien Trick、WQS 二分探索)。
//   auto ans= alien_trick(x, lo, hi, solve);
// solve(λ) は (罰金込みの最小値, それを達成する個数のひとつ) を返す。f(k) = ちょうど k 個のときの
// 最小値が整数値で下に凸であることと、solve(lo).second >= x >= solve(hi).second が前提。λ と個数は
// long long で、罰金は f(k) + λ k の形で足す (最大化は f の符号を反転して渡す)。
// 同点 (罰金込みの最小値を与える個数が複数) のとき、solve がどれを返してもよい。二分の終わりに
// lo と hi の両方で答えを作るので、個数の選び方に依らない。solve は高々 2 + ceil(log2(hi - lo)) 回
// 呼ばれる。lo * x と、罰金込みの値が long long に収まること。
template <class Solve> auto alien_trick(long long x, long long lo, long long hi, const Solve& solve) -> std::decay_t<decltype(solve(lo).first)> {
 using T= std::decay_t<decltype(solve(lo).first)>;
 assert(lo <= hi);
 auto [vlo, klo]= solve(lo);
 auto [vhi, khi]= solve(hi);
 assert(x <= klo && khi <= x);
 // k(λ) は λ について広義単調減少。mid の個数が x 以上なら lo 側、そうでなければ hi 側に寄せる。
 // 終わりは hi = lo + 1 で、両端の値は最後に解いたものを使い回す。
 while(hi - lo > 1) {
  const long long mid= lo + (hi - lo) / 2;
  auto [v, k]= solve(mid);
  if(k >= x) lo= mid, vlo= v;
  else hi= mid, vhi= v;
 }
 const T a= vlo - (T)lo * x, b= vhi - (T)hi * x;
 return a > b ? a : b;
}
// λ を実数で二分する版。solve(λ) は長さ 2 以上の実数の λ を受け、罰金込みの最小値と個数を返す。
// f が下に凸で、solve(lo).second >= x >= solve(hi).second が前提。幅を iterations 回だけ半分にして、
// 最後の両端で答えを作る。値は実数で返す想定 (整数で返すと丸めの誤差が値に乗る)。
template <class Solve> auto alien_trick_real(long long x, long double lo, long double hi, int iterations, const Solve& solve) -> std::decay_t<decltype(solve(lo).first)> {
 using T= std::decay_t<decltype(solve(lo).first)>;
 assert(lo <= hi);
 assert(iterations >= 0);
 T vlo= solve(lo).first, vhi= solve(hi).first;
 for(int it= 0; it < iterations; ++it) {
  const long double mid= (lo + hi) / 2;
  auto [v, k]= solve(mid);
  if(k >= x) lo= mid, vlo= v;
  else hi= mid, vhi= v;
 }
 const long double a= (long double)vlo - lo * x, b= (long double)vhi - hi * x;
 return a > b ? T(a) : T(b);
}
