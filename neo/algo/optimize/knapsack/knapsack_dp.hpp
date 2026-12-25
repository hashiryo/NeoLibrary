#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>
// 品物ごとの価値と重さから、重さの合計が cap 以下になる価値の最大値を DP で求める。品物は何個でも選択できる形ではなく、
// どれも 0 回か決められた回数まで選ぶ。重さは 0 以上、cap は 0 以上。
//   knapsack_01(v, w, cap)
//     0-1 ナップサック。v[i] と w[i] は i 番目の品物の価値と重さ。
//     重さで回す DP (表の大きさ cap + 1) と、価値で回す DP (表の大きさは正の価値の和 + 1) の小さいほうを使う。
//     価値で回す DP は、正の価値の和が cap 以下のときだけ使う。
//   knapsack_bounded(v, w, m, cap)
//     個数制限つきナップサック。i 番目の品物は m[i] 個まで選べる。
//     重さを w[i] で割った余りごとに分け、単調な両端キューで遷移の最大をずらす (O(n cap))。
// どちらも価値が 0 以下の品物は選ばない。返すのは空の選び方 (価値 0) と比べた最大の価値。
namespace knapsack_dp_internal {
// 値の和と -v * t を Value や Weight の桁あふれなしに計算する型。
template <class T> using Wide= std::conditional_t<(sizeof(T) < 8), long long, __int128_t>;
}  // namespace knapsack_dp_internal
template <class Value, class Weight>
Value knapsack_01(const std::vector<Value>& v, const std::vector<Weight>& w, Weight cap) {
 static_assert(std::is_integral_v<Value> && std::is_signed_v<Value>, "Value must be a signed integer");
 static_assert(std::is_integral_v<Weight> && std::is_signed_v<Weight>, "Weight must be a signed integer");
 const int n= int(v.size());
 assert(int(w.size()) == n);
 if(n == 0 || cap < 0) return Value(0);
 const unsigned long long cap_u= static_cast<unsigned long long>(cap);
 // 正の価値の和が cap 以下なら、価値で回す表のほうが小さい。
 unsigned long long total_v= 0;
 for(int i= 0; i < n; ++i) {
  assert(w[i] >= 0);
  if(v[i] <= 0) continue;
  const unsigned long long x= static_cast<unsigned long long>(v[i]);
  if(x > cap_u - total_v) {
   total_v= cap_u + 1;
   break;
  }
  total_v+= x;
 }
 if(total_v <= cap_u) {
  assert(total_v <= static_cast<unsigned long long>(std::numeric_limits<int>::max()));
  const int T= int(total_v);
  using WAcc= knapsack_dp_internal::Wide<Weight>;
  const WAcc cw= static_cast<WAcc>(cap);
  const WAcc inf= cw + 1;
  std::vector<WAcc> dp(std::size_t(T) + 1, inf);
  dp[0]= 0;
  int top= 0;
  for(int i= 0; i < n; ++i) {
   if(v[i] <= 0) continue;
   const int vi= int(v[i]);
   const WAcc wi= static_cast<WAcc>(w[i]);
   for(int t= top; t >= 0; --t) {
    const WAcc cur= dp[t];
    if(cur > cw) continue;
    const WAcc next= cur + wi;
    if(next < dp[t + vi]) dp[t + vi]= next;
   }
   top+= vi;
  }
  int ans= 0;
  for(int t= T; t >= 0; --t)
   if(dp[t] <= cw) {
    ans= t;
    break;
   }
  return static_cast<Value>(ans);
 }
 assert(cap <= std::numeric_limits<int>::max());
 const int C= int(cap);
 std::vector<Value> dp(std::size_t(C) + 1, Value(0));
 for(int i= 0; i < n; ++i) {
  if(v[i] <= 0 || w[i] > cap) continue;
  const int wi= int(w[i]);
  const Value vi= v[i];
  for(int j= C; j >= wi; --j) {
   const Value cand= dp[j - wi] + vi;
   if(cand > dp[j]) dp[j]= cand;
  }
 }
 return dp[C];
}
template <class Value, class Weight, class Count>
Value knapsack_bounded(const std::vector<Value>& v, const std::vector<Weight>& w, const std::vector<Count>& m, Weight cap) {
 static_assert(std::is_integral_v<Value> && std::is_signed_v<Value>, "Value must be a signed integer");
 static_assert(std::is_integral_v<Weight> && std::is_signed_v<Weight>, "Weight must be a signed integer");
 static_assert(std::is_integral_v<Count> && std::is_signed_v<Count>, "Count must be a signed integer");
 const int n= int(v.size());
 assert(int(w.size()) == n && int(m.size()) == n);
 if(n == 0 || cap < 0) return Value(0);
 assert(cap <= std::numeric_limits<int>::max());
 const int C= int(cap);
 using Acc= knapsack_dp_internal::Wide<Value>;
 std::vector<Acc> dp(std::size_t(C) + 1, Acc(0));
 std::vector<int> qi(std::size_t(C) + 1);
 std::vector<Acc> qv(std::size_t(C) + 1);
 for(int i= 0; i < n; ++i) {
  assert(w[i] >= 0);
  if(v[i] <= 0 || m[i] <= 0) continue;
  if(w[i] == 0) {
   const Acc add= Acc(v[i]) * Acc(m[i]);
   for(int j= 0; j <= C; ++j) dp[j]+= add;
   continue;
  }
  if(w[i] > cap) continue;
  const int wi= int(w[i]);
  const int limit= int(std::min<Count>(m[i], Count(C / wi)));
  const Acc vi= Acc(v[i]);
  for(int r= 0; r < wi && r <= C; ++r) {
   const int len= (C - r) / wi;
   int head= 0, tail= 0;
   for(int t= 0; t <= len; ++t) {
    const int j= r + t * wi;
    const Acc key= dp[j] - vi * t;
    while(head < tail && qi[head] < t - limit) ++head;
    while(head < tail && qv[tail - 1] <= key) --tail;
    qi[tail]= t, qv[tail]= key, ++tail;
    dp[j]= qv[head] + vi * t;
   }
  }
 }
 return static_cast<Value>(dp[C]);
}
