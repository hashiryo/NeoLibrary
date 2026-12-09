#pragma once
#include <cassert>
#include <vector>
// オンライン・オフライン変換。dp[j] が手前の dp[i] (i < j) に依存する DP を、添字の分割統治で解く。
// 添字 [0, n) を半分に分け、左半分 [l, m) の dp が確定してから、m をまたぐ寄与を induce(l, m, r) で
// まとめて処理し、そのあと右半分 [m, r) を解く。induce の中は問題ごとに書き、左半分の dp を確定として
// 右半分を緩める (行の最小が単調なら monotone_minima、和の畳み込みなら NTT を渡す)。
//   std::vector<long long> dp(n + 1, INF);
//   dp[0]= 0;
//   online_offline_dp(n + 1, [&](int l, int m, int r) { ... });
// 全ての組 i < j は、ちょうど 1 回の induce で処理される。induce は dp[m..r) だけを書き換え、
// dp[..m) には触らないこと。呼び出しは n - 1 回で、順は中順 (左の部分木、induce、右の部分木)。
// 再帰はせず、明示的なスタックでたどる。スタックの深さは O(log n)。
// cdq (neo/base/engine/query/cdq.hpp) と同じ形の枠組みで、違うのは左半分の答えを右半分が読めること。
// cross の独立は前提にしない。Monge の min の形だけなら larsch_dp (neo/algo/optimize/monge/larsch_dp.hpp) の
// ほうが速い (w の評価が O(n log n) 回。こちらは O(n log^2 n) 回)。
template <class F> void online_offline_dp(int n, const F& induce) {
 assert(0 <= n);
 if(n < 2) return;
 struct Frame {
  int l, r;
  bool left_done;
 };
 std::vector<Frame> st{{0, n, false}};
 while(!st.empty()) {
  const int l= st.back().l, r= st.back().r;
  if(r - l < 2) {
   st.pop_back();
   continue;
  }
  const int m= l + (r - l) / 2;
  if(!st.back().left_done) {
   st.back().left_done= true;
   st.push_back({l, m, false});
  } else {
   st.pop_back();
   induce(l, m, r);
   st.push_back({m, r, false});
  }
 }
}
