#pragma once
#include <cassert>
#include <cstddef>
#include <vector>
// 安定マッチング (stable matching)。両側の希望の順位から、提案する側に最適な安定マッチングを Gale–Shapley の方法で
// 求める。誰も得をしない (どの 2 人も、今の相手より互いを好むことがない) マッチングのうち、提案する側の全員が
// それぞれ取れる中で最も好む相手を取るものが 1 つだけあり、それを返す。
//   pref_a[i]: 提案する側の i が好む順に相手の番号を並べた列 (先頭がいちばん好き)。
//   pref_b[j]: 受ける側の j が好む順に相手の番号を並べた列。
//   StableMatching: match_a[i] は i の相手 (無ければ -1)、match_b[j] は j の相手 (無ければ -1)。
// 両側の人数は違ってよい。希望の列は全部でなくてよい。i の列に j があり、j の列に i が無い組は、i が提案しても
// 受ける側が断る (受ける側の希望に無い相手とは結ばない) ので、両側の列を揃えておくのがふつう。
// 時間は O(n1 * n2) (n1 は提案する側、n2 は受ける側の人数)、記憶は受ける側の順位の表に n2 * n1 個の int。
//
// 提案する側の列を先頭から 1 本ずつ出し、断られたら次の相手へ進む。受ける側は今の相手より好む相手なら乗り換え、
// 前の相手を自由に戻す。断られた提案者は列の続きから出し直すので、同じ組を 2 回提案することはない。提案は
// 高々 n1 * n2 回で、受ける側の順位は前もって表にしておけば 1 回の提案は O(1)。
struct StableMatching {
 std::vector<int> match_a;  // 提案する側の相手。n1 個で、無ければ -1
 std::vector<int> match_b;  // 受ける側の相手。n2 個で、無ければ -1
};
inline StableMatching stable_matching(const std::vector<std::vector<int>>& pref_a, const std::vector<std::vector<int>>& pref_b) {
 const int n1= (int)pref_a.size(), n2= (int)pref_b.size();
 // rank_b[j * n1 + i] は受ける側 j が i を何番目に好むか。希望の列に無ければ n1 (受け入れない)。
 std::vector<int> rank_b(std::size_t(n2) * std::size_t(n1), n1);
 for(int j= 0; j < n2; ++j)
  for(int k= 0; k < (int)pref_b[j].size(); ++k) {
   const int i= pref_b[j][k];
   assert(0 <= i && i < n1);
   rank_b[std::size_t(j) * std::size_t(n1) + std::size_t(i)]= k;
  }
 StableMatching res;
 res.match_a.assign(n1, -1), res.match_b.assign(n2, -1);
 std::vector<int> next(n1, 0), stk;
 stk.reserve(n1);
 for(int i= 0; i < n1; ++i) stk.push_back(i);
 while(!stk.empty()) {
  const int i= stk.back();
  stk.pop_back();
  if(next[i] >= (int)pref_a[i].size()) continue;  // 希望の列を使い切った
  const int j= pref_a[i][next[i]++];
  assert(0 <= j && j < n2);
  const int ri= rank_b[std::size_t(j) * std::size_t(n1) + std::size_t(i)];
  if(ri == n1) {  // 受ける側 j の希望の列に i が無い
   stk.push_back(i);
   continue;
  }
  if(const int cur= res.match_b[j]; cur >= 0) {
   if(rank_b[std::size_t(j) * std::size_t(n1) + std::size_t(cur)] <= ri) {  // 今の相手のほうが好き
    stk.push_back(i);
    continue;
   }
   res.match_a[cur]= -1;
   stk.push_back(cur);
  }
  res.match_b[j]= i, res.match_a[i]= j;
 }
 return res;
}
