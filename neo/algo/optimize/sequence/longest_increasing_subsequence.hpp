#pragma once
#include <utility>
#include <vector>
// 列 a の最長増加部分列 (LIS) について、LIS の長さを L として次の 2 つを返す。
// - idx[i]: a[i] を LIS の何番目 (0 始まり) の要素に使えるか。使えない要素は -1。
// - cand[k]: LIS の k 番目に使える要素の添字を昇順に並べた列。cand の要素の数は L。
// strict = false では長さを広義単調増加で数え、後ろから鎖をつなぐ判定も広義 (a[i] <= 次の層の値) で行う。
// 計算量は O(n log n)。strict = true では今の Library の misc/longest_increasing_subsequence.hpp と同じ答えを返す。
// 今の Library は strict = false でも鎖を狭義でつなぐので、a = {1, 1} で idx = {-1, 1} を返す (こちらは {0, 1})。
template <class T> std::pair<std::vector<int>, std::vector<std::vector<int>>> longest_increasing_subsequence(const std::vector<T>& a, bool strict= true) {
 const int n= a.size();
 std::vector<int> idx(n);
 std::vector<T> dp(n);
 int len= 0;
 if(strict) {
  for(int i= 0; i < n; ++i) {
   int l= 0, r= len;
   while(l < r) {
    const int m= (l + r) >> 1;
    if(dp[m] < a[i]) l= m + 1;
    else r= m;
   }
   dp[l]= a[i], idx[i]= l;
   if(l == len) ++len;
  }
 } else {
  for(int i= 0; i < n; ++i) {
   int l= 0, r= len;
   while(l < r) {
    const int m= (l + r) >> 1;
    if(a[i] < dp[m]) r= m;
    else l= m + 1;
   }
   dp[l]= a[i], idx[i]= l;
   if(l == len) ++len;
  }
 }
 std::vector<std::vector<int>> cand(len);
 std::vector<int> last(len, -1), cnt(len, 0);
 for(int i= n; i--;) {
  const int k= idx[i];
  if(k == len - 1 || (last[k + 1] != -1 && (strict ? a[i] < a[last[k + 1]] : !(a[last[k + 1]] < a[i])))) last[k]= i, ++cnt[k];
  else idx[i]= -1;
 }
 for(int k= 0; k < len; ++k) cand[k].resize(cnt[k]);
 for(int i= n; i--;) {
  if(const int k= idx[i]; k != -1) cand[k][--cnt[k]]= i;
 }
 return {std::move(idx), std::move(cand)};
}
