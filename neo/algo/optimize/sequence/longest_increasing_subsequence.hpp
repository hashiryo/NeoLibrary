#pragma once
#include <utility>
#include <vector>
// 列 a の最長増加部分列 (LIS)。strict = false では長さを広義単調増加で数える。どちらの口も O(n log n)。
//
// longest_increasing_subsequence(a, strict) は、LIS の長さを L として次の 2 つを返す。
// - idx[i]: a[i] を LIS の何番目 (0 始まり) の要素に使えるか。使えない要素は -1。
// - cand[k]: LIS の k 番目に使える要素の添字を昇順に並べた列。cand の要素の数は L。
// strict = false では、後ろから鎖をつなぐ判定も広義 (a[i] <= 次の層の値) で行う。
// strict = true では今の Library の misc/longest_increasing_subsequence.hpp と同じ答えを返す。
// 今の Library は strict = false でも鎖を狭義でつなぐので、a = {1, 1} で idx = {-1, 1} を返す (こちらは {0, 1})。
//
// longest_increasing_subsequence_indices(a, strict) は、LIS の 1 本の添字を昇順に返す。大きさは L。
// 層ごとの列を作らないので、長い LIS でも軽い。
namespace lis_internal {
// idx[i] に、a[i] で終わる増加部分列の最長の長さ - 1 を入れる。戻り値は全体の長さ。
// dp[k] は、長さ k + 1 の増加部分列の末尾の最小値。
template <bool Strict, class T> int layers(const std::vector<T>& a, std::vector<int>& idx) {
 const int n= a.size();
 std::vector<T> dp(n);
 int len= 0;
 // dp の値 d の後ろに x を足せるか。
 const auto before= [](const T& d, const T& x) {
  if constexpr (Strict) return bool(d < x);
  else return !(x < d);
 };
 for(int i= 0; i < n; ++i) {
  const T& x= a[i];
  int l;
  if(!len || before(dp[len - 1], x)) l= len++;
  else {
   const T* base= dp.data();  // 分岐しない二分探索
   for(int s= len; s > 1;) {
    const int h= s >> 1;
    base= before(base[h], x) ? base + h : base;
    s-= h;
   }
   l= int(base - dp.data()) + before(*base, x);
  }
  dp[l]= x, idx[i]= l;
 }
 return len;
}
}  // namespace lis_internal
template <class T> std::pair<std::vector<int>, std::vector<std::vector<int>>> longest_increasing_subsequence(const std::vector<T>& a, bool strict= true) {
 const int n= a.size();
 std::vector<int> idx(n);
 const int len= strict ? lis_internal::layers<true>(a, idx) : lis_internal::layers<false>(a, idx);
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
template <class T> std::vector<int> longest_increasing_subsequence_indices(const std::vector<T>& a, bool strict= true) {
 const int n= a.size();
 std::vector<int> idx(n);
 int k= strict ? lis_internal::layers<true>(a, idx) : lis_internal::layers<false>(a, idx);
 std::vector<int> res(k);
 // 後ろから、層が 1 つ下で、次に選んだ値より前に置ける要素を拾う。
 for(int i= n; k;) {
  if(idx[--i] != k - 1) continue;
  if(k == int(res.size()) || (strict ? a[i] < a[res[k]] : !(a[res[k]] < a[i]))) res[--k]= i;
 }
 return res;
}
