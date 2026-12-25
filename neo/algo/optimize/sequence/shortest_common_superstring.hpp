#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <climits>
#include <cstddef>
#include <string>
#include <vector>
#include "neo/base/ds/string/prefix_function.hpp"
// 文字列の列 ss をすべて部分文字列として含む最短の文字列 (最短共通超文字列、SCS) の長さを返す。
// 空の文字列は無視し、ss が空 (か空の文字列だけ) なら 0 を返す。文字は char の列として扱い、種類の数に上限は置かない。
// 前処理として、同じ文字列の重複と、ほかの文字列の部分文字列になっている文字列を落とす (どれも答えを変えない)。
// 残った k 本 (k <= 20) について、前の文字列の接尾辞と次の文字列の接頭辞が一致する最長の長さ (重なり) を求め、
// 順序ごとの重なりの和をビット DP で最大化して、全長から引く。重なりは接頭辞関数 (KMP) で求める。
// 時間は O(N * S + k^2 * 2^k)、作業領域は O(S + k * 2^k + N^2) で、N は入力の本数、S は全長。
// 前処理のあとの本数が 20 を超えるか、全長が INT_MAX を超える入力は assert で止まるところまでとする。
// (sirkit-cpp-library の String/Shortest_Common_Superstring.cpp (CC0-1.0) のアルゴリズムを、
//  NeoLibrary の prefix_function を使って書き直したもの。文字列そのものは返さない。)
namespace shortest_common_superstring_internal {
// pattern が text の部分文字列なら true。pi は pattern の接頭辞関数。
inline bool is_substring(const std::string& text, const std::string& pattern, const std::vector<int>& pi) {
 const int n= int(text.size()), m= int(pattern.size());
 int k= 0;
 for(int i= 0; i < n; ++i) {
  while(k > 0 && text[i] != pattern[k]) k= pi[k - 1];
  if(text[i] == pattern[k]) ++k;
  if(k == m) return true;
 }
 return false;
}
// text を先頭から読み、pattern が text の途中に現れた時点で |pattern| を返す。最後まで現れなければ、text の接尾辞で pattern の接頭辞にもなる最長の長さを返す。
inline int suffix_prefix_overlap(const std::string& text, const std::string& pattern, const std::vector<int>& pi) {
 const int n= int(text.size()), m= int(pattern.size());
 int k= 0;
 for(int i= 0; i < n; ++i) {
  while(k > 0 && text[i] != pattern[k]) k= pi[k - 1];
  if(text[i] == pattern[k]) ++k;
  if(k == m) return m;
 }
 return k;
}
}
template <class Strings> int shortest_common_superstring(const Strings& ss) {
 using namespace shortest_common_superstring_internal;
 std::vector<std::string> words;
 words.reserve(ss.size());
 for(const auto& s: ss)
  if(!s.empty()) words.emplace_back(s.data(), s.size());
 // 同じ文字列の重複を落とす。
 std::vector<std::string> uniq;
 uniq.reserve(words.size());
 for(auto& w: words) {
  bool dup= false;
  for(const auto& u: uniq)
   if(u == w) {
    dup= true;
    break;
   }
  if(!dup) uniq.push_back(std::move(w));
 }
 const int n= int(uniq.size());
 std::vector<std::vector<int>> pi(n);
 for(int i= 0; i < n; ++i) pi[i]= prefix_function(uniq[i]);
 // ほかの文字列の部分文字列になっている文字列を落とす。重複は落としてあるので、互いに含み合う 2 本は無い。
 std::vector<char> dropped(n, 0);
 for(int i= 0; i < n; ++i)
  for(int j= 0; j < n; ++j)
   if(i != j && is_substring(uniq[j], uniq[i], pi[i])) {
    dropped[i]= 1;
    break;
   }
 std::vector<std::string> kept;
 std::vector<std::vector<int>> kept_pi;
 long long total_length= 0;
 for(int i= 0; i < n; ++i) {
  if(dropped[i]) continue;
  total_length+= uniq[i].size();
  kept.push_back(std::move(uniq[i]));
  kept_pi.push_back(std::move(pi[i]));
 }
 const int k= int(kept.size());
 if(k == 0) return 0;
 if(k == 1) return int(total_length);
 assert(k <= 20);
 assert(total_length <= INT_MAX);
 // overlap[a * k + b] は kept[a] の接尾辞で kept[b] の接頭辞にもなる最長の長さ。kept[b] は kept[a] に含まれない。
 std::vector<int> overlap(std::size_t(k) * k, 0);
 for(int a= 0; a < k; ++a)
  for(int b= 0; b < k; ++b)
   if(a != b) overlap[std::size_t(a) * k + b]= suffix_prefix_overlap(kept[a], kept[b], kept_pi[b]);
 // score(mask, last): last を最後に置いて mask の文字列を並べたときの重なりの和の最大。
 // last のビットは mask に必ず立っているので、その 1 ビットを詰めて best に保存する。
 const std::size_t state_count= std::size_t(1) << k;
 const std::size_t per_last= state_count >> 1;
 std::vector<int> best(std::size_t(k) * per_last, 0);
 for(std::size_t mask= 1; mask < state_count; ++mask) {
  for(std::size_t bits= mask; bits; bits&= bits - 1) {
   const int last= int(std::countr_zero(bits));
   const std::size_t smaller= mask ^ (std::size_t(1) << last);
   if(!smaller) continue;  // 1 本だけの並びの重なりの和は 0
   const std::size_t low= (std::size_t(1) << last) - 1;
   int here= 0;
   for(std::size_t preds= smaller; preds; preds&= preds - 1) {
    const int prev= int(std::countr_zero(preds));
    const std::size_t prev_low= (std::size_t(1) << prev) - 1;
    const std::size_t prev_idx= std::size_t(prev) * per_last + (smaller & prev_low) + ((smaller >> 1) & ~prev_low);
    const int value= best[prev_idx] + overlap[std::size_t(prev) * k + last];
    if(value > here) here= value;
   }
   best[std::size_t(last) * per_last + (mask & low) + ((mask >> 1) & ~low)]= here;
  }
 }
 const std::size_t full= state_count - 1;
 int best_total= 0;
 for(int last= 0; last < k; ++last) {
  const std::size_t low= (std::size_t(1) << last) - 1;
  const int value= best[std::size_t(last) * per_last + (full & low) + ((full >> 1) & ~low)];
  if(value > best_total) best_total= value;
 }
 return int(total_length) - best_total;
}
