#pragma once
#include <string>
#include <utility>
#include <vector>
#include "neo/base/ds/string/suffix_array.hpp"
// 最長の共通部分文字列 (連続する部分文字列)。
// s と t を区切り文字でつないだ文字列の接尾辞配列と LCP 配列を作り、隣り合う接尾辞が別の文字列から
// 始まる所の LCP の最大を取る。計算量は O(|s| + |t|)。
// 区切り文字は、s と t に現れない byte を選ぶ。s と t にすべての byte が現れるときだけ、
// 値の列にして 256 を区切り文字にする。
struct LongestCommonSubstring {
 int s_begin;  // s の開始位置
 int t_begin;  // t の開始位置
 int length;   // 共通部分の長さ
};
namespace longest_common_substring_internal {
// 接尾辞配列の隣どうしを見て、別の文字列から始まる組の LCP の最大を取る。
inline void scan(const int* sa, const int* lcp, int N, int n, int& a, int& b, int& len) {
 for(int i= 0; i + 1 < N; ++i) {
  int x= sa[i], y= sa[i + 1];
  if(y < x) std::swap(x, y);
  if(x < n && n < y && len < lcp[i]) len= lcp[i], a= x, b= y - n - 1;
 }
}
}
// s と t の最長の共通部分文字列の開始位置と長さを返す。共通部分が無ければ長さは 0。
inline LongestCommonSubstring longest_common_substring_positions(const std::string& s, const std::string& t) {
 const int n= int(s.size()), m= int(t.size());
 if(n == 0 || m == 0) return {0, 0, 0};
 bool used[256]= {};
 for(int i= 0; i < n; ++i) used[static_cast<unsigned char>(s[i])]= true;
 for(int j= 0; j < m; ++j) used[static_cast<unsigned char>(t[j])]= true;
 int sep= 256;
 for(int c= 0; c < 256; ++c)
  if(!used[c]) {
   sep= c;
   break;
  }
 int a= 0, b= 0, len= 0;
 if(sep < 256) {
  std::string u;
  u.reserve(n + 1 + m);
  u.append(s);
  u.push_back(char(sep));
  u.append(t);
  const std::vector<int> sa= suffix_array(u), lcp= lcp_array(u, sa);
  longest_common_substring_internal::scan(sa.data(), lcp.data(), int(u.size()), n, a, b, len);
 } else {
  std::vector<int> u(n + 1 + m);
  for(int i= 0; i < n; ++i) u[i]= static_cast<unsigned char>(s[i]);
  u[n]= 256;
  for(int j= 0; j < m; ++j) u[n + 1 + j]= static_cast<unsigned char>(t[j]);
  const std::vector<int> sa= suffix_array(u, 257), lcp= lcp_array(u, sa);
  longest_common_substring_internal::scan(sa.data(), lcp.data(), int(u.size()), n, a, b, len);
 }
 return {a, b, len};
}
// s と t の最長の共通部分文字列を返す。共通部分が無ければ空の文字列を返す。
inline std::string longest_common_substring(const std::string& s, const std::string& t) {
 const LongestCommonSubstring r= longest_common_substring_positions(s, t);
 return s.substr(r.s_begin, r.length);
}
