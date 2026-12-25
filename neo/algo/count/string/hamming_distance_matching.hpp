#pragma once
#include <cstddef>
#include <string>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/ntt.hpp"
// '0' と '1' からなる文字列 s と t の、各位置のハミング距離を求める (ハミング距離の照合)。
// hamming_distance_matching(s, t) は長さ |s| - |t| + 1 の列を返し、i 番目は s[i, i + |t|) と t で
// 異なる文字の数 (0 <= i <= |s| - |t|)。t が空なら |s| + 1 個の 0、|t| > |s| なら空を返す。
// s と t の文字は '0' と '1' だけを想定する (それ以外の文字を入れると値が変わる)。
// 1 回の畳み込みで求める。s[i, i + |t|) と t の両方で '1' の位置の数 C(i) は
//   C(i) = Σ_j [s[i + j] = '1'] [t[j] = '1']
// の相関で求め、ハミング距離は
//   Σ_j (s[i + j] - t[j])^2 = (窓の '1' の数) + (t の '1' の数) - 2 C(i)
// になる。法 998244353 の NTT で計算する。値は |t| 以下で法より小さいので、そのまま整数として読める。
// 計算量は O((|s| + |t|) log(|s| + |t|))、|s| + |t| - 1 は 2^23 以下で使える。
namespace hamming_distance_matching_internal {
constexpr unsigned mod= 998244353;
// 素朴に数える長方形の大きさ |t| × (|s| - |t| + 1) の上限。これ以下か、短いほうが 60 未満のときは NTT に回さない。
constexpr long long naive_work_limit= 4096;
constexpr int ntt_min_side= 60;
}
inline std::vector<int> hamming_distance_matching(const std::string& s, const std::string& t) {
 const int n= int(s.size()), m= int(t.size());
 if(m > n) return {};
 if(m == 0) return std::vector<int>(n + 1, 0);
 const int alignments= n - m + 1;
 std::vector<int> ans(alignments);
 if(m < hamming_distance_matching_internal::ntt_min_side ||
    static_cast<long long>(m) * alignments <= hamming_distance_matching_internal::naive_work_limit) {
  for(int i= 0; i < alignments; ++i) {
   int d= 0;
   for(int j= 0; j < m; ++j) d+= s[i + j] != t[j];
   ans[i]= d;
  }
  return ans;
 }
 using Z= ZMod<hamming_distance_matching_internal::mod>;
 std::vector<Z> a(n), b(m);
 std::vector<int> pref(n + 1, 0);
 for(int i= 0; i < n; ++i) {
  const int v= s[i] - '0';
  a[i]= Z::raw(v), pref[i + 1]= pref[i] + v;
 }
 int t_ones= 0;
 for(int j= 0; j < m; ++j) {
  const int v= t[j] - '0';
  b[m - 1 - j]= Z::raw(v), t_ones+= v;
 }
 const std::vector<Z> c= convolve(a, b);
 for(int i= 0; i < alignments; ++i)
  ans[i]= (pref[i + m] - pref[i]) + t_ones - 2 * int(c[i + m - 1].val());
 return ans;
}
