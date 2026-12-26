#pragma once
#include <algorithm>
#include <bit>
#include <string>
#include <vector>
#include "neo/base/core/util/simd.hpp"
#include "neo/base/ds/range/RangeMin.hpp"
#include "neo/base/ds/string/suffix_array.hpp"
// 接尾辞どうしの最長共通接頭辞 (LCP) と、部分文字列の大小を答える。接尾辞配列と LCP 配列 (neo/base/ds/string/suffix_array.hpp) を作り、
// LCP 配列に区間最小 (neo/base/ds/range/RangeMin.hpp) を載せる。lcp(i, j) は、順位の表と区間最小の表を引いて、順位の間の LCP 配列の最小を返す。
// 長さが 2^15 を超えて表がキャッシュに載らないときは、先に 2 つの接尾辞の頭の 32 文字をまとめて比べ、違う文字があればそこまでの長さを返す。
// 接尾辞配列は持たず、順位の表から suffix_array() で作る (接尾辞配列の順に走査する使い方のため)。
// procon-judge の self-string-suffix-lcp で書き比べた sa_rmq を写したもの。
class SuffixLCP {
 int n= 0;
 std::string s;  // 後ろに 0 を 32 個足してある
 std::vector<int> rnk;
 static constexpr int SMALL= 1 << 15;  // これ以下の長さなら small を、長ければ rm を使う
 range_min_internal::Flat small;
 RangeMin rm;
 // SMALL より長い列の lcp。lcp を呼ぶ比較関数が大きくなると、並べ替えの中に展開されずに遅くなるので、関数の外に出す。
 [[gnu::noinline]] int long_lcp(int i, int j) const {
  const int len= n - std::max(i, j);  // 短いほうの接尾辞の長さ
  const __m256i eq= _mm256_cmpeq_epi8(_mm256_loadu_si256((const __m256i*)(s.data() + i)), _mm256_loadu_si256((const __m256i*)(s.data() + j)));
  if(const unsigned d= ~unsigned(_mm256_movemask_epi8(eq))) return std::min(std::countr_zero(d), len);
  if(len <= 32 || i == j) return len;
  const int x= rnk[i], y= rnk[j];
  return int(rm.min(std::min(x, y), std::max(x, y)));
 }
public:
 SuffixLCP()= default;
 explicit SuffixLCP(const std::string& str): n(str.size()), s(str + std::string(32, '\0')), rnk(n + 1) {
  const std::vector<int> sa= ::suffix_array(str), lcp= lcp_array(str, sa);
  for(int i= 0; i < n; ++i) rnk[sa[i]]= i;
  const unsigned* h= reinterpret_cast<const unsigned*>(lcp.data());
  if(n > SMALL) rm= RangeMin(h, n - 1);
  else rnk[n]= n, small= range_min_internal::Flat(n, [&](unsigned* p) { *std::copy_n(h, n - 1, p)= 0; });  // 空の接尾辞は最後に置き、手前との LCP を 0 にする
 }
 int size() const { return n; }
 // 辞書順で k 番目の接尾辞の開始位置 (接尾辞配列)。順位の表から作るので O(n)。
 std::vector<int> suffix_array() const {
  std::vector<int> sa(n);
  for(int i= 0; i < n; ++i) sa[rnk[i]]= i;
  return sa;
 }
 // 接尾辞 s[i, n) の辞書順の順位の表。0 <= i < n。長さは n + 1 で、rank()[n] は使わない。
 const std::vector<int>& rank() const { return rnk; }
 // s[i, n) と s[j, n) の最長共通接頭辞の長さ。0 <= i, j <= n。
 [[gnu::always_inline]] int lcp(int i, int j) const {
  if(n > SMALL) return long_lcp(i, j);
  if(i == j) return n - i;
  const int x= rnk[i], y= rnk[j];
  return int(small.min(std::min(x, y), std::max(x, y)));
 }
 // s[l1, r1) と s[l2, r2) の最長共通接頭辞の長さ。0 <= l1 <= r1 <= n、0 <= l2 <= r2 <= n。
 // lcp(i, j) と違い、r1 と r2 で打ち切る。RollingHash と同じ名前と意味の口。
 [[gnu::always_inline]] int lcp(int l1, int r1, int l2, int r2) const { return std::min({lcp(l1, l2), r1 - l1, r2 - l2}); }
 // s[l1, r1) と s[l2, r2) が等しいか。RollingHash と同じ名前と意味の口。
 [[gnu::always_inline]] bool equal(int l1, int r1, int l2, int r2) const {
  const int len= r1 - l1;
  return len == r2 - l2 && len <= lcp(l1, l2);
 }
 // s[l1, r1) と s[l2, r2) の辞書順の大小。前が小さければ負、等しければ 0、大きければ正。
 int compare(int l1, int r1, int l2, int r2) const {
  const int a= r1 - l1, b= r2 - l2, m= std::min(a, b), h= lcp(l1, l2);
  if(h >= m) return (a > b) - (a < b);
  if(n <= SMALL) return rnk[l1] < rnk[l2] ? -1 : 1;
  return (unsigned char)s[l1 + h] < (unsigned char)s[l2 + h] ? -1 : 1;
 }
};
