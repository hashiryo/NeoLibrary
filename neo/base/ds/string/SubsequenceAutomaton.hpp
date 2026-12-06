#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <string>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
// 部分列オートマトン。列 s の各位置 i から、次に文字 c が出る位置を O(1) で引く表。部分列の判定、部分列の DP、
// 2 つの列の LCS を走査で求めるのに使う。
//   SubsequenceAutomaton<Sigma> a(ids);        // 値が 0 以上 Sigma 未満の整数の列から
//   SubsequenceAutomaton<Sigma> a(s, to_id);   // 文字列から。to_id は文字を 0 以上 Sigma 未満に直す (範囲外は -1)
//   a.next(i, c);   // i <= j かつ s[j] == c となる最小の j。無ければ a.size()
//   a.size()        // n
//   SubsequenceAutomaton<26>::sigma()  // Sigma
// i は 0 から n まで使える。表は (n + 1) 行 × Sigma 列の int で、(n + 1) * Sigma * 4 byte の記憶を使う。
// 構築は O(n * Sigma): 行 i は行 i + 1 を写して文字 s[i] の欄だけ i にする。Sigma が大きいと、この写しが
// 構築のほとんどを占める。表は 1 MB 以上なら 2 MB 境界に置き、Linux では huge page を頼む (alloc.hpp)。
template <int Sigma> class SubsequenceAutomaton {
 static_assert(Sigma >= 1);
 using Vec= std::vector<int, alloc_internal::AllocNoInit<int>>;
 int n_= 0;
 Vec nxt_;  // 行 i の列 c が next(i, c)
 // at(i) が文字 s[i] の番号を返す。
 template <class At> void build(int n, const At& at) {
  n_= n;
  nxt_.resize(std::size_t(n + 1) * Sigma);
  int* p= nxt_.data();
  std::fill(p + std::size_t(n) * Sigma, p + std::size_t(n + 1) * Sigma, n);
  for(int i= n; i--;) {
   int* row= p + std::size_t(i) * Sigma;
   std::copy(row + Sigma, row + 2 * Sigma, row);
   const int c= at(i);
   if(c >= 0) row[c]= i;
  }
 }
public:
 SubsequenceAutomaton()= default;
 explicit SubsequenceAutomaton(const std::vector<int>& ids) { build(int(ids.size()), [&ids](int i) { return ids[i]; }); }
 template <class Map> explicit SubsequenceAutomaton(const std::string& s, const Map& to_id) {
  build(int(s.size()), [&](int i) { return (int)to_id(s[i]); });
 }
 int size() const { return n_; }
 static constexpr int sigma() { return Sigma; }
 // i 文字目以降で最初に文字 c が出る位置。無ければ size()。c は 0 以上 Sigma 未満。
 [[gnu::always_inline]] int next(int i, int c) const {
  assert(0 <= i && i <= n_ && 0 <= c && c < Sigma);
  return nxt_[std::size_t(i) * Sigma + c];
 }
};
// 文字の種類の数 Sigma を実行時に受ける部分列オートマトン。表の幅を、列に出る値の最大から決められるので、
// 文字の種類が少ない列では SubsequenceAutomaton<Sigma> より記憶が小さい (Sigma = 2 なら表は 1/13)。
// 口は SubsequenceAutomaton と同じで、sigma() だけが実行時の値になる (const なメンバ関数)。
//   RuntimeSubsequenceAutomaton a(ids, sigma);  // 値が 0 以上 sigma 未満の整数の列から
//   RuntimeSubsequenceAutomaton a(s, to_id);     // 文字列から。幅は to_id の値の最大 + 1
// i は 0 から n まで使える。next(i, c) の c が 0 以上 sigma 未満の外にあるときは、その文字は列に出ない
// ので size() を返す。表は (n + 1) 行 × sigma 列の int で、(n + 1) * sigma * 4 byte。構築は O(n * sigma) で、
// 行 i は行 i + 1 を写して文字 s[i] の欄だけ i にする。表は 1 MB 以上なら 2 MB 境界に置く (alloc.hpp)。
class RuntimeSubsequenceAutomaton {
 using Vec= std::vector<int, alloc_internal::AllocNoInit<int>>;
 int n_= 0, sigma_= 1;
 Vec nxt_;
 template <class At> void build(int n, int sigma, const At& at) {
  n_= n, sigma_= sigma;
  nxt_.resize(std::size_t(n + 1) * sigma);
  int* p= nxt_.data();
  std::fill(p + std::size_t(n) * sigma, p + std::size_t(n + 1) * sigma, n);
  for(int i= n; i--;) {
   int* row= p + std::size_t(i) * sigma;
   std::copy(row + sigma, row + 2 * sigma, row);
   const int c= at(i);
   if(c >= 0) {
    assert(c < sigma);
    row[c]= i;
   }
  }
 }
public:
 RuntimeSubsequenceAutomaton()= default;
 explicit RuntimeSubsequenceAutomaton(const std::vector<int>& ids, int sigma) {
  assert(sigma >= 1);
  build(int(ids.size()), sigma, [&ids](int i) { return ids[i]; });
 }
 template <class Map> explicit RuntimeSubsequenceAutomaton(const std::string& s, const Map& to_id) {
  int sigma= 1;
  for(char ch : s) sigma= std::max(sigma, int(to_id(ch)) + 1);
  build(int(s.size()), sigma, [&](int i) { return (int)to_id(s[i]); });
 }
 int size() const { return n_; }
 int sigma() const { return sigma_; }
 // i 文字目以降で最初に文字 c が出る位置。無ければ size()。c が 0 以上 sigma 未満の外なら size()。
 [[gnu::always_inline]] int next(int i, int c) const {
  assert(0 <= i && i <= n_);
  return unsigned(c) >= unsigned(sigma_) ? n_ : nxt_[std::size_t(i) * sigma_ + c];
 }
};
