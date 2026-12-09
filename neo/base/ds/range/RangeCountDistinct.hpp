#pragma once
#include <algorithm>
#include <cstddef>
#include <numeric>
#include <type_traits>
#include <vector>
#include "neo/base/core/util/compress.hpp"
#include "neo/base/ds/range/WaveletMatrix.hpp"
// 静的な列について、区間 [l, r) の相異なる値の数を答える。作るときに、各位置 i について、同じ値が前に出た位置 + 1 (無ければ 0) の列 p を
// 作り、それを WaveletMatrix<int, false> に載せる。[l, r) の相異なる値の数は、p の [l, r) のうち l + 1 未満のものの数に等しい
// (値ごとに、区間で最初に出る位置だけが数えられる)。整数の型の値は compress (neo/base/core/util/compress.hpp) で順位に詰めてから
// 前の位置を引く。bool (compress が vector<bool> を受けるときに組めない) と整数でない型は、値の順に添字を並べて順位を振る。
// 作るのに O(N log N)、1 回の query に O(log N)。
// procon-judge の yosupo-static-range-count-distinct の lib-neo と同じ形 (x64-gcc の同じ束で、4 分の wavelet matrix に載せた形の
// 65.4 ms に対して 52.7 ms。algo-notes の notes/wavelet-matrix.md)。
class RangeCountDistinct {
 WaveletMatrix<int, false> wm_;
 // 同じ値が前に出た位置 + 1 の列。
 template <class T> static std::vector<int> prev_plus_one(const std::vector<T>& a) {
  const int n= a.size();
  std::vector<int> prev(n);
  if constexpr(std::is_integral_v<T> && !std::is_same_v<T, bool>) {
   std::vector<T> b(a);
   std::vector<int> last(int(compress(b).size()), 0);
   for(int i= 0; i < n; ++i) {
    int& p= last[int(b[i])];
    prev[i]= p, p= i + 1;
   }
  } else {
   std::vector<int> ord(n), rank(n), last(n, 0);
   std::iota(ord.begin(), ord.end(), 0);
   std::sort(ord.begin(), ord.end(), [&](int i, int j) { return a[i] < a[j]; });
   for(int i= 0, k= 0; i < n; ++i) {
    if(i && a[ord[i - 1]] < a[ord[i]]) ++k;
    rank[ord[i]]= k;
   }
   for(int i= 0; i < n; ++i) {
    int& p= last[rank[i]];
    prev[i]= p, p= i + 1;
   }
  }
  return prev;
 }
public:
 template <class T> explicit RangeCountDistinct(const std::vector<T>& a): wm_(prev_plus_one(a)) {}
 // [l, r) の相異なる値の数。0 <= l <= r <= size()。
 [[gnu::always_inline]] std::size_t query(int l, int r) const { return wm_.count_lt(l, r, l + 1); }
 // 移行のための別名。消す予定。
 [[gnu::always_inline]] std::size_t count(int l, int r) const { return query(l, r); }
};
