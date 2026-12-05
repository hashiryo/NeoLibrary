#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <type_traits>
#include <vector>
// 次数列 (degree sequence)。非負整数の列が単純無向グラフの次数列になるかを Erdős–Gallai の定理で判定し、なるときの
// 辺の列を Havel–Hakimi の方法で 1 つ構成する。
//   is_graphical(deg): 判定だけを O(n log n) で行う。
//   havel_hakimi(deg): 辺の列 (端点の対の並び) を返す。なれないときは std::nullopt。O(n log n + m) (m は辺の数)。
// どちらも deg を値で受け取るので、呼ぶ側の列は変わらない。deg の要素は 32 bit 以下の整数型で、和が 64 bit に
// 収まること。頂点は 0 から n - 1 の番号で、返す辺は向きを決めない (es[i][0] < es[i][1] とは限らない)。
// 空の列は、頂点も辺も無いグラフの次数列とみなして真を返し、空の辺の列を返す。
//
// is_graphical は、d を降順に並べて P_k = d_1 + ... + d_k とすると、和が偶数で、すべての k (1 <= k <= n) について
//   P_k <= k(k - 1) + sum_{i > k} min(d_i, k)
// が成り立つことと同値という Erdős–Gallai の定理をそのまま使う。d が降順なので、d_i >= k となる i の範囲は先頭の
// 連続した区間になり、sum_{i > k} min(d_i, k) は k と区間の長さと P から O(1) で出せる。k を 1 から n まで動かす
// ときに区間の終わりは前にしか動かないので、全体は O(n log n) (並べ替えが主)。
// havel_hakimi は、残っている次数の最大の頂点を取り、次数の大きい順にその次数の分だけ他の頂点と結び、取り除く、
// を繰り返す。次数は 0 から n - 1 の整数なので、次数ごとの札 (bucket) に頂点を入れ、大きい次数から見る。
// 1 回結ぶたびに相手の次数が 1 減って 1 つ下の札へ移るので、作業は結んだ辺の数に比例する。
namespace degree_sequence_internal {
// 各 d が 0 以上 n - 1 以下で和が偶数であることを確かめて和を返す。条件を満たさなければ std::nullopt。
template <class T> std::optional<long long> check(const std::vector<T>& deg) {
 static_assert(std::is_integral_v<T> && sizeof(T) <= 4);
 const int n= (int)deg.size();
 long long sum= 0;
 for(const T d: deg) {
  if constexpr(std::is_signed_v<T>)
   if(d < 0) return std::nullopt;
  if((long long)d >= (long long)n) return std::nullopt;
  sum+= (long long)d;
 }
 if(sum & 1) return std::nullopt;
 return sum;
}
}  // namespace degree_sequence_internal
// 非負整数の列 deg が単純無向グラフの次数列になるかを Erdős–Gallai の定理で判定する。O(n log n)。
template <class T> bool is_graphical(std::vector<T> deg) {
 using namespace degree_sequence_internal;
 const int n= (int)deg.size();
 const auto total= check(deg);
 if(!total) return false;
 std::sort(deg.begin(), deg.end(), [](T a, T b) { return a > b; });
 std::vector<long long> p(n + 1, 0);
 for(int i= 0; i < n; ++i) p[i + 1]= p[i] + (long long)deg[i];
 // idx は d_i >= k となる要素の数。k を上げると減るだけなので、二本指で動かす。
 int idx= n;
 for(int k= 1; k <= n; ++k) {
  while(idx > 0 && (long long)deg[idx - 1] < k) --idx;
  const long long tail= idx > k ? (long long)k * (idx - k) + (p[n] - p[idx]) : p[n] - p[k];
  if((long long)k * (k - 1) + tail < p[k]) return false;
 }
 return true;
}
// 非負整数の列 deg が単純無向グラフの次数列になるとき、その辺の列を Havel–Hakimi の方法で 1 つ返す。
// なれないときは std::nullopt。O(n log n + m)。
template <class T> std::optional<std::vector<std::array<int, 2>>> havel_hakimi(std::vector<T> deg) {
 using namespace degree_sequence_internal;
 const int n= (int)deg.size();
 if(!check(deg)) return std::nullopt;
 // deg は並べ替えない (辺の頂点は入力の番号のまま)。次数ごとの札に頂点を入れ、大きな次数から見る。
 std::vector<int> cur(n);
 std::vector<std::vector<int>> bucket(n);
 for(int i= 0; i < n; ++i) cur[i]= (int)deg[i], bucket[cur[i]].push_back(i);
 std::vector<std::array<int, 2>> es;
 std::vector<int> moved;
 moved.reserve(n);
 int hi= n - 1, remain= n;
 while(true) {
  while(hi >= 0 && bucket[hi].empty()) --hi;
  if(hi <= 0) break;
  const int v= bucket[hi].back();
  bucket[hi].pop_back();
  const int need= cur[v];
  if(need > remain - 1) return std::nullopt;
  moved.clear();
  int x= hi;
  while((int)moved.size() < need) {
   while(x > 0 && bucket[x].empty()) --x;
   if(x == 0) return std::nullopt;  // 次数 1 以上の頂点が足りない
   const int u= bucket[x].back();
   bucket[x].pop_back();
   --cur[u], moved.push_back(u);
  }
  for(const int u: moved) {
   bucket[cur[u]].push_back(u), es.push_back({v, u});
  }
  // 移した頂点は、走査を打ち切った札 x より上の札に戻ることがある (空だった札へ戻るため)。
  --remain;
  for(const int u: moved) x= std::max(x, cur[u]);
  hi= x;
 }
 return es;
}
