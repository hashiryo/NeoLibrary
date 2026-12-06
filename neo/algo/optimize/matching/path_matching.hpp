#pragma once
#include <algorithm>
#include <cassert>
#include <functional>
#include <vector>
// パス上の重みつきマッチングの、サイズごとの最大重みをまとめて求める。列の要素から隣り合わないように選ぶ問題と、
// 交わらない部分配列を選ぶ問題は、どちらもこの形に帰着できる。
// - path_matching(w): 辺の重みが w の道 (w.size() + 1 頂点) で、k 辺のマッチングの重みの最大を k = 0..(w.size() + 1) / 2 で返す。
//   辺 i は頂点 i と i + 1 を結ぶので、隣り合う 2 要素は同時に選べない。列の要素を「隣り合わないように k 個選ぶ」和の
//   最大は、この関数に列をそのまま渡せばよい (辺の重みが列の要素)。
// - max_sum_disjoint_subarrays(a): 列 a から交わらない空でない k 個の部分配列を選ぶ和の最大を k = 0..n で返す。
// どちらも、いまの列で隣り合う 2 つの組のうち値が最大のものを選び、答えに足して両隣と合わせて 1 つに戻す貪欲法
// (パス上の重みつきマッチングの増加路の定理) で解けて、選んだ値は降順に並ぶ。その累積和が、ちょうど k 個のときの
// 最大になる。実装は、局所最大の組をスタックで消していく形にする (AtCoder のアルゴリズム講座「パス上のマッチングと
// その応用」の 5 章)。局所最大はどの順に消してもよく、消した組の値の集合は貪欲法が選ぶ値の集合と一致するので、
// 記録した値を降順に並べればよい。すべての k は O(n log n)、1 つの k は大きいほうから k 個を選択で選ぶので平均 O(n)。
// 部分配列の形は、株価 P (P_0 = 0、P_{i+1} = P_i + a_i) の頂点重みつきパス
// (P_0, -P_1, P_1, -P_2, ..., P_{n-1}, -P_n) のマッチングに帰着する。このパスの辺の重みは
// (-a_0, 0, -a_1, 0, ..., -a_{n-1}) になり、サイズ n - k のマッチングの重み + ∑a が、ちょうど k 個の部分配列の
// 和の最大になる (同講座の帰着)。
// T は符号つきの整数で、途中の和 (頂点の重みと累積和) が T に収まることが前提。
namespace path_matching_internal {
// 頂点の重み x の道で、局所最大の組を消して値を rec に積む。x の先頭から頂点を積み、スタックの上から 2,3 番目の
// 組が局所最大の間、その 2 頂点を消す (一番上は残す)。全部積んだあとは、上の 2 頂点の組が局所最大なので、
// 2 頂点ずつ消す。頂点は高々 1 回積まれて 1 回消えるので O(n)。x は作業用に書き換える。
// 値が同じときは下の組 (番号の小さい組) を局所最大とみなす (重みを x_i + ε 2^{-i} に摂動したときと同じ大小になる)。
template <class T> void local_maxima(std::vector<T>& x, std::vector<T>& rec) {
 int sp= 0;
 for(int i= 0; i < (int)x.size(); ++i) {
  x[sp++]= x[i];
  while(sp >= 3) {
   if(x[sp - 3] < x[sp - 1]) break;
   rec.push_back(x[sp - 3] + x[sp - 2]);
   const T t= x[sp - 1];
   sp-= 3, x[sp++]= t;
  }
 }
 while(sp >= 2) rec.push_back(x[sp - 2] + x[sp - 1]), sp-= 2;
}
// rec のうち大きいほうから k 個の和。nth_element で分けるので平均 O(n)。rec の並びは書き換わる。
template <class T> T top_k_sum(std::vector<T>& rec, int k) {
 if(k == 0) return 0;
 std::nth_element(rec.begin(), rec.begin() + (k - 1), rec.end(), std::greater<T>());
 T s= 0;
 for(int i= 0; i < k; ++i) s+= rec[i];
 return s;
}
// 辺の重み w の道を、頂点の重みの道に直す (x_0 = 0、x_{i+1} = w_i - x_i)。
template <class T> std::vector<T> edge_to_vertex(const std::vector<T>& w) {
 const int m= w.size();
 std::vector<T> x(m + 1);
 x[0]= 0;
 for(int i= 0; i < m; ++i) x[i + 1]= w[i] - x[i];
 return x;
}
// 列 a の和。
template <class T> T sum_of(const std::vector<T>& a) {
 T s= 0;
 for(const T& x: a) s+= x;
 return s;
}
// 列 a を、株価の頂点重みつきパス (P_0, -P_1, P_1, -P_2, ..., P_{n-1}, -P_n) の頂点の列に直す。
template <class T> std::vector<T> subarray_vertices(const std::vector<T>& a) {
 const int n= a.size();
 std::vector<T> x(2 * n);
 T p= 0;
 for(int i= 0; i < n; ++i) x[2 * i]= p, p+= a[i], x[2 * i + 1]= -p;
 return x;
}
}  // namespace path_matching_internal
// 辺の重みが w の道で、k 辺のマッチングの重みの最大を k = 0..(w.size() + 1) / 2 で返す。w が空なら {0}。
template <class T> std::vector<T> path_matching(const std::vector<T>& w) {
 const int maxk= (w.size() + 1) / 2;
 std::vector<T> x= path_matching_internal::edge_to_vertex(w), rec;
 rec.reserve(maxk);
 path_matching_internal::local_maxima(x, rec);
 std::vector<T> ans(maxk + 1);
 for(int i= 0; i < maxk; ++i) ans[i + 1]= rec[i];
 std::sort(ans.begin() + 1, ans.end(), std::greater<T>());
 for(int k= 1; k <= maxk; ++k) ans[k]+= ans[k - 1];
 return ans;
}
// k 辺のマッチングの重みの最大。0 <= k <= (w.size() + 1) / 2。
template <class T> T path_matching(const std::vector<T>& w, int k) {
 const int maxk= (w.size() + 1) / 2;
 assert(0 <= k && k <= maxk);
 if(k == 0) return 0;
 std::vector<T> x= path_matching_internal::edge_to_vertex(w), rec;
 rec.reserve(maxk);
 path_matching_internal::local_maxima(x, rec);
 return path_matching_internal::top_k_sum(rec, k);
}
// 列 a から交わらない空でない k 個の部分配列を選ぶ和の最大を、k = 0..a.size() で返す。
template <class T> std::vector<T> max_sum_disjoint_subarrays(const std::vector<T>& a) {
 const int n= a.size();
 std::vector<T> f(n + 1);
 if(n == 0) return f;
 const T sum= path_matching_internal::sum_of(a);
 std::vector<T> x= path_matching_internal::subarray_vertices(a), rec;
 rec.reserve(n);
 path_matching_internal::local_maxima(x, rec);
 std::sort(rec.begin(), rec.end(), std::greater<T>());
 // g[m] = 大きいほうから m 個の和。f[k] = g[n - k] + sum なので、f[n], f[n-1], ... の順に埋める。
 T g= 0;
 for(int m= 0; m <= n; ++m) {
  f[n - m]= g + sum;
  if(m < n) g+= rec[m];
 }
 return f;
}
// 交わらない空でない k 個の部分配列の和の最大。0 <= k <= a.size()。
template <class T> T max_sum_disjoint_subarrays(const std::vector<T>& a, int k) {
 const int n= a.size();
 assert(0 <= k && k <= n);
 if(n == 0) return 0;
 const T sum= path_matching_internal::sum_of(a);
 if(k == n) return sum;
 std::vector<T> x= path_matching_internal::subarray_vertices(a), rec;
 rec.reserve(n);
 path_matching_internal::local_maxima(x, rec);
 return path_matching_internal::top_k_sum(rec, n - k) + sum;
}
