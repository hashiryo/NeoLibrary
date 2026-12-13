#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>
// A x <= b、x >= 0 の下で c^T x を最大化する単体法 (2 段階法)。b に負の成分があってもよい。
// 状態を 3 つに分けて返す: optimal (最適値と最適解 x)、infeasible (実行不可能)、unbounded (いくらでも大きくできる)。
// 値の型 T は浮動小数型 (double、long double、float)。eps は 0 とみなす大きさで、0 以下を渡すと
// 入力の絶対値の最大 scale から sqrt(機械イプシロン) * max(1, scale) に決める。
// 退化による巡回を避けるため、入る列は正の被約費用のうち添字の最小、出る行は比が最小のうち基底変数の添字の最小を選ぶ
// (Bland の規則)。eps 以下の被約費用は 0 とみなし、eps 以下の pivot 要素は選ばない。
// 浮動小数なので、最適値には eps の程度の誤差が乗る。整数の係数で厳密な答えが要るときは、有理数で解く別の道具が要る。
// 詳しくは md/algo/optimize/simplex/Simplex.md にある。
namespace simplex_internal {
template <class T> [[gnu::always_inline]] constexpr T absval(T x) { return x < 0 ? -x : x; }
enum class PhaseStatus { optimal, unbounded };
// タブロー。行 0 から m - 1 が制約、行 m が目的関数 (最大化)、最後の列が右辺。
// 列の番号は変数の番号と同じで、構造変数 (0 から n - 1)、スラック (n から n + m - 1)、人工変数 (そのあと)。
template <class T> struct Tableau {
 int m, n, ncols;
 T eps;
 std::vector<std::vector<T>> a;
 std::vector<int> basis;
 std::vector<char> basic;
 Tableau(int m_, int n_, int ncols_, T eps_)
   : m(m_), n(n_), ncols(ncols_), eps(eps_), a(m_ + 1, std::vector<T>(ncols_ + 1, T(0))), basis(m_, -1), basic(ncols_, 0) {}
 // 行 r、列 s で pivot する。列 s が単位ベクトル e_r になるよう行を掃き出す。
 void pivot(int r, int s) {
  const T inv= T(1) / a[r][s];
  for(int i= 0; i <= m; ++i) {
   if(i == r) continue;
   const T f= a[i][s] * inv;
   if(f == T(0)) continue;
   for(int j= 0; j <= ncols; ++j) a[i][j]-= f * a[r][j];
  }
  for(int j= 0; j <= ncols; ++j) a[r][j]*= inv;
  basic[basis[r]]= 0;
  basis[r]= s;
  basic[s]= 1;
 }
 // 被約費用が eps より大きい (目的関数の行の係数が -eps より小さい) 非基底の列のうち、添字の最小。
 int entering(int limit) const {
  for(int j= 0; j < limit; ++j)
   if(!basic[j] && a[m][j] < -eps) return j;
  return -1;
 }
 // 列 s を増やしたとき、最初に 0 になる行のうち比が最小のもの。比が等しければ基底変数の添字の最小。
 int leaving(int s) const {
  int r= -1;
  for(int i= 0; i < m; ++i) {
   if(a[i][s] <= eps) continue;
   if(r < 0) {
    r= i;
    continue;
   }
   const T ri= a[i][ncols] / a[i][s], rr= a[r][ncols] / a[r][s];
   if(ri < rr || (ri == rr && basis[i] < basis[r])) r= i;
  }
  return r;
 }
 // 単体法を回す。列の添字が limit より後ろの変数 (人工変数) に入らせない。
 PhaseStatus run(int limit) {
  for(;;) {
   const int s= entering(limit);
   if(s < 0) return PhaseStatus::optimal;
   const int r= leaving(s);
   if(r < 0) return PhaseStatus::unbounded;
   pivot(r, s);
  }
 }
};
}  // namespace simplex_internal
enum class SimplexStatus { optimal, infeasible, unbounded };
template <class T= double> struct SimplexResult {
 SimplexStatus status;
 T value;             // optimal なら最適値、unbounded なら +∞、infeasible なら -∞
 std::vector<T> x;    // optimal なら最適解 (x >= 0、長さは c と同じ)、ほかは空
};
template <class T= double>
SimplexResult<T> simplex(const std::vector<std::vector<T>>& A, const std::vector<T>& b, const std::vector<T>& c, T eps= T(0)) {
 static_assert(std::is_floating_point_v<T>, "単体法の値の型は浮動小数型にしてください");
 const int n= (int)c.size(), m= (int)b.size();
 if(eps <= T(0)) {
  T scale= T(1);
  for(const auto& row : A)
   for(const T x : row) scale= std::max(scale, simplex_internal::absval(x));
  for(const T x : b) scale= std::max(scale, simplex_internal::absval(x));
  for(const T x : c) scale= std::max(scale, simplex_internal::absval(x));
  eps= std::sqrt(std::numeric_limits<T>::epsilon()) * scale;
 }
 const T inf= std::numeric_limits<T>::infinity();
 if(n == 0) {
  for(const T x : b)
   if(x < -eps) return {SimplexStatus::infeasible, -inf, {}};
  return {SimplexStatus::optimal, T(0), {}};
 }
 if(m == 0) {
  for(const T x : c)
   if(x > eps) return {SimplexStatus::unbounded, inf, {}};
  return {SimplexStatus::optimal, T(0), std::vector<T>(n, T(0))};
 }
 // b が負の行にだけ人工変数を 1 つずつ足す。
 int nart= 0;
 std::vector<int> art_of(m, -1);
 for(int i= 0; i < m; ++i)
  if(b[i] < -eps) art_of[i]= nart++;
 const int ncols= n + m + nart;
 simplex_internal::Tableau<T> t(m, n, ncols, eps);
 for(int i= 0; i < m; ++i) {
  if(art_of[i] < 0) {
   for(int j= 0; j < n; ++j) t.a[i][j]= A[i][j];
   t.a[i][n + i]= T(1);
   t.a[i][ncols]= std::max(b[i], T(0));
   t.basis[i]= n + i;
  } else {
   for(int j= 0; j < n; ++j) t.a[i][j]= -A[i][j];
   t.a[i][n + i]= T(-1);
   t.a[i][n + m + art_of[i]]= T(1);
   t.a[i][ncols]= -b[i];
   t.basis[i]= n + m + art_of[i];
  }
  t.basic[t.basis[i]]= 1;
 }
 if(nart > 0) {
  // 第 1 段階: -Σ(人工変数) を最大化する。人工変数の行を目的関数の行から引いて、基底の列の係数を 0 にする。
  for(int k= 0; k < nart; ++k) t.a[m][n + m + k]= T(1);
  for(int i= 0; i < m; ++i) {
   if(t.basis[i] < n + m) continue;
   for(int j= 0; j <= ncols; ++j) t.a[m][j]-= t.a[i][j];
  }
  t.run(ncols);
  if(t.a[m][ncols] < -eps) return {SimplexStatus::infeasible, -inf, {}};
  // 値が 0 の人工変数を基底から追い出す。pivot できる列が無ければ、その行は冗長なので消す。
  for(int i= 0; i < m;) {
   if(t.basis[i] < n + m) {
    ++i;
    continue;
   }
   t.a[i][ncols]= T(0);
   int s= -1;
   T best= eps;
   for(int j= 0; j < n + m; ++j)
    if(!t.basic[j] && simplex_internal::absval(t.a[i][j]) > best) best= simplex_internal::absval(t.a[i][j]), s= j;
   if(s < 0) {
    t.a.erase(t.a.begin() + i);
    t.basis.erase(t.basis.begin() + i);
    --t.m;
    continue;
   }
   t.pivot(i, s);
   ++i;
  }
 }
 // 第 2 段階: 元の目的関数の行を作り直す。スラックの費用は 0。
 for(int j= 0; j <= ncols; ++j) t.a[t.m][j]= T(0);
 for(int i= 0; i < t.m; ++i) {
  const int v= t.basis[i];
  if(v >= n) continue;
  const T cb= c[v];
  for(int j= 0; j <= ncols; ++j) t.a[t.m][j]+= cb * t.a[i][j];
 }
 for(int j= 0; j < n; ++j) t.a[t.m][j]-= c[j];
 const auto st= t.run(n + m);
 if(st == simplex_internal::PhaseStatus::unbounded) return {SimplexStatus::unbounded, inf, {}};
 std::vector<T> x(n, T(0));
 for(int i= 0; i < t.m; ++i) {
  const int v= t.basis[i];
  if(v >= n) continue;
  T val= t.a[i][ncols];
  if(val < T(0) && val > -eps) val= T(0);
  x[v]= val;
 }
 return {SimplexStatus::optimal, t.a[t.m][ncols], std::move(x)};
}
