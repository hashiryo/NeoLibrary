#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>
// A x <= b、x >= 0 の下で c^T x を最大化する単体法 (2 段階法)。b に負の成分があってもよい。
// 状態を 3 つに分けて返す: optimal (最適値と最適解 x)、infeasible (実行不可能)、unbounded (いくらでも大きくできる)。
// 値の型 T は浮動小数型 (double、long double、float)。eps は 0 とみなす大きさで、0 以下を渡すと
// 入力の絶対値の最大 scale から sqrt(機械イプシロン) * max(1, scale) に決める。
// タブローは辞書形式で、非基底の変数の列だけを持つ。入る列は被約費用がいちばん負の列 (Dantzig の規則) で、
// 目的関数が伸びない pivot が続いて巡回しそうなときは Bland の規則 (変数の添字の最小) に切り替える。
// eps 以下の被約費用は 0 とみなし、eps 以下の pivot 要素は選ばない。
// 浮動小数なので、最適値には eps の程度の誤差が乗る。整数の係数で厳密な答えが要るときは、有理数で解く別の道具が要る。
// 詳しくは md/algo/optimize/simplex/Simplex.md にある。
namespace simplex_internal {
template <class T> [[gnu::always_inline]] constexpr T absval(T x) { return x < 0 ? -x : x; }
enum class PhaseStatus { optimal, unbounded };
// 辞書形式のタブロー。行 0 から m - 1 が制約、行 m が目的関数 (最大化)、行 m + 1 が第 1 段階の目的関数。
// 列 0 から ncols - 1 が非基底の変数で、最後の列が右辺。行 i は
// x_(basis[i]) = a[i][ncols] - Σ_j a[i][j] * x_(label[j]) を表す。
// 変数の番号は、構造変数が 0 から n - 1、スラックが n から n + m - 1、人工変数が n + m (b に負の成分があるときだけ 1 つ共有する)。
template <class T> struct Tableau {
 int m, n, ncols, width;
 T eps;
 std::unique_ptr<T[]> a;  // 0 で埋めない (全要素を読む前に書く)
 std::vector<int> basis, label;
 Tableau(int m_, int n_, int ncols_, T eps_)
   : m(m_), n(n_), ncols(ncols_), width(ncols_ + 1), eps(eps_), a(new T[(std::size_t)(m_ + 2) * width]), basis(m_), label(ncols_) {}
 [[gnu::always_inline]] T *row(int i) { return a.get() + (std::size_t)i * width; }
 [[gnu::always_inline]] const T *row(int i) const { return a.get() + (std::size_t)i * width; }
 // 行 r、列 s で pivot する。列 s の変数が基底に入り、行 r の基底の変数が非基底へ出る。
 void pivot(int r, int s) {
  T *__restrict ar= row(r);
  const T inv= T(1) / ar[s];
  const int w= width;
  for(int i= 0; i <= m + 1; ++i) {
   if(i == r) continue;
   T *__restrict ai= row(i);
   const T f= ai[s] * inv;
   if(f == T(0)) continue;
   for(int j= 0; j < w; ++j) ai[j]-= f * ar[j];
   ai[s]= -f;
  }
  for(int j= 0; j < w; ++j) ar[j]*= inv;
  ar[s]= inv;
  std::swap(basis[r], label[s]);
 }
 // 目的関数の行 obj で、被約費用が -eps より小さい (増やせる) 非基底の列から入る列を選ぶ。
 // bland なら変数の番号がいちばん小さい列、そうでなければ係数がいちばん負の列 (同じなら番号の最小)。
 int entering(int obj, bool bland, bool allow_art) const {
  const T *ao= row(obj);
  int s= -1;
  for(int j= 0; j < ncols; ++j) {
   if(ao[j] >= -eps) continue;
   if(!allow_art && label[j] == n + m) continue;
   if(s < 0) {
    s= j;
    continue;
   }
   if(bland) {
    if(label[j] < label[s]) s= j;
   } else if(ao[j] < ao[s] || (ao[j] == ao[s] && label[j] < label[s]))
    s= j;
  }
  return s;
 }
 // 列 s を増やしたとき、最初に 0 になる行のうち比が最小のもの。比が等しければ基底変数の添字の最小。
 // 比は分母が正なので、割り算の代わりに交差積 ai[ncols] * ar[s] と ar[ncols] * ai[s] で比べる。
 int leaving(int s) const {
  int r= -1;
  for(int i= 0; i < m; ++i) {
   const T *ai= row(i);
   if(ai[s] <= eps) continue;
   if(r < 0) {
    r= i;
    continue;
   }
   const T *ar= row(r);
   const T li= ai[ncols] * ar[s], lr= ar[ncols] * ai[s];
   if(li < lr || (li == lr && basis[i] < basis[r])) r= i;
  }
  return r;
 }
 // 目的関数の行 obj で単体法を回す。allow_art が false なら人工変数の列は入らせない。
 // 目的関数が伸びない pivot が deg_limit 回続いたら Bland の規則に切り替える (厳密な算術での巡回を止める)。
 PhaseStatus run(int obj, bool allow_art) {
  bool bland= false;
  int deg= 0;
  const int deg_limit= 2 * (m + n) + 100;
  T best= row(obj)[ncols];
  for(;;) {
   const int s= entering(obj, bland, allow_art);
   if(s < 0) return PhaseStatus::optimal;
   const int r= leaving(s);
   if(r < 0) return PhaseStatus::unbounded;
   pivot(r, s);
   const T now= row(obj)[ncols];
   if(now > best) {
    best= now;
    deg= 0;
   } else if(++deg > deg_limit)
    bland= true;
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
 // b に -eps より小さい成分があるときだけ、行に共通の人工変数を 1 つ使う。
 int r0= 0;
 for(int i= 1; i < m; ++i)
  if(b[i] < b[r0]) r0= i;
 const bool use_art= b[r0] < -eps;
 const int ncols= use_art ? n + 1 : n;
 simplex_internal::Tableau<T> t(m, n, ncols, eps);
 for(int j= 0; j < n; ++j) t.label[j]= j;
 for(int i= 0; i < m; ++i) t.basis[i]= n + i;
 std::fill(t.row(m), t.row(m) + t.width, T(0));
 if(use_art) {
  // 人工変数を、右辺がいちばん小さい行 r0 に最初から入れた辞書を作る (pivot 1 回ぶんの掃き出しを省く)。
  // 行 r0 は a = -b_r0 + Σ_j A[r0][j] * x_j + s_r0、行 i は s_i = (R_i - b_r0) - Σ_j (A[i][j] - A[r0][j]) * x_j + s_r0
  // (R_i は b_i を 0 以上に切り上げた右辺)。人工変数の列には、スラック s_r0 が入る。
  t.label[n]= n + r0;
  t.basis[r0]= n + m;
  const T rr= b[r0];
  for(int i= 0; i < m; ++i) {
   T *ai= t.row(i);
   ai[n]= T(-1);
   if(i == r0) {
    for(int j= 0; j < n; ++j) ai[j]= -A[i][j];
    ai[ncols]= -rr;
   } else {
    const T ri= b[i] < -eps ? b[i] : std::max(b[i], T(0));
    for(int j= 0; j < n; ++j) ai[j]= A[i][j] - A[r0][j];
    ai[ncols]= ri - rr;
   }
  }
  // 第 1 段階は -a を最大化する。目的関数の行は、行 r0 の -1 倍。
  {
   T *a1= t.row(m + 1);
   const T *a0= t.row(r0);
   for(int j= 0; j < t.width; ++j) a1[j]= -a0[j];
  }
  t.run(m + 1, true);
  if(t.row(m + 1)[ncols] < -eps) return {SimplexStatus::infeasible, -inf, {}};
  // 値が 0 の人工変数を基底から追い出す。pivot できる列が無ければ、その行は冗長なので 0 のまま残す。
  for(int i= 0; i < m; ++i) {
   if(t.basis[i] != n + m) continue;
   T *ai= t.row(i);
   ai[ncols]= T(0);
   int s= -1;
   T best= eps;
   for(int j= 0; j < ncols; ++j)
    if(simplex_internal::absval(ai[j]) > best) best= simplex_internal::absval(ai[j]), s= j;
   if(s >= 0) t.pivot(i, s);
   else std::fill(ai, ai + t.width, T(0));
  }
 } else {
  for(int i= 0; i < m; ++i) {
   T *ai= t.row(i);
   for(int j= 0; j < n; ++j) ai[j]= A[i][j];
   ai[ncols]= std::max(b[i], T(0));
  }
  std::fill(t.row(m + 1), t.row(m + 1) + t.width, T(0));
 }
 // 第 2 段階: 元の目的関数の行を作り直す。スラックと人工変数の費用は 0。
 T *ao= t.row(m);
 std::fill(ao, ao + t.width, T(0));
 for(int i= 0; i < m; ++i) {
  const int v= t.basis[i];
  if(v >= n) continue;
  const T cb= c[v];
  const T *ai= t.row(i);
  for(int j= 0; j < t.width; ++j) ao[j]+= cb * ai[j];
 }
 for(int j= 0; j < ncols; ++j)
  if(t.label[j] < n) ao[j]-= c[t.label[j]];
 const auto st= t.run(m, false);
 if(st == simplex_internal::PhaseStatus::unbounded) return {SimplexStatus::unbounded, inf, {}};
 std::vector<T> x(n, T(0));
 for(int i= 0; i < m; ++i) {
  const int v= t.basis[i];
  if(v >= n) continue;
  T val= t.row(i)[ncols];
  if(val < T(0) && val > -eps) val= T(0);
  x[v]= val;
 }
 return {SimplexStatus::optimal, t.row(m)[ncols], std::move(x)};
}
