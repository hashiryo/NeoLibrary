#pragma once
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/linalg/BitMatrix.hpp"
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <initializer_list>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
// GF(2) の行列を Matrix と同じ使い方で使えるようにする (Matrix<ZMod<2>>)。キーとなる Matrix の主のテンプレートは Matrix.hpp にあり、
// ここで ZMod<2> のときの実装を選ぶ (SegmentTree が構造体に合わせて速い木を選ぶのと同じ作り)。中は BitMatrix に持ち、積、累乗、
// 転置、掃き出しは BitMatrix のものをそのまま使う。行列式、階数、連立方程式、核、逆行列、余因子行列、パフィアン、特性多項式は
// det、matrix_rank、solve、solve_with_kernel、kernel、inverse、adjugate、pfaffian、hessenberg、characteristic_polynomial の
// 多重定義として置く。Matrix.hpp も BitMatrix.hpp もこのヘッダを読まないので、
// Matrix<ZMod<2>> を使うときはこのヘッダを include する (Matrix.hpp だけを読んで Matrix<ZMod<2>> を使うと、主のテンプレートの
// static_assert で止まる)。
template <class X> struct Matrix;
template <> struct Matrix<ZMod<2>> {
 using T= ZMod<2>;
 using u64= unsigned long long;
private:
 BitMatrix bm;
 // BitMatrix で作った行列をそのまま持つ (写しは語の列の入れ替えだけで済む)。
 explicit Matrix(BitMatrix&& b): bm(std::move(b)) {}
 static bool bit_at(const u64* p, int j) { return *p >> (j & 63) & 1; }
public:
 class Ref;
 class ConstRef;
 // 行 i の bit の読み出しの代理。読み書きのメンバを && 付きにしてあるので、auto x = a[i][j]; x = 1; のようには使えない。
 class ConstRef {
  const u64* p;
  int j;
  bool rd() const { return bit_at(p, j); }
 public:
  ConstRef(const u64* p, int j): p(p), j(j) {}
  operator T() const && { return T(int(rd())); }
  operator bool() const && { return rd(); }
  ConstRef& operator=(const ConstRef&)&& = delete;
  // ZMod<2> の要素と同じ式で同じ値になる +、-、*。代理どうし、代理と ZMod<2>、ZMod<2> と代理、整数 (bool を含む) と代理。
  T operator-() const && { return T(int(rd())); }  // GF(2) では -x = x
  T operator+(const Ref& r) const &&;
  T operator+(const ConstRef& r) const && { return T(int(rd()) + int(r.rd())); }
  T operator+(const T& v) const && { return T(int(rd()) + int(v.val())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  T operator+(I v) const && { return T(int(rd()) + (int(v) & 1)); }
  T operator-(const Ref& r) const &&;
  T operator-(const ConstRef& r) const && { return T(int(rd()) - int(r.rd())); }
  T operator-(const T& v) const && { return T(int(rd()) - int(v.val())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  T operator-(I v) const && { return T(int(rd()) - (int(v) & 1)); }
  T operator*(const Ref& r) const &&;
  T operator*(const ConstRef& r) const && { return T(int(rd()) * int(r.rd())); }
  T operator*(const T& v) const && { return T(int(rd()) * int(v.val())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  T operator*(I v) const && { return T(int(rd()) * (int(v) & 1)); }
  friend T operator+(const T& v, const ConstRef& r) { return T(int(v.val()) + int(r.rd())); }
  friend T operator-(const T& v, const ConstRef& r) { return T(int(v.val()) - int(r.rd())); }
  friend T operator*(const T& v, const ConstRef& r) { return T(int(v.val()) * int(r.rd())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  friend T operator+(I v, const ConstRef& r) { return T((int(v) & 1) + int(r.rd())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  friend T operator-(I v, const ConstRef& r) { return T((int(v) & 1) - int(r.rd())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  friend T operator*(I v, const ConstRef& r) { return T((int(v) & 1) * int(r.rd())); }
  friend class Ref;
 };
 class Ref {
  u64* p;
  int j;
  bool rd() const { return bit_at(p, j); }
  void put(bool v) {
   const u64 b= u64(1) << (j & 63);
   *p= v ? *p | b : *p & ~b;
  }
  void xorb(bool v) {
   if(v) *p^= u64(1) << (j & 63);
  }
 public:
  Ref(u64* p, int j): p(p), j(j) {}
  Ref& operator=(const Ref& r) && { put(r.rd()); return *this; }
  Ref& operator=(const ConstRef& r) && { put(r.rd()); return *this; }
  Ref& operator=(bool v) && { put(v); return *this; }
  Ref& operator=(const T& v) && { put(v.val() & 1); return *this; }
  template <class I, std::enable_if_t<std::is_integral_v<I> && !std::is_same_v<I, bool>, int> = 0>
  Ref& operator=(I v) && { put(v & 1); return *this; }
  Ref& operator+=(const Ref& r) && { xorb(r.rd()); return *this; }
  Ref& operator+=(const ConstRef& r) && { xorb(r.rd()); return *this; }
  Ref& operator+=(bool v) && { xorb(v); return *this; }
  Ref& operator+=(const T& v) && { xorb(v.val() & 1); return *this; }
  template <class I, std::enable_if_t<std::is_integral_v<I> && !std::is_same_v<I, bool>, int> = 0>
  Ref& operator+=(I v) && { xorb(v & 1); return *this; }
  Ref& operator-=(const Ref& r) && { xorb(r.rd()); return *this; }
  Ref& operator-=(const ConstRef& r) && { xorb(r.rd()); return *this; }
  Ref& operator-=(bool v) && { xorb(v); return *this; }
  Ref& operator-=(const T& v) && { xorb(v.val() & 1); return *this; }
  template <class I, std::enable_if_t<std::is_integral_v<I> && !std::is_same_v<I, bool>, int> = 0>
  Ref& operator-=(I v) && { xorb(v & 1); return *this; }
  operator T() const && { return T(int(rd())); }
  operator bool() const && { return rd(); }
  // ZMod<2> の要素と同じ式で同じ値になる +、-、*。代理どうし、代理と ZMod<2>、ZMod<2> と代理、整数 (bool を含む) と代理。
  T operator-() const && { return T(int(rd())); }  // GF(2) では -x = x
  T operator+(const Ref& r) const && { return T(int(rd()) + int(r.rd())); }
  T operator+(const ConstRef& r) const && { return T(int(rd()) + int(r.rd())); }
  T operator+(const T& v) const && { return T(int(rd()) + int(v.val())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  T operator+(I v) const && { return T(int(rd()) + (int(v) & 1)); }
  T operator-(const Ref& r) const && { return T(int(rd()) - int(r.rd())); }
  T operator-(const ConstRef& r) const && { return T(int(rd()) - int(r.rd())); }
  T operator-(const T& v) const && { return T(int(rd()) - int(v.val())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  T operator-(I v) const && { return T(int(rd()) - (int(v) & 1)); }
  T operator*(const Ref& r) const && { return T(int(rd()) * int(r.rd())); }
  T operator*(const ConstRef& r) const && { return T(int(rd()) * int(r.rd())); }
  T operator*(const T& v) const && { return T(int(rd()) * int(v.val())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  T operator*(I v) const && { return T(int(rd()) * (int(v) & 1)); }
  friend T operator+(const T& v, const Ref& r) { return T(int(v.val()) + int(r.rd())); }
  friend T operator-(const T& v, const Ref& r) { return T(int(v.val()) - int(r.rd())); }
  friend T operator*(const T& v, const Ref& r) { return T(int(v.val()) * int(r.rd())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  friend T operator+(I v, const Ref& r) { return T((int(v) & 1) + int(r.rd())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  friend T operator-(I v, const Ref& r) { return T((int(v) & 1) - int(r.rd())); }
  template <class I, std::enable_if_t<std::is_integral_v<I>, int> = 0>
  friend T operator*(I v, const Ref& r) { return T((int(v) & 1) * int(r.rd())); }
  friend class ConstRef;
 };
 // ConstRef を受ける演算のうち Ref を読むものは、Ref がこの後ろで定義されるので、本体を後ろに置く。
 class RowRef {
  u64* p;
 public:
  explicit RowRef(u64* p): p(p) {}
  Ref operator[](int j) && { return Ref(p + (j >> 6), j); }
 };
 class ConstRowRef {
  const u64* p;
 public:
  explicit ConstRowRef(const u64* p): p(p) {}
  ConstRef operator[](int j) && { return ConstRef(p + (j >> 6), j); }
 };
public:
 Matrix()= default;
 Matrix(int h, int w): bm(h, w) {}
 Matrix(int h, int w, const T& v): bm(h, w) {
  if(!(v.val() & 1)) return;
  const int W= bm.words();
  if(!W) return;
  const int last= bm.width() & 63;
  const u64 mask= last ? (u64(1) << last) - 1 : ~u64(0);
  for(int i= 0; i < h; ++i) {
   u64* r= bm.row_words(i);
   for(int q= 0; q < W; ++q) r[q]= ~u64(0);
   r[W - 1]&= mask;
  }
 }
 Matrix(const std::vector<std::vector<T>>& v): bm(v.size(), v.empty() ? 0 : v[0].size()) {
  for(int i= 0; i < bm.height(); ++i) {
   assert((int)v[i].size() == bm.width());
   for(int j= 0; j < bm.width(); ++j)
    if(v[i][j].val() & 1) bm.set(i, j);
  }
 }
 Matrix(std::initializer_list<std::initializer_list<T>> v): bm(v.size(), v.size() ? (int)v.begin()->size() : 0) {
  int i= 0;
  for(const auto& row: v) {
   assert((int)row.size() == bm.width());
   int j= 0;
   for(const T& x: row) {
    if(x.val() & 1) bm.set(i, j);
    ++j;
   }
   ++i;
  }
 }
 // 各行を '0' と '1' の文字列で与える (BitMatrix の口)。行列の転置を作る transposed_from も BitMatrix の口を使う。
 explicit Matrix(const std::vector<std::string>& s): bm(s) {}
 static Matrix transposed_from(const std::vector<std::string>& s) { return Matrix(BitMatrix::transposed_from(s)); }
 static Matrix identity(int n) { return Matrix(BitMatrix::identity(n)); }
 int height() const { return bm.height(); }
 int width() const { return bm.width(); }
 int words() const { return bm.words(); }
 u64* row_words(int i) { return bm.row_words(i); }
 const u64* row_words(int i) const { return bm.row_words(i); }
 RowRef operator[](int i) { return RowRef(bm.row_words(i)); }
 ConstRowRef operator[](int i) const { return ConstRowRef(bm.row_words(i)); }
 bool get(int i, int j) const { return bm.get(i, j); }
 void set(int i, int j, bool v= true) { bm.set(i, j, v); }
 void flip(int i, int j) { bm.flip(i, j); }
 std::vector<std::string> to_strings() const { return bm.to_strings(); }
 Matrix& operator+=(const Matrix& r) { bm+= r.bm; return *this; }
 // GF(2) では引き算も足し算と同じ (XOR)。
 Matrix& operator-=(const Matrix& r) { bm+= r.bm; return *this; }
 Matrix& operator*=(const T& c) {
  if(!(c.val() & 1)) bm= BitMatrix(height(), width());
  return *this;
 }
 friend Matrix operator+(Matrix l, const Matrix& r) { return l+= r; }
 friend Matrix operator-(Matrix l, const Matrix& r) { return l-= r; }
 friend Matrix operator*(Matrix l, const T& c) { return l*= c; }
 friend Matrix operator*(const T& c, Matrix r) { return r*= c; }
 friend Matrix operator*(const Matrix& l, const Matrix& r) { return Matrix(l.bm * r.bm); }
 Matrix& operator*=(const Matrix& r) { return *this= *this * r; }
 friend std::vector<T> operator*(const Matrix& l, const std::vector<T>& v) {
  assert(l.width() == (int)v.size());
  std::vector<int> x(v.size());
  for(int j= 0; j < (int)v.size(); ++j) x[j]= v[j].val() & 1;
  const std::vector<int> y= l.bm * x;
  std::vector<T> r(y.size());
  for(int i= 0; i < (int)y.size(); ++i) r[i]= T(y[i]);
  return r;
 }
 Matrix pow(uint64_t k) const { return Matrix(bm.pow(k)); }
 Matrix transpose() const { return Matrix(bm.transpose()); }
 Matrix submatrix(const std::vector<int>& rows, const std::vector<int>& cols) const {
  Matrix r((int)rows.size(), (int)cols.size());
  for(int i= 0; i < (int)rows.size(); ++i)
   for(int j= 0; j < (int)cols.size(); ++j)
    if(bm.get(rows[i], cols[j])) r.bm.set(i, j);
  return r;
 }
 Matrix submatrix_rm(std::vector<int> rows, std::vector<int> cols) const {
  std::sort(rows.begin(), rows.end()), rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
  std::sort(cols.begin(), cols.end()), cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
  std::vector<int> rs, cs;
  for(int i= 0, j= 0; i < height(); ++i) {
   if(j < (int)rows.size() && rows[j] == i) ++j;
   else rs.push_back(i);
  }
  for(int i= 0, j= 0; i < width(); ++i) {
   if(j < (int)cols.size() && cols[j] == i) ++j;
   else cs.push_back(i);
  }
  return submatrix(rs, cs);
 }
 friend bool operator==(const Matrix& l, const Matrix& r) { return l.bm == r.bm; }
 friend bool operator!=(const Matrix& l, const Matrix& r) { return !(l == r); }
 // 行列式、階数、連立方程式、核、逆行列は自由関数 (下) から読む。
 friend T det(Matrix a);
 friend int matrix_rank(Matrix a);
 friend std::optional<std::vector<T>> solve(const Matrix& a, const std::vector<T>& b);
 friend std::optional<std::pair<std::vector<T>, Matrix>> solve_with_kernel(const Matrix& a, const std::vector<T>& b);
 friend Matrix kernel(const Matrix& a);
 friend std::optional<Matrix> inverse(Matrix a);
 friend Matrix hessenberg(Matrix a);
};
// クラスの中で後ろに置いた代理どうしの演算。
inline ZMod<2> Matrix<ZMod<2>>::ConstRef::operator+(const Ref& r) const && { return T(int(rd()) + int(r.rd())); }
inline ZMod<2> Matrix<ZMod<2>>::ConstRef::operator-(const Ref& r) const && { return T(int(rd()) - int(r.rd())); }
inline ZMod<2> Matrix<ZMod<2>>::ConstRef::operator*(const Ref& r) const && { return T(int(rd()) * int(r.rd())); }
// neo/algo/compute/linalg/ の自由関数と同じ名前と形で、Matrix<ZMod<2>> を受ける多重定義。中は BitMatrix の
// det、rank、solve、solve_with_kernel、kernel、inverse を呼ぶ。汎用の template よりこちらが選ばれる。
inline ZMod<2> det(Matrix<ZMod<2>> a) {
 assert(a.height() == a.width());
 return ZMod<2>(a.bm.det());
}
inline int matrix_rank(Matrix<ZMod<2>> a) { return a.bm.rank(); }
inline std::optional<std::vector<ZMod<2>>> solve(const Matrix<ZMod<2>>& a, const std::vector<ZMod<2>>& b) {
 assert((int)b.size() == a.height());
 std::vector<int> bi(b.size());
 for(int i= 0; i < (int)b.size(); ++i) bi[i]= b[i].val() & 1;
 const auto r= a.bm.solve(bi);
 if(!r) return std::nullopt;
 std::vector<ZMod<2>> x(r->size());
 for(int i= 0; i < (int)r->size(); ++i) x[i]= ZMod<2>((*r)[i]);
 return x;
}
inline std::optional<std::pair<std::vector<ZMod<2>>, Matrix<ZMod<2>>>> solve_with_kernel(const Matrix<ZMod<2>>& a, const std::vector<ZMod<2>>& b) {
 assert((int)b.size() == a.height());
 std::vector<int> bi(b.size());
 for(int i= 0; i < (int)b.size(); ++i) bi[i]= b[i].val() & 1;
 auto r= a.bm.solve_with_kernel(bi);
 if(!r) return std::nullopt;
 std::vector<ZMod<2>> x(r->first.size());
 for(int i= 0; i < (int)r->first.size(); ++i) x[i]= ZMod<2>(r->first[i]);
 return std::pair{std::move(x), Matrix<ZMod<2>>(std::move(r->second))};
}
inline Matrix<ZMod<2>> kernel(const Matrix<ZMod<2>>& a) { return Matrix<ZMod<2>>(a.bm.kernel()); }
inline std::optional<Matrix<ZMod<2>>> inverse(Matrix<ZMod<2>> a) {
 assert(a.height() == a.width());
 auto r= a.bm.inverse();
 if(!r) return std::nullopt;
 return Matrix<ZMod<2>>(std::move(*r));
}
// 正則なら行列式が 1 なので逆行列。階数が n - 1 なら、A x = 0 と y^T A = 0 の 0 でない解で x y^T (係数は 1 しかない)。
inline Matrix<ZMod<2>> adjugate(const Matrix<ZMod<2>>& a) {
 const int n= a.height();
 if(auto r= inverse(a)) return *std::move(r);
 Matrix<ZMod<2>> c(n, n);
 const auto x= kernel(a);  // 基底は行に並ぶ
 if(x.height() != 1) return c;
 const auto y= kernel(a.transpose());
 for(int i= 0; i < n; ++i)
  if(x[0][i])
   for(int j= 0; j < n; ++j) c[i][j]= y[0][j];
 return c;
}
// Pf(A)^2 = det(A) で、GF(2) では x^2 = x なので行列式と同じ。
inline ZMod<2> pfaffian(Matrix<ZMod<2>> a) { return det(std::move(a)); }
// 相似変換で上 Hessenberg 形に直す。行は XOR でまとめて引き、列の操作は「消した行の集まりと行の共通の bit の数の偶奇」で足す。O(n^3 / 64)。
inline Matrix<ZMod<2>> hessenberg(Matrix<ZMod<2>> a) {
 using u64= unsigned long long;
 const int n= a.height(), W= a.bm.words();
 assert(n == a.width());
 std::vector<u64> f(W);
 for(int k= 0; k + 2 < n; ++k) {
  int p= k + 1;
  while(p < n && !a.bm.get(p, k)) ++p;
  if(p == n) continue;
  if(p != k + 1) {
   std::swap_ranges(a.bm.row_words(p), a.bm.row_words(p) + W, a.bm.row_words(k + 1));
   for(int i= 0; i < n; ++i)
    if(a.bm.get(i, p) != a.bm.get(i, k + 1)) a.bm.flip(i, p), a.bm.flip(i, k + 1);
  }
  std::fill(f.begin(), f.end(), 0);
  const u64* r= a.bm.row_words(k + 1);
  for(int i= k + 2; i < n; ++i)
   if(a.bm.get(i, k)) {
    u64* x= a.bm.row_words(i);
    for(int w= k >> 6; w < W; ++w) x[w]^= r[w];
    f[i >> 6]|= u64(1) << (i & 63);
   }
  for(int i= 0; i < n; ++i) {
   const u64* x= a.bm.row_words(i);
   u64 s= 0;
   for(int w= (k + 2) >> 6; w < W; ++w) s^= x[w] & f[w];
   if(__builtin_parityll(s)) a.bm.flip(i, k + 1);
  }
 }
 return a;
}
// det(xI - A) の係数 p_0, ..., p_n。Hessenberg 形に直し、左上 k × k の特性多項式を漸化式で求める。O(n^3 / 64)。
inline std::vector<ZMod<2>> characteristic_polynomial(Matrix<ZMod<2>> a) {
 using u64= unsigned long long;
 const Matrix<ZMod<2>> h= hessenberg(std::move(a));
 const int n= h.height(), W= (n >> 6) + 1;
 std::vector<u64> P(std::size_t(n + 1) * W);
 P[0]= 1;
 for(int k= 0; k < n; ++k) {
  u64 *q= &P[std::size_t(k + 1) * W], c= 0;
  const u64* p= q - W;
  for(int w= 0; w < W; ++w) q[w]= p[w] << 1 | c, c= p[w] >> 63;
  for(int i= k; i >= 0; --i) {  // t = H[i + 1][i] ... H[k][k - 1] が 1 のあいだ
   if(h[i][k])
    for(int w= 0; w < W; ++w) q[w]^= P[std::size_t(i) * W + w];
   if(i && !h[i][i - 1]) break;
  }
 }
 std::vector<ZMod<2>> r(n + 1);
 for(int i= 0; i <= n; ++i) r[i]= ZMod<2>(P[std::size_t(n) * W + (i >> 6)] >> (i & 63) & 1);
 return r;
}
