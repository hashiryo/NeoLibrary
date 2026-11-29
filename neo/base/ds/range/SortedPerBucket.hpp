#pragma once
#include <algorithm>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>
// 平方分割で、1 つの列に区間の chmin、chmax、加算、和、個数を行う。列を B 個ずつのバケットに分け、バケットごとに
// 遅延 (add、lb、ub) と、値を並べた sorted とその累積 acc を持つ。バケット全体への chmin、chmax、加算は遅延の
// 更新だけで済ませ、端の半端なバケットだけ eval して直に書き換えて作り直す。1 回の操作は O(B + n / B)、構築は
// O(n log B)。値は clamp(a[i], lb, ub) + add として持ち、lb と ub の番兵は numeric_limits<T>::max() / 2。
// 和は T で計算するので、値と、バケットの和と全体の和が T に収まること。今の Library の SortedPerBucket を写したもの。
template <class T, std::size_t B= 700> class SortedPerBucket {
 static constexpr T INF= std::numeric_limits<T>::max() / 2;
 struct Dat {
  const std::size_t n;
  T a[B], sorted[B], acc[B + 1];
  T add, lb, ub;
  Dat(std::size_t b): n(b), a{0}, sorted{0}, acc{0}, add(0), lb(-INF), ub(INF) {}
  Dat(const T* bg, std::size_t b): n(b), a{0}, sorted{0}, acc{0}, add(0), lb(-INF), ub(INF) {
   for(std::size_t i= n; i--;) a[i]= *(bg + i);
   build();
  }
  // 遅延 (add、lb、ub) を a に畳む。遅延が無ければ false。
  [[gnu::always_inline]] bool eval() {
   if(add == 0 && lb == -INF && ub == INF) return false;
   for(std::size_t i= 0; i < n; ++i) a[i]= std::clamp(a[i], lb, ub) + add;
   add= 0, lb= -INF, ub= INF;
   return true;
  }
  [[gnu::always_inline]] void build() {
   std::copy_n(a, n, sorted), std::sort(sorted, sorted + n), std::partial_sum(sorted, sorted + n, acc + 1);
  }
  [[gnu::always_inline]] std::size_t idx(T x) const { return std::lower_bound(sorted, sorted + n, x) - sorted; }
  // x より小さい要素の数。
  [[gnu::always_inline]] std::size_t count(T x) const {
   x-= add;
   return x <= lb ? 0 : ub < x ? n : idx(x);
  }
  // バケット全体の和。
  [[gnu::always_inline]] T sum() const {
   std::size_t l= idx(lb), u= idx(ub);
   return acc[u] - acc[l] + lb * l + ub * (n - u) + add * n;
  }
  // x より小さい要素の和。
  [[gnu::always_inline]] T sum(T x) const {
   if(x-= add; x <= lb) return 0;
   if(ub < x) return sum();
   std::size_t l= idx(lb), u= idx(x);
   return acc[u] - acc[l] + lb * l + add * u;
  }
  [[gnu::always_inline]] T get(std::size_t k) const { return std::clamp(a[k], lb, ub) + add; }
 };
 const std::size_t n;
 std::vector<Dat> dat;
 // [l, r) を、丸ごと入るバケットは all、端の 1 つずつの要素は one で足し合わせる。
 template <class U, class All, class One> [[gnu::always_inline]] U prod(std::size_t l, std::size_t r, const All& all, const One& one) const {
  U ret= 0;
  if(std::size_t i= l / B, j= r / B, k= l % B, m= r % B; i < j) {
   if(k) {
    for(; k < dat[i].n; ++k) ret+= one(dat[i].get(k));
    ++i;
   }
   for(; i < j; ++i) ret+= all(dat[i]);
   for(; m--;) ret+= one(dat[j].get(m));
  } else
   for(; k < m; ++k) ret+= one(dat[i].get(k));
  return ret;
 }
 // [l, r) を、丸ごと入るバケットは all、端の 1 つずつの要素は one で書き換える。
 template <class All, class One> [[gnu::always_inline]] void update(std::size_t l, std::size_t r, const All& all, const One& one) {
  if(l >= r) return;
  if(std::size_t i= l / B, j= r / B, k= l % B, m= r % B; i < j) {
   if(k) {
    for(dat[i].eval(); k < dat[i].n; ++k) one(dat[i].a[k]);
    dat[i].build();
    ++i;
   }
   for(; i < j; ++i) all(dat[i]);
   if(m) {
    for(dat[j].eval(); m--;) one(dat[j].a[m]);
    dat[j].build();
   }
  } else {
   for(dat[i].eval(); k < m; ++k) one(dat[i].a[k]);
   dat[i].build();
  }
 }
public:
 explicit SortedPerBucket(std::size_t n): n(n) {
  for(std::size_t l= 0, r; l < n; l= r) r= std::min(l + B, n), dat.emplace_back(r - l);
 }
 explicit SortedPerBucket(const std::vector<T>& a): n(a.size()) {
  for(std::size_t l= 0, r; l < n; l= r) r= std::min(l + B, n), dat.emplace_back(a.data() + l, r - l);
 }
 // count i s.t. (l <= i < r) && (a[i] < ub)
 [[gnu::always_inline]] std::size_t count(std::size_t l, std::size_t r, T ub) const {
  return prod<std::size_t>(l, r, [&](const Dat& d) { return d.count(ub); }, [&](T x) { return x < ub; });
 }
 // count i s.t. (l <= i < r) && (lb <= a[i] < ub)
 [[gnu::always_inline]] std::size_t count(std::size_t l, std::size_t r, T lb, T ub) const { return count(l, r, ub) - count(l, r, lb); }
 // sum a[i] s.t. (l <= i < r)
 [[gnu::always_inline]] T sum(std::size_t l, std::size_t r) const {
  return prod<T>(l, r, [&](const Dat& d) { return d.sum(); }, [&](T x) { return x; });
 }
 // sum a[i] s.t. (l <= i < r) && (a[i] < ub)
 [[gnu::always_inline]] T sum(std::size_t l, std::size_t r, T ub) const {
  return prod<T>(l, r, [&](const Dat& d) { return d.sum(ub); }, [&](T x) { return x < ub ? x : 0; });
 }
 // sum a[i] s.t. (l <= i < r)  && (lb <= a[i] < ub)
 [[gnu::always_inline]] T sum(std::size_t l, std::size_t r, T lb, T ub) const { return sum(l, r, ub) - sum(l, r, lb); }
 [[gnu::always_inline]] void set(std::size_t k, T x) {
  std::size_t i= k / B, j= k % B;
  dat[i].eval();
  dat[i].a[j]= x;
  dat[i].build();
 }
 [[gnu::always_inline]] T get(std::size_t k) const { return dat[k / B].get(k % B); }
 [[gnu::always_inline]] T operator[](std::size_t k) const { return get(k); }
 [[gnu::always_inline]] void add(std::size_t l, std::size_t r, T v) {
  update(l, r, [&](Dat& d) { d.add+= v; }, [&](T& x) { x+= v; });
 }
 [[gnu::always_inline]] void chmin(std::size_t l, std::size_t r, T ub) {
  auto f= [&](Dat& d) {
   T b= ub - d.add;
   d.ub= std::min(d.ub, b), d.lb= std::min(d.lb, b);
  };
  update(l, r, f, [&](T& x) { x= std::min(x, ub); });
 }
 [[gnu::always_inline]] void chmax(std::size_t l, std::size_t r, T lb) {
  auto f= [&](Dat& d) {
   T a= lb - d.add;
   d.lb= std::max(d.lb, a), d.ub= std::max(d.ub, a);
  };
  update(l, r, f, [&](T& x) { x= std::max(x, lb); });
 }
 [[gnu::always_inline]] void chclamp(std::size_t l, std::size_t r, T lb, T ub) {
  auto f= [&](Dat& d) {
   T a= lb - d.add, b= ub - d.add;
   d.ub= std::clamp(d.ub, a, b), d.lb= std::clamp(d.lb, a, b);
  };
  update(l, r, f, [&](T& x) { x= std::clamp(x, lb, ub); });
 }
};
