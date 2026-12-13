#pragma once
#include <cassert>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
// 静的な列と、区間 [l, r) の問いの列をまとめて受け、問いの順に積を返す (オフライン)。列を半分に分ける分割統治で、
// 節の真ん中から左右へ積を伸ばし、真ん中をまたぐ問いはそこで 2 つの積の積として答える。またがない問いは子の節へ
// 送り、幅が 1 になるまで続ける。前計算と問いを合わせて O((N + Q) log N) 回の積で、段ごとの表を全部は持たずに
// 記憶を O(N + Q) にする。
// 積が軽いモノイドでは、問いを 1 つずつ受ける BlockDisjointSparseTable や StaticRangeProduct のほうが速い見込み。
// 積が重いモノイド (2 × 2 行列など) で、O(N log N) の表を持つ構造より記憶が軽いのが利点。
// M は using T、static T op(T, T)、static T ti() を持つ struct で渡す。空の区間 l = r の答えは ti()。
namespace offline_range_product_internal {
// 節 [l, r) と、その節に残っている問いの番号の範囲 [qb, qe) を受けて、分割統治を進める。
template <class M> struct Solver {
 using T= typename M::T;
 const std::vector<T>& a;
 const std::vector<std::pair<int, int>>& qs;
 std::vector<T>& ans;
 std::vector<T>& buf;    // 節の真ん中から左右への積。節の範囲の中でだけ使う
 std::vector<int>& ids;  // 節に残っている問いの番号。節ごとに [qb, qe) の範囲を渡す
 void solve(int l, int r, int qb, int qe) {
  const int m= l + (r - l) / 2;
  // 真ん中から左へは後ろ向きの積、右へは前向きの積を buf に作る。
  buf[m - 1]= a[m - 1];
  for(int i= m - 2; i >= l; --i) buf[i]= M::op(a[i], buf[i + 1]);
  buf[m]= a[m];
  for(int i= m + 1; i < r; ++i) buf[i]= M::op(buf[i - 1], a[i]);
  // 真ん中をまたぐ問いは、左右の積の積で答える。またがない問いは前へ詰める。
  int w= qb;
  for(int i= qb; i < qe; ++i) {
   const int id= ids[i];
   const auto [ql, qr]= qs[id];
   if(ql < m && qr > m) ans[id]= M::op(buf[ql], buf[qr - 1]);
   else ids[w++]= id;
  }
  // またがない問いは、右の端が m 以下 (左の節) か、左の端が m 以上 (右の節) のどちらか。2 つの番号を寄せて入れ替える。
  int i= qb, j= w;
  while(i < j) {
   while(i < j && qs[ids[i]].second <= m) ++i;
   while(i < j && qs[ids[j - 1]].first >= m) --j;
   if(i < j) std::swap(ids[i], ids[j - 1]);
  }
  // 子の節が幅 1 なら、残った問いはその 1 点 ([x, x + 1)) なので、a の値を書く。
  if(m - l >= 2) {
   if(i > qb) solve(l, m, qb, i);
  } else {
   for(int k= qb; k < i; ++k) ans[ids[k]]= a[l];
  }
  if(r - m >= 2) {
   if(w > i) solve(m, r, i, w);
  } else {
   for(int k= i; k < w; ++k) ans[ids[k]]= a[m];
  }
 }
};
}  // namespace offline_range_product_internal
// 列 a と、区間 [l, r) の問いの列 qs をまとめて受け、問いの順に積を返す。問いは 0 <= l <= r <= N を満たすこと。
template <class M>
std::vector<typename M::T> offline_range_product(const std::vector<typename M::T>& a, const std::vector<std::pair<int, int>>& qs) {
 static_assert(Monoid<M>, "offline_range_product の M は using T、static T op(T, T)、static T ti() を持つこと");
 using T= typename M::T;
 const int n= (int)a.size(), q= (int)qs.size();
 std::vector<T> ans(q), buf(n);
 std::vector<int> ids;
 ids.reserve(q);
 for(int id= 0; id < q; ++id) {
  const auto [ql, qr]= qs[id];
  assert(0 <= ql && ql <= qr && qr <= n);
  // 空の区間は単位元、長さ 1 の区間は a[ql] で、分割統治に送らない。
  if(ql == qr) ans[id]= M::ti();
  else if(ql + 1 == qr) ans[id]= a[ql];
  else ids.push_back(id);
 }
 if(!ids.empty()) {
  assert(n >= 2);
  offline_range_product_internal::Solver<M> s{a, qs, ans, buf, ids};
  s.solve(0, n, 0, (int)ids.size());
 }
 return ans;
}
