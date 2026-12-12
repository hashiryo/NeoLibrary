#pragma once
#include <array>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/ds/tree/LCA.hpp"
#include "neo/base/ds/tree/Tree.hpp"
// 木 (辺の重みは 0 以上の整数) の上の有効・無効の切り替えを受け、有効な 2 頂点どうしの距離の最大を返す。
//   DynamicTreeFarthestPair<W> fp(n, es);  // es は (u, v, w) の並び (0 始まり)。木であること
//   fp.set_active(v, b);  // 頂点 v を有効 (true) にするか、無効 (false) にするか
//   fp.farthest();        // 有効な頂点が無ければ -1、1 個なら 0、2 個以上なら距離の最大 (long long)
// 頂点の番号の上のセグメント木に、区間の有効な頂点の直径の端点 2 つと距離を持つ。2 つの区間を併せた集合の
// 直径の端点は、それぞれの直径の端点 4 つの中にある (木の距離は重みが 0 以上のとき三角不等式と 4 点条件を
// 満たすため)。併合は子の直径 2 つと、端点の 4 組の距離を比べるだけでよい。距離は LCA で O(1)。
// 構築は O(N log N)、更新は O(log N)、問いは O(1)。置き場はセグメント木の端点 2 本 (int) と距離 (64 bit) で
// 4 * 2^k 個ずつ (k は N 以上の最小)、根からの重みつき距離 (W) が N 個、LCA の表が O(N) ですむ。
template <class W = int> class DynamicTreeFarthestPair {
 static_assert(std::is_arithmetic_v<W>, "DynamicTreeFarthestPair の W は数値型 (int など) を渡す");
 int n_= 0, sz_= 0;
 std::vector<int> e1_, e2_;   // 区間の直径の端点。有効な頂点が無ければどちらも -1、1 個なら同じ頂点 2 つ
 std::vector<long long> ln_;  // 区間の直径の長さ。有効な頂点が無ければ -1
 std::vector<W> dep_;         // 根 0 からの重みつき距離
 LCA lca_;
 [[gnu::always_inline]] long long dist(int u, int v) const {
  const int w= lca_(u, v);
  return (long long)dep_[std::size_t(u)] + (long long)dep_[std::size_t(v)] - 2 * (long long)dep_[std::size_t(w)];
 }
 // 子の 2 つの区間を併せる。左が空なら右、右が空なら左、どちらも空でなければ子の直径 2 つと端点の 4 組から選ぶ。
 void pull(std::size_t i) {
  const std::size_t l= 2 * i, r= l + 1;
  int x= e1_[l], y= e2_[l];
  long long best= ln_[l];
  if (ln_[r] > best) best= ln_[r], x= e1_[r], y= e2_[r];
  const int a= e1_[l], b= e2_[l], c= e1_[r], d= e2_[r];
  if (a >= 0 && c >= 0) {
   long long dd= dist(a, c);
   if (dd > best) best= dd, x= a, y= c;
   dd= dist(a, d);
   if (dd > best) best= dd, x= a, y= d;
   dd= dist(b, c);
   if (dd > best) best= dd, x= b, y= c;
   dd= dist(b, d);
   if (dd > best) best= dd, x= b, y= d;
  }
  e1_[i]= x, e2_[i]= y, ln_[i]= best;
 }
public:
 DynamicTreeFarthestPair()= default;
 DynamicTreeFarthestPair(int n, const std::vector<std::array<int, 3>>& es) { build(n, es); }
 void build(int n, const std::vector<std::array<int, 3>>& es) {
  n_= n, sz_= 1;
  while (sz_ < n_) sz_<<= 1;
  const std::size_t m= 2 * std::size_t(sz_);
  e1_.assign(m, -1), e2_.assign(m, -1), ln_.assign(m, -1), dep_.assign(std::size_t(n), W(0));
  if (n_ <= 0) return;
  assert(int(es.size()) == n_ - 1);  // 木であること (辺の数が頂点数 - 1)
  // 重みつきの隣接を CSR で組み、根 0 からの重みつき距離を出す。
  std::vector<int> st(std::size_t(n_) + 1, 0);
  for (const auto& e : es) ++st[std::size_t(e[0]) + 1], ++st[std::size_t(e[1]) + 1];
  for (int v= 0; v < n_; ++v) st[std::size_t(v) + 1]+= st[std::size_t(v)];
  std::vector<int> to(2 * es.size()), par(std::size_t(n_), -2), q;
  std::vector<W> wt(2 * es.size());
  {
   std::vector<int> f(st.begin(), st.end() - 1);
   for (const auto& e : es) {
    const int a= e[0], b= e[1];
    to[std::size_t(f[a])]= b, wt[std::size_t(f[a]++)]= W(e[2]);
    to[std::size_t(f[b])]= a, wt[std::size_t(f[b]++)]= W(e[2]);
   }
  }
  q.reserve(std::size_t(n_)), par[0]= -1, q.push_back(0);
  for (std::size_t i= 0; i < q.size(); ++i) {
   const int v= q[i];
   for (int e= st[std::size_t(v)]; e < st[std::size_t(v) + 1]; ++e)
    if (to[std::size_t(e)] != par[std::size_t(v)]) {
     const int u= to[std::size_t(e)];
     par[std::size_t(u)]= v, dep_[std::size_t(u)]= W(dep_[std::size_t(v)] + wt[std::size_t(e)]), q.push_back(u);
    }
  }
  assert(int(q.size()) == n_);  // 連結であること
  // LCA は木の骨格 (Tree) から作る。作ったあと Tree は捨ててよい。
  std::vector<std::array<int, 2>> pe(es.size());
  for (std::size_t i= 0; i < es.size(); ++i) pe[i]= {es[i][0], es[i][1]};
  lca_= LCA(Tree(n_, pe, 0));
 }
 // 頂点 v の有効・無効を切り替える。
 void set_active(int v, bool b) {
  assert(0 <= v && v < n_);
  std::size_t i= std::size_t(sz_ + v);
  e1_[i]= e2_[i]= b ? v : -1, ln_[i]= b ? 0 : -1;
  while (i > 1) i>>= 1, pull(i);
 }
 // 有効な 2 頂点どうしの距離の最大。有効な頂点が無ければ -1、1 個なら 0。
 [[gnu::always_inline]] long long farthest() const { return n_ <= 0 ? -1 : ln_[1]; }
};
