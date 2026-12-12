#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/ds/tree/CentroidTree.hpp"
// 点分木の上で、頂点の値を書き換えながら、ある頂点から見た「値つきの距離の和」sum_w val(w) * dist(v, w) を答える。
//   DynamicTreeDistanceSum<W> ds(ct, es);  // ct は es から作った点分木。どちらもこの型より長く生きていること
//   ds.set(v, x);      // 頂点 v の値を x にする
//   ds.add(v, x);      // 頂点 v の値に x を足す
//   ds.sum_distance(v);  // v から見た値つきの距離の和 (long long)
//   ds.argmin_sum_distance();  // sum_w val(w) * dist(u, w) を最小にする頂点 u と最小値
// 重心 c の成分について、S_c = sum val(w)、D_c = sum val(w) dist(c, w) を持つ。v の祖先を根までたどり、
// c より下の側 (v を含む枝) は c の子 b の成分の T_b = sum val(w)、U_b = sum val(w) dist(parent(b), w) で引く。
//   ans = D_v + sum_{c: v より上の祖先} (D_c + S_c dist(v, c) - U_b - T_b dist(v, c))
// 更新は v の祖先すべての S と D、および 1 つ下の祖先 b の T と U を直す。計算量は構築 O(N log N)、
// 更新と問いが O(log N)。置き場は重心ごとに 64 bit を 4 本 (S、D、T、U) と、頂点ごとの値で、O(N) ですむ。
// argmin_sum_distance は、点分木を根から降りる。重心 c の子 b の向きの兵力 W_b が全体の半分を超える子へだけ
// 進む (超える子は高々 1 つ)。W_b は S_b に、成分 C_c の外から来る分を足したもの。外は、c の祖先 a_i ごとの殻
// C_{a_i} - C_{a_{i-1}} (a_0 = c) に分かれ、殻 i は att[a_{i-1}] の向きから入る。どの殻がどの子から入るかは
// 木の形だけで決まるので、構築のときに (c, i) から子への表 (uchild_) を求める。殻を受けない子の W_b は S_b だけで
// 決まるので、子の S の最大を重心ごとのトーナメント木で持ち、最大の子と殻を受ける子だけを見る。
template <class W = int> class DynamicTreeDistanceSum {
 static_assert(std::is_arithmetic_v<W>, "DynamicTreeDistanceSum の W は数値型 (int など) を渡す");
 const CentroidTree<W>* ct_= nullptr;
 int root_= -1, stride_= 0, maxns_= 0;
 long long neg_= 0;  // 値が負の頂点の数 (argmin_sum_distance の前提の検査用)
 std::vector<long long> s_, d_, t_, u_, val_;  // S, D, T, U と頂点ごとの値
 std::vector<int> cpos_;    // 頂点の、親の重心の子の並びの中での位置
 std::vector<int> moff_;    // 重心ごとのトーナメント木の区切り (n + 1)
 std::vector<int> mx_;      // トーナメント木。区間で S が最大の子の番号 (無ければ -1)
 std::vector<int> uchild_;  // (重心 c, 祖先の深さ i) で、殻 C_{a_i} - C_{a_{i-1}} が入る子の、c の中での殻の位置
 std::vector<int> soff_;    // 重心ごとの、殻を受ける子の並びの区切り (n + 1)
 std::vector<int> sch_;     // 殻を受ける子の並び
 std::vector<int> cslot_;   // 頂点の、親の重心の殻を受ける子の中での位置 (無ければ -1)
 mutable std::vector<long long> acc_;  // 殻を子ごとに足す作業領域 (問いのたびに使って戻す)
 // S の大きい方の子。同じなら a。
 [[gnu::always_inline]] int better(int a, int b) const {
  if (a < 0 || b < 0) return a < 0 ? b : a;
  return s_[std::size_t(b)] > s_[std::size_t(a)] ? b : a;
 }
 // 重心 c の子のうち S が最大の子。子が無ければ -1。
 [[gnu::always_inline]] int best_child(int c) const {
  const int base= moff_[std::size_t(c)];
  return moff_[std::size_t(c) + 1] == base ? -1 : mx_[std::size_t(base + 1)];
 }
 // 頂点 b の S が変わったので、親の重心のトーナメント木の b の位置から上を直す。b は根でないこと。
 void refresh(int b) {
  const int c= ct_->parent(b);
  const int base= moff_[std::size_t(c)], p= (moff_[std::size_t(c) + 1] - base) / 2;
  int j= p + cpos_[std::size_t(b)];
  while (j > 1)
   j>>= 1, mx_[std::size_t(base + j)]= better(mx_[std::size_t(base + 2 * j)], mx_[std::size_t(base + 2 * j + 1)]);
 }
 // 殻が入る子の表 (uchild_) と、殻を受ける子の並び (sch_) を作る。
 // 祖先 a の殻は att[a] の向きから入るので、a の成分 C_a の中を att[a] から幅優先で回り、
 // 各頂点 c について att[a] へ向かう最初の辺を (c, a の深さ) に書く。
 void build_shell(const std::vector<std::array<int, 3>>& es) {
  const int n= ct_->size();
  uchild_.assign(std::size_t(n) * std::size_t(stride_), -1), soff_.assign(std::size_t(n) + 1, 0), cslot_.assign(std::size_t(n), -1);
  if (n <= 0) {
   acc_.clear(), maxns_= 0;
   return;
  }
  // 原木の隣接 (向きだけでよい)。
  std::vector<int> st(std::size_t(n) + 1, 0), to(2 * es.size());
  for (const auto& e : es) ++st[std::size_t(e[0]) + 1], ++st[std::size_t(e[1]) + 1];
  for (int v= 0; v < n; ++v) st[std::size_t(v) + 1]+= st[std::size_t(v)];
  {
   std::vector<int> f(st.begin(), st.end() - 1);
   for (const auto& e : es) {
    const int a= e[0], b= e[1];
    to[std::size_t(f[a]++)]= b, to[std::size_t(f[b]++)]= a;
   }
  }
  // 重心木の行きがけ順の区間。C_a の頂点かを O(1) で見るため。
  std::vector<int> tin(std::size_t(n), 0), tout(std::size_t(n), 0), it(std::size_t(n), 0), stk;
  stk.reserve(std::size_t(n));
  int timer= 0;
  for (int r= 0; r < n; ++r) {
   if (ct_->parent(r) >= 0) continue;
   stk.push_back(r);
   while (!stk.empty()) {
    const int v= stk.back();
    if (!it[v]) tin[v]= timer++;
    const auto ch= ct_->children(v);
    if (it[v] < int(ch.size())) stk.push_back(ch[std::size_t(it[v]++)]);
    else tout[v]= timer, stk.pop_back();
   }
  }
  // a ごとに att[a] からの幅優先で、C_a の各頂点の向きを書く。合計は O(N log N)。
  std::vector<int> par(std::size_t(n), -1), q;
  q.reserve(std::size_t(n));
  for (int a= 0; a < n; ++a) {
   const int r0= ct_->attach(a);
   if (r0 < 0) continue;
   const int da= ct_->depth(a), lo= tin[std::size_t(a)], hi= tout[std::size_t(a)];
   q.clear(), par[std::size_t(r0)]= -1, q.push_back(r0);
   for (std::size_t i= 0; i < q.size(); ++i) {
    const int v= q[i];
    for (int e= st[std::size_t(v)]; e < st[std::size_t(v) + 1]; ++e) {
     const int u= to[std::size_t(e)];
     if (u == par[std::size_t(v)] || tin[std::size_t(u)] < lo || tin[std::size_t(u)] >= hi) continue;
     par[std::size_t(u)]= v, q.push_back(u);
    }
   }
   for (const int c : q) uchild_[std::size_t(c) * std::size_t(stride_) + std::size_t(ct_->depth(c) - da + 1)]= c == r0 ? -2 : par[std::size_t(c)];
  }
  // 向きを、c の子の位置に直す。子 b の取付の辺の相手がその向きなら b。直接の向き (子を通らない) は -1。
  for (int c= 0; c < n; ++c) {
   const int dep= ct_->depth(c), k= ct_->child_count(c);
   const auto ch= ct_->children(c);
   for (int i= 1; i < dep; ++i) {
    const int dir= uchild_[std::size_t(c) * std::size_t(stride_) + std::size_t(i)];
    int b= -1;
    for (int j= 0; j < k; ++j)
     if (ct_->attach(ch[std::size_t(j)]) == dir) {
      b= ch[std::size_t(j)];
      break;
     }
    uchild_[std::size_t(c) * std::size_t(stride_) + std::size_t(i)]= b;
   }
  }
  // 殻を受ける子を、重心ごとに詰めて並べ、表をその位置に直す。
  int cur= 0;
  for (int c= 0; c < n; ++c) {
   soff_[std::size_t(c)]= cur;
   const int dep= ct_->depth(c);
   int ns= 0;
   for (int i= 1; i < dep; ++i) {
    const int ch= uchild_[std::size_t(c) * std::size_t(stride_) + std::size_t(i)];
    if (ch < 0) continue;
    int sl= -1;
    for (int j= 0; j < ns; ++j)
     if (sch_[std::size_t(cur + j)] == ch) {
      sl= j;
      break;
     }
    if (sl < 0) sl= ns, sch_.push_back(ch), cslot_[std::size_t(ch)]= ns, ++ns;
    uchild_[std::size_t(c) * std::size_t(stride_) + std::size_t(i)]= sl;
   }
   cur+= ns;
  }
  soff_[std::size_t(n)]= cur;
  maxns_= 0;
  for (int c= 0; c < n; ++c) maxns_= std::max(maxns_, soff_[std::size_t(c) + 1] - soff_[std::size_t(c)]);
  acc_.assign(std::size_t(maxns_), 0);
 }
public:
 DynamicTreeDistanceSum()= default;
 DynamicTreeDistanceSum(const CentroidTree<W>& ct, const std::vector<std::array<int, 3>>& es) { build(ct, es); }
 void build(const CentroidTree<W>& ct, const std::vector<std::array<int, 3>>& es) {
  ct_= &ct;
  const int n= ct.size();
  s_.assign(std::size_t(n), 0), d_.assign(std::size_t(n), 0), t_.assign(std::size_t(n), 0), u_.assign(std::size_t(n), 0), val_.assign(std::size_t(n), 0);
  cpos_.assign(std::size_t(n), 0), moff_.assign(std::size_t(n) + 1, 0);
  neg_= 0, root_= -1, stride_= 0;
  for (int c= 0; c < n; ++c) {
   if (ct.parent(c) < 0) root_= c;
   if (ct.depth(c) > stride_) stride_= ct.depth(c);
   const int k= ct.child_count(c);
   const auto ch= ct.children(c);
   for (int i= 0; i < k; ++i) cpos_[std::size_t(ch[i])]= i;
   int p= 1;
   while (p < k) p<<= 1;
   moff_[std::size_t(c) + 1]= moff_[std::size_t(c)] + (k ? 2 * p : 0);
  }
  mx_.assign(std::size_t(moff_[std::size_t(n)]), -1);
  for (int c= 0; c < n; ++c) {
   const int k= ct.child_count(c);
   if (!k) continue;
   const int base= moff_[std::size_t(c)], p= (moff_[std::size_t(c) + 1] - base) / 2;
   const auto ch= ct.children(c);
   for (int i= 0; i < k; ++i) mx_[std::size_t(base + p + i)]= ch[i];
   for (int j= p - 1; j >= 1; --j) mx_[std::size_t(base + j)]= better(mx_[std::size_t(base + 2 * j)], mx_[std::size_t(base + 2 * j + 1)]);
  }
  build_shell(es);
 }
 [[gnu::always_inline]] int size() const { return ct_ ? ct_->size() : 0; }
 void add(int v, long long x) {
  if (!x) return;
  const long long old= val_[std::size_t(v)];
  if (old < 0) --neg_;
  val_[std::size_t(v)]= old + x;
  if (val_[std::size_t(v)] < 0) ++neg_;
  int c= v;
  for (int i= 0, dep= ct_->depth(v); i < dep; ++i, c= ct_->parent(c)) {
   s_[std::size_t(c)]+= x, d_[std::size_t(c)]+= x * (long long)ct_->dist(v, i);
   if (i + 1 < dep) {
    t_[std::size_t(c)]+= x, u_[std::size_t(c)]+= x * (long long)ct_->dist(v, i + 1);
    refresh(c);
   }
  }
 }
 void set(int v, long long x) { add(v, x - val_[std::size_t(v)]); }
 [[gnu::always_inline]] long long get(int v) const { return val_[std::size_t(v)]; }
 long long sum_distance(int v) const {
  long long ans= d_[v];
  int b= v, c= ct_->parent(v);
  for (int i= 1, dep= ct_->depth(v); i < dep; ++i, b= c, c= ct_->parent(c)) {
   const long long dc= (long long)ct_->dist(v, i);
   ans+= d_[c] + s_[c] * dc - u_[b] - t_[b] * dc;
  }
  return ans;
 }
 // sum_w val(w) * dist(u, w) を最小にする頂点 u と、その最小値。値がすべて 0 以上のときだけ使える
 // (負の値があると assert で止まる)。最小になる頂点が複数あるときは、そのうちの 1 つを返す。
 // 値がすべて 0 のときは点分木の根を返す。
 std::pair<long long, int> argmin_sum_distance() const {
  assert(ct_ && ct_->size() > 0);  // 空の木では使えない
  assert(neg_ == 0);               // 値がすべて 0 以上のときだけ使える
  const long long total= s_[std::size_t(root_)];
  int c= root_;
  for (;;) {
   const int dep= ct_->depth(c), s0= soff_[std::size_t(c)], ns= soff_[std::size_t(c) + 1] - s0;
   // 殻を、入ってくる子ごとに足す。
   if (ns) {
    int a0= c, a1= ct_->parent(c);
    for (int i= 1; i < dep; ++i, a0= a1, a1= ct_->parent(a1)) {
     const int sl= uchild_[std::size_t(c) * std::size_t(stride_) + std::size_t(i)];
     if (sl >= 0) acc_[std::size_t(sl)]+= s_[std::size_t(a1)] - s_[std::size_t(a0)];
    }
   }
   // 重い (向きの兵力が全体の半分を超える) 子。S が最大の子と、殻を受ける子だけを見ればよい。
   int nxt= -1;
   const int b= best_child(c);
   if (b >= 0) {
    long long w= s_[std::size_t(b)];
    const int sl= cslot_[std::size_t(b)];
    if (sl >= 0) w+= acc_[std::size_t(sl)];
    if (w > total - w) nxt= b;
   }
   if (nxt < 0)
    for (int sl= 0; sl < ns; ++sl) {
     const int b2= sch_[std::size_t(s0 + sl)];
     if (b2 == b) continue;
     const long long w= s_[std::size_t(b2)] + acc_[std::size_t(sl)];
     if (w > total - w) {
      nxt= b2;
      break;
     }
    }
   for (int sl= 0; sl < ns; ++sl) acc_[std::size_t(sl)]= 0;
   if (nxt < 0) break;
   c= nxt;
  }
  const long long best= sum_distance(c);
  return {best, c};
 }
};
