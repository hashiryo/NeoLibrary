#pragma once
#include <cassert>
#include <utility>
#include <vector>
// パス上の重みつきマッチングの、サイズごとの最大重みをまとめて求める。列の要素から隣り合わないように選ぶ問題と、
// 交わらない部分配列を選ぶ問題は、どちらもこの形に帰着できる。
// - path_matching(w): 辺の重みが w の道 (w.size() + 1 頂点) で、k 辺のマッチングの重みの最大を k = 0..(m + 1) / 2 で返す。
//   辺 i は頂点 i と i + 1 を結ぶので、隣り合う 2 要素は同時に選べない。列の要素を「隣り合わないように k 個選ぶ」和の
//   最大は、この関数に列をそのまま渡せばよい (辺の重みが列の要素)。
// - max_sum_disjoint_subarrays(a): 列 a から交わらない空でない k 個の部分配列を選ぶ和の最大を k = 0..n で返す。
// どちらも、いまの列で隣り合う 2 つの組のうち値が最大のものを選び、答えに足して両隣と合わせて 1 つに戻す操作を繰り返す。
// 戻すときに値を left + right - picked にするので、次にその組を選ぶと「両隣を選び直して picked を外す」操作になる。
// 選んだ値は降順に並び、k 回の累積和がちょうど k 個のときの最大になる (パス上の重みつきマッチングの増加路の定理)。
// 優先度付きキューと双方向連結リストで O(m log m)。
// 部分配列の形は、株価 P (P_0 = 0、P_{i+1} = P_i + a_i) の頂点重みつきパス
// (P_0, -P_1, P_1, -P_2, ..., P_{n-1}, -P_n) のマッチングに帰着する。このパスの辺の重みは
// (-a_0, 0, -a_1, 0, ..., -a_{n-1}) になり、サイズ n - k のマッチングの重み + ∑a が、ちょうど k 個の部分配列の
// 和の最大になる (AtCoder のアルゴリズム講座の「パス上のマッチングとその応用」の帰着)。
// T は符号つきの整数で、途中の和 (候補の値と累積和) が T に収まることが前提。
// k を 1 つだけ聞く形は、その k 回で打ち切る (部分配列の形は n - k 回で打ち切る)。
namespace path_matching_internal {
// (値, 節点) の最大ヒープ。値が同じなら節点の番号の小さいほうを先にする。消した節点は呼ぶ側の alive で見て飛ばす
// (遅延削除)。節点は生きている間に高々 1 回だけ積まれ、値の更新は選ばれた直後の 1 回だけなので、古い値の入った
// 重複した entry は残らない。
template <class T> class MaxHeap {
 public:
  // val[i] を節点 i の値として積む。下から順に sift down するので O(n)。
  void build(const std::vector<T>& val, int n) {
   key.assign(val.begin(), val.begin() + n);
   id.resize(n);
   for(int i= 0; i < n; ++i) id[i]= i;
   sz= n;
   for(int p= n / 2; p--;) sift_down(p);
  }
  [[gnu::always_inline]] bool empty() const { return sz == 0; }
  [[gnu::always_inline]] T top_key() const { return key[0]; }
  [[gnu::always_inline]] int top_id() const { return id[0]; }
  void push(T v, int i) {
   int p= sz++;
   key.push_back(v), id.push_back(i);
   while(p > 0) {
    const int q= (p - 1) >> 1;
    if(!better(p, q)) break;
    swap_at(p, q), p= q;
   }
  }
  // 根を消す。empty でないことを確かめてから呼ぶ。
  void pop() {
   if(--sz > 0) key[0]= key[sz], id[0]= id[sz];
   key.pop_back(), id.pop_back();
   if(sz > 0) sift_down(0);
  }
 private:
  std::vector<T> key;
  std::vector<int> id;
  int sz= 0;
  [[gnu::always_inline]] bool better(int p, int q) const { return key[p] > key[q] || (key[p] == key[q] && id[p] < id[q]); }
  [[gnu::always_inline]] void swap_at(int p, int q) {
   const T t= key[p];
   key[p]= key[q], key[q]= t;
   const int u= id[p];
   id[p]= id[q], id[q]= u;
  }
  void sift_down(int p) {
   for(;;) {
    const int l= 2 * p + 1;
    if(l >= sz) break;
    const int q= (l + 1 < sz && better(l + 1, l)) ? l + 1 : l;
    if(!better(q, p)) break;
    swap_at(p, q), p= q;
   }
  }
};
// 道の辺の重み w で、k = 0..limit の k 辺マッチングの最大重みの累積和を返す。limit は (m + 1) / 2 以下。
template <class T> std::vector<T> run(std::vector<T> w, int limit) {
 std::vector<T> ans(limit + 1);
 if(limit == 0) return ans;
 const int m= w.size();
 std::vector<T> val= std::move(w);
 std::vector<int> prv(m), nxt(m);
 std::vector<char> alive(m, 1);
 for(int i= 0; i < m; ++i) prv[i]= i - 1, nxt[i]= i + 1;
 nxt[m - 1]= -1;
 MaxHeap<T> heap;
 heap.build(val, m);
 for(int k= 1; k <= limit; ++k) {
  while(!heap.empty() && !alive[heap.top_id()]) heap.pop();
  assert(!heap.empty());
  const T v= heap.top_key();
  const int i= heap.top_id();
  heap.pop();
  ans[k]= ans[k - 1] + v;
  const int l= prv[i], r= nxt[i];
  if(l < 0 && r < 0) {
   alive[i]= 0;
  } else if(l < 0) {
   // 左端の辺を選ぶと、右隣の辺だけが選べなくなる。戻す先が無い。
   alive[i]= 0, alive[r]= 0;
   const int rr= nxt[r];
   if(rr >= 0) prv[rr]= -1;
  } else if(r < 0) {
   alive[i]= 0, alive[l]= 0;
   const int ll= prv[l];
   if(ll >= 0) nxt[ll]= -1;
  } else {
   // 両隣と合わせて 1 つに戻す。l と r を消し、i の値は l + r - i にする。
   val[i]= val[l] + val[r] - v;
   alive[l]= 0, alive[r]= 0;
   const int ll= prv[l], rr= nxt[r];
   prv[i]= ll, nxt[i]= rr;
   if(ll >= 0) nxt[ll]= i;
   if(rr >= 0) prv[rr]= i;
   heap.push(val[i], i);
  }
 }
 return ans;
}
}  // namespace path_matching_internal
// 辺の重みが w の道で、k 辺のマッチングの重みの最大を k = 0..(w.size() + 1) / 2 で返す。w が空なら {0}。
template <class T> std::vector<T> path_matching(const std::vector<T>& w) {
 return path_matching_internal::run(w, (w.size() + 1) / 2);
}
// k 辺のマッチングの重みの最大。0 <= k <= (w.size() + 1) / 2。
template <class T> T path_matching(const std::vector<T>& w, int k) {
 assert(0 <= k && k <= (int)(w.size() + 1) / 2);
 return path_matching_internal::run(w, k).back();
}
// 列 a から交わらない空でない k 個の部分配列を選ぶ和の最大を、k = 0..a.size() で返す。
template <class T> std::vector<T> max_sum_disjoint_subarrays(const std::vector<T>& a) {
 const int n= a.size();
 std::vector<T> f(n + 1);
 if(n == 0) return f;
 std::vector<T> w(2 * n - 1), g;
 for(int i= 0; i < n; ++i) w[2 * i]= -a[i];
 for(int i= 0; i + 1 < n; ++i) w[2 * i + 1]= 0;
 g= path_matching_internal::run(std::move(w), n);
 T sum= 0;
 for(const T& x: a) sum+= x;
 for(int k= 0; k <= n; ++k) f[k]= g[n - k] + sum;
 return f;
}
// 交わらない空でない k 個の部分配列の和の最大。0 <= k <= a.size()。
template <class T> T max_sum_disjoint_subarrays(const std::vector<T>& a, int k) {
 const int n= a.size();
 assert(0 <= k && k <= n);
 if(n == 0) return 0;
 T sum= 0;
 for(const T& x: a) sum+= x;
 if(k == n) return sum;
 std::vector<T> w(2 * n - 1);
 for(int i= 0; i < n; ++i) w[2 * i]= -a[i];
 for(int i= 0; i + 1 < n; ++i) w[2 * i + 1]= 0;
 return path_matching_internal::run(std::move(w), n - k).back() + sum;
}
