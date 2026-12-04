#pragma once
#include <utility>
#include <vector>
// 区間並列の併合 (range parallel union-find)。位置 0..n-1 の素集合を、区間ごとまとめて併合する。
// unite(k, a, b) は、j = 0, 1, ..., k-1 のすべてについて位置 a + j と b + j を併合する (k = 0 なら何もしない)。
//
// 中身は、長さ 2^t の区間ごとの union-find をレベル t に持つ。レベル t の節点 v は区間 [v, v + 2^t) を表し、
// 節点 u と v が同じ成分なら、すべての j について位置 u + j と v + j が併合済みという意味を持つ。この意味は
// 推移的 (u と v、v と w が同じ成分なら u と w も同じ成分) なので、区間の端が 2^t の倍数に揃っていなくてもよい。
// クエリの長さ k の区間は、大きいほうから順に 2 の冪の区間に分ける (高々 popcount(k) 個)。各ブロックについて、
// 2 つのレベル t の節点が同じ成分かを先に見て、同じならその区間の位置はすべて併合済みなので降りない。
// 違えばレベル t の節点を併合してから、2 つの半分 (レベル t-1) に降りる。レベル 0 はふつうの union-find で、
// 位置どうしの併合はそこで起きる。
//
// 位置どうしが併合されるたびに、呼ぶ側へ知らせられる (f を渡す unite の版)。f は、併合したあとの根 keep と、
// 吸収された根 gone で f(keep, gone) と呼ばれる。成分ごとの値 (和など) を呼ぶ側が持つとき、根の番号に紐づけて
// 値を移せる。f は位置どうしの併合の回数 (高々 n - 1 回) だけ呼ばれる。
//
// 手間は、1 回の併合が O(α(n)) で、1 つのクエリが O(popcount(k) log n α(n))。全体では O((n + q) log n α(n))。
class RangeParallelUnionFind {
public:
 explicit RangeParallelUnionFind(int n = 0): levels_(0) {
  while((1 << levels_) <= n) ++levels_;
  par_.resize(levels_);
  for(int t= 0; t < levels_; ++t) par_[t].assign(n - (1 << t) + 1, -1);
 }
 // 位置 v の成分 (レベル 0 の根)。
 int find(int v) { return find_at(0, v); }
 bool same(int a, int b) { return find(a) == find(b); }
 // 位置 v の成分の大きさ。
 int size(int v) { return -par_[0][find(v)]; }
 // 位置 a + j と b + j (0 <= j < k) をすべて併合する。
 void unite(int k, int a, int b) {
  auto none= [](int, int) {};
  unite(k, a, b, none);
 }
 // 上の版で、位置どうしを併合するたびに、併合したあとの根 keep と吸収された根 gone で f(keep, gone) を呼ぶ。
 // f は根の番号だけを見るので、呼ぶ側の値は根に紐づけて持つ。
 template <class F> void unite(int k, int a, int b, F&& f) {
  int done= 0;
  while(done < k) {
   int t= 31 - __builtin_clz(unsigned(k - done));
   merge_blocks(t, a + done, b + done, f);
   done+= 1 << t;
  }
 }
private:
 int levels_;
 std::vector<std::vector<int>> par_;  // par_[t][v] は -大きさ (根) か親。レベル t は長さ 2^t の区間
 int find_at(int t, int v) {
  std::vector<int>& p= par_[t];
  int r= v;
  while(p[r] >= 0) r= p[r];
  while(v != r) {
   const int u= p[v];
   p[v]= r, v= u;
  }
  return r;
 }
 // レベル t の節点を併合する。根どうしの併合だけでは位置の併合を意味しないので、境界のない位置の併合は
 // レベル 0 まで降りて行う (同じ成分の所は降りない)。
 template <class F> void merge_blocks(int t, int a, int b, F& f) {
  std::vector<int>& p= par_[t];
  int ra= find_at(t, a), rb= find_at(t, b);
  if(ra == rb) return;
  if(t == 0) {
   if(p[ra] > p[rb]) std::swap(ra, rb);  // p[根] は -大きさ
   p[ra]+= p[rb], p[rb]= ra;
   f(ra, rb);
   return;
  }
  if(p[ra] > p[rb]) std::swap(ra, rb);
  p[ra]+= p[rb], p[rb]= ra;
  const int half= 1 << (t - 1);
  merge_blocks(t - 1, a, b, f);
  merge_blocks(t - 1, a + half, b + half, f);
 }
};
