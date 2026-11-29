#pragma once
#include <array>
#include <vector>
// 列 a の Cartesian 木。各頂点 i の部分木が、i の値が最小 (is_min = false なら最大) になる連続区間に対応する。
// 等しい値があるときは、添字の小さいほうを上にする。
//   CartesianTree t(a);         // a[i] が最小の頂点を根にする
//   CartesianTree t(a, false);  // a[i] が最大の頂点を根にする
//   t.children(i): (左の子, 右の子)。いない子は -1
//   t.parent(i): 親。根は -1
//   t.root(): 根。空の列なら -1
//   t.range(i): i の値が最小 (最大) になる区間 [l, r)
// 作り方は単調スタックで O(n)。今の Library の misc/CartesianTree.hpp と同じ算法で、作業の配列を
// 可変長配列から std::vector にした。
class CartesianTree {
 std::vector<std::array<int, 2>> rg, ch;
 std::vector<int> par;
 int rt= -1;
public:
 template <class Vec> CartesianTree(const Vec& a, bool is_min= true): rg(a.size()), ch(a.size(), std::array{-1, -1}), par(a.size(), -1) {
  const int n= int(a.size());
  auto comp= [&](int l, int r) { return (is_min ? a[l] < a[r] : a[l] > a[r]) || (a[l] == a[r] && l < r); };
  std::vector<int> st(n);
  int t= 0;
  for(int i= n; i--; rg[i][1]= (t ? st[t - 1] : n), st[t++]= i)
   while(t && comp(i, st[t - 1])) ch[i][1]= st[--t];
  for(int i= t= 0; i < n; rg[i][0]= (t ? st[t - 1] + 1 : 0), st[t++]= i++)
   while(t && comp(i, st[t - 1])) ch[i][0]= st[--t];
  for(int i= 0; i < n; ++i)
   for(int b= 2; b--;)
    if(ch[i][b] != -1) par[ch[i][b]]= i;
  for(int i= 0; i < n; ++i)
   if(par[i] == -1) rt= i;
 }
 [[gnu::always_inline]] std::array<int, 2> children(int i) const { return ch[i]; }
 [[gnu::always_inline]] int parent(int i) const { return par[i]; }
 int root() const { return rt; }
 [[gnu::always_inline]] std::array<int, 2> range(int i) const { return rg[i]; }
};
