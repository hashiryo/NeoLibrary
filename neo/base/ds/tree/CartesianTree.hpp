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
// 作り方は単調スタックの 1 回の走査で、区間、子、親をまとめて作る。O(n)。
class CartesianTree {
 std::vector<std::array<int, 2>> rg, ch;
 std::vector<int> par;
 int rt= -1;
public:
 template <class Vec> CartesianTree(const Vec& a, bool is_min= true): rg(a.size()), ch(a.size(), std::array{-1, -1}), par(a.size(), -1) {
  const int n= int(a.size());
  std::vector<int> st(n);
  int t= 0;
  for(int i= 0; i < n; ++i) {
   int last= -1;  // 最後にポップした頂点 (i の左の子になる)
   while(t && (is_min ? a[i] < a[st[t - 1]] : a[i] > a[st[t - 1]])) last= st[--t], rg[last][1]= i;
   if(last >= 0) ch[i][0]= last, par[last]= i;
   if(t) {
    const int p= st[t - 1];
    rg[i][0]= p + 1, ch[p][1]= i, par[i]= p;
   } else rg[i][0]= 0;
   st[t++]= i;
  }
  if(n) rt= st[0];
  while(t) rg[st[--t]][1]= n;
 }
 [[gnu::always_inline]] std::array<int, 2> children(int i) const { return ch[i]; }
 [[gnu::always_inline]] int parent(int i) const { return par[i]; }
 int root() const { return rt; }
 [[gnu::always_inline]] std::array<int, 2> range(int i) const { return rg[i]; }
};
