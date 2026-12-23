#pragma once
#include <algorithm>
#include <bit>
#include <numeric>
#include <utility>
#include <vector>
// 区間並列の併合 (range parallel union-find)。位置 0..n-1 の素集合を、区間ごとまとめて併合する。
// unite(k, a, b) は、j = 0, 1, ..., k-1 のすべてについて位置 a + j と b + j を併合する (k = 0 なら何もしない)。
//
// 段 h に、長さ 8^h の区間どうしの union-find を持つ。段 h の節点 v は区間 [v, v + 8^h) を表し、節点 u と v が同じ成分なら、
// すべての j について位置 u + j と v + j が併合済みという意味を持つ。この関係は推移的なので、区間の端が 8^h の倍数に揃っていなくてもよい。
// 長さ k の併合は、k 以下でいちばん長い 8^h の区間を端から並べて覆う。最後の 1 つは右端に合わせて重ねるので、多くて 8 個で済む。
// 区間どうしは、段 h で同じ成分なら併合済みなので降りない。違えば段 h で併合してから、8 等分した区間を段 h - 1 で併合する。段 0 はふつうの union-find。
// 段の配列は、その長さの区間が初めて要るときに作る。全部の位置が 1 つの成分になったら、あとの併合は何もしない。
//
// 長さ k の併合のあと、位置 min(a, b) から max(a, b) + k の手前までの成分の列は、周期 |a - b| を持つ。長い併合では、周期 p の分かっている範囲を 8 個まで覚えておく。
// 新しい併合の組のうち、両方がその範囲に入るものは、p が |a - b| を割り切れば併合済みで、割り切らなければ p 組だけ併合すれば足りる。
// どちらでも、2 つの範囲の重なりは周期の和以上の長さがあるので、合わせた範囲は 2 つの周期の最大公約数を周期に持つ (Fine と Wilf)。
//
// 位置どうしが併合されるたびに、呼ぶ側へ知らせられる (f を渡す unite の版)。f は、併合したあとの根 keep と、吸収された根 gone で f(keep, gone) と呼ばれる。
// 成分ごとの値 (和など) を呼ぶ側が持つとき、根の番号に紐づけて値を移せる。f は位置どうしの併合の回数 (高々 n - 1 回) だけ呼ばれる。
//
// 全体の手間は O((n log n + q) α(n))。
class RangeParallelUnionFind {
 int n_, parts_;                   // 位置の数と、成分の数
 std::vector<std::vector<int>> p_;  // p_[h][v] は、根なら -大きさ、ほかは親
 static int root(int* p, int v) {
  while(p[v] >= 0) {
   const int u= p[v];
   if(p[u] < 0) return u;
   v= p[v]= p[u];
  }
  return v;
 }
 // 併合したら true。x は併合したあとの根、y は吸収された根になる。
 static bool join(int* p, int& x, int& y) {
  x= root(p, x), y= root(p, y);
  if(x == y) return false;
  if(p[x] > p[y]) std::swap(x, y);
  p[x]+= p[y], p[y]= x;
  return true;
 }
 template <class F> void points(int k, int a, int b, F& f) {
  int* const p= p_[0].data();
  for(int i= 0; i < k; ++i)
   if(int x= a + i, y= b + i; join(p, x, y)) --parts_, f(x, y);
 }
 template <class F> void blocks(int h, int a, int b, F& f) {
  if(int x= a, y= b; !join(p_[h].data(), x, y)) return;
  if(h == 1) return points(8, a, b, f);
  for(int i= 0, w= 1 << (3 * h - 3); i < 8; ++i) blocks(h - 1, a + i * w, b + i * w, f);
 }
 template <class F> void span(int k, int a, int b, F& f) {
  if(k < 8) return points(k, a, b, f);
  const int h= (std::bit_width(unsigned(k)) - 1) / 3, w= 1 << (3 * h);
  while(int(p_.size()) <= h) p_.emplace_back(n_ - (1 << (3 * p_.size())) + 1, -1);
  for(int i= 0; i < k - w; i+= w) blocks(h, a + i, b + i, f);
  blocks(h, a + k - w, b + k - w, f);
 }
 struct Period {
  int l= 0, r= 0, p= 1;  // [l, r) の成分の列は周期 p を持つ
 } known_[8];
public:
 explicit RangeParallelUnionFind(int n= 0): n_(n), parts_(n), p_(1, std::vector<int>(n, -1)) {}
 // 位置 v の成分の代表。
 int find(int v) { return root(p_[0].data(), v); }
 bool same(int a, int b) { return find(a) == find(b); }
 // 位置 v の成分の大きさ。
 int size(int v) { return -p_[0][find(v)]; }
 // 位置 a + j と b + j (0 <= j < k) をすべて併合する。
 void unite(int k, int a, int b) {
  auto none= [](int, int) {};
  unite(k, a, b, none);
 }
 // 上の版で、位置どうしを併合するたびに、併合したあとの根 keep と吸収された根 gone で f(keep, gone) を呼ぶ。
 // f は根の番号だけを見るので、呼ぶ側の値は根に紐づけて持つ。
 template <class F> void unite(int k, int a, int b, F&& f) {
  if(parts_ <= 1 || a == b) return;
  if(k < 128) return span(k, a, b, f);
  const int l= std::min(a, b), d= std::max(a, b) - l, r= l + d + k;
  for(auto& [x, y, p]: known_) {
   const int s= std::max(0, x - l), e= k - std::max(0, r - y), need= d % p ? p : 0;  // 両方が範囲に入る組は s <= j < e
   if(e - s <= need) continue;
   span(s + need, a, b, f), span(k - e, a + e, b + e, f);
   x= std::min(x, l), y= std::max(y, r), p= std::gcd(p, d);
   return;
  }
  span(k, a, b, f);
  // 組のいちばん少ない範囲と入れ替える。
  Period& z= *std::min_element(known_, known_ + 8, [](const Period& x, const Period& y) { return x.r - x.l - x.p < y.r - y.l - y.p; });
  if(k > z.r - z.l - z.p) z= {l, r, d};
 }
};
