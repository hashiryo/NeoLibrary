#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <iterator>
#include <numeric>
#include <type_traits>
#include <vector>
#include "neo/base/core/util/mmap_alloc.hpp"
// パターンの列から作る Aho–Corasick のオートマトン。状態 0 が根で、番号は幅優先の順 (浅い順、同じ深さでは辞書順)。
// 1 つの状態の子は番号が続き、suffix link の先は自分より小さい番号になる。
// 番号の小さい状態には遷移の行 (幅は記号の種類 + 1) を持つ。行に使うのは int で 2^20 個ほどまでなので、小さいトライでは全部の状態が
// 行を持つ。残りの状態は、子の記号の集合 (64 bit) と最初の子の番号だけを持ち、子が無ければ、自分に無い記号の子を持つ状態へ
// suffix link を飛ばして進む。記号が 64 種類以上なら、集合の代わりに子の記号を二分探索する。
// 組み立ては、深さごとに、状態を通るパターンの番号を並べて持ち、次の記号で分けていく。1 文字ずつトライへ入れる形と違い、
// できた順がそのまま幅優先の順になり、リンクの先も順に読むので、大きいトライでも離れた場所を読まない。
// 一致するパターンは、パターンの番号の連結リストで持つ。同じ状態で終わる次のパターンか、最後なら suffix link の先のリストへ続く。
namespace aho_corasick_automaton_internal {
// 使う記号の集まりと、記号を欄の番号 (1 から) へ直す表。記号の値の幅が狭ければ密な表 (O(1))、広ければ昇順の列を二分探索する。
template <class symbol_t> struct Alphabet {
 static constexpr bool byte= std::is_same_v<symbol_t, char>;
 std::vector<symbol_t> alpha;  // 使う記号 (昇順。byte のときは符号なしの値の昇順)
 std::vector<int> idx;         // 記号 - lo の値 → 欄の番号、無い記号は 0
 symbol_t lo= symbol_t();
 int wide= 0;  // idx の幅。0 なら alpha を二分探索する
 template <class Seq> void build(const std::vector<Seq>& ps) {
  alpha.clear(), idx.clear(), lo= symbol_t(), wide= 0;
  if constexpr(byte) {
   std::array<bool, 256> used{};
   for(const Seq& p: ps)
    for(const auto& x: p) used[(unsigned char)x]= true;
   for(int c= 0; c < 256; ++c)
    if(used[c]) alpha.push_back((char)c);
   wide= 256, idx.assign(256, 0);
   for(std::size_t i= 0; i < alpha.size(); ++i) idx[(unsigned char)alpha[i]]= int(i) + 1;
  } else {
   for(const Seq& p: ps)
    for(const auto& x: p) alpha.push_back(symbol_t(x));
   std::sort(alpha.begin(), alpha.end()), alpha.erase(std::unique(alpha.begin(), alpha.end()), alpha.end());
   if(alpha.empty()) return;
   const long long lo64= (long long)alpha.front(), span= (long long)alpha.back() - lo64 + 1;
   if(span <= std::max<long long>(4096, 4 * (long long)alpha.size())) {
    lo= alpha.front(), wide= int(span), idx.assign(std::size_t(span), 0);
    for(std::size_t i= 0; i < alpha.size(); ++i) idx[std::size_t((long long)alpha[i] - lo64)]= int(i) + 1;
   }
  }
 }
 [[gnu::always_inline]] int column(symbol_t c) const {
  if(wide) {
   if constexpr(byte) return idx[(unsigned char)c];
   else {
    const long long i= (long long)c - (long long)lo;
    return 0 <= i && i < wide ? idx[std::size_t(i)] : 0;
   }
  }
  const auto it= std::lower_bound(alpha.begin(), alpha.end(), c);
  return it != alpha.end() && *it == c ? int(it - alpha.begin()) + 1 : 0;
 }
};
}
// 記号の型は整数 (char を含む)。パターンは文字列の列でも、記号の列の列でもよい。
template <class symbol_t> class AhoCorasickAutomaton {
 static_assert(std::is_integral_v<symbol_t>, "記号の型は整数にする");
 using u64= unsigned long long;
 template <class T> using vec= std::vector<T, alloc_internal::MmapAllocNoInit<T>>;
 static constexpr int ROWS= 1 << 20;
 struct Node {
  u64 mask;   // 子の記号の集合。wide_ なら子の数
  int first;  // 最初の子
  int skip;   // 子が無いときに次に見る状態
 };
 int n_= 0, w_= 1, rows_= 0;  // 状態の数、行の幅、行を持つ状態の数
 bool wide_= false;           // 記号が 64 種類以上
 aho_corasick_automaton_internal::Alphabet<symbol_t> ab;
 vec<int> tab, lnk, sym, head, cnt;  // sym は状態へ入る記号の欄 (wide_ のときだけ)。head は一致のリストの先頭、cnt はその長さ
 vec<Node> nd;                       // 状態 s >= rows_ の分は nd[s - rows_]
 std::vector<int> nxt, fin;          // 一致のリストの次のパターンと、パターンの終わる状態
 // 状態 s から欄 c の記号を読んだ先。
 [[gnu::always_inline]] int step(int s, int c) const {
  if(s >= rows_) [[unlikely]] {
   do {
    const Node& e= nd[s - rows_];
    if(wide_) {
     const auto b= sym.begin() + e.first, t= b + e.mask, i= std::lower_bound(b, t, c);
     if(i != t && *i == c) return int(i - sym.begin());
    } else if(e.mask >> c & 1) return e.first + std::popcount(e.mask & ((u64(1) << c) - 1));
    s= e.skip;
   } while(s >= rows_);
  }
  return tab[std::size_t(s) * w_ + c];
 }
 template <bool WIDE, class Seq> void build(const std::vector<Seq>& ps) {
  using C= std::conditional_t<WIDE, int, unsigned char>;
  const int m= int(ps.size());
  std::vector<int> at(m + 1);  // パターン i の記号は txt[at[i]..at[i + 1])
  for(int i= 0; i < m; ++i) at[i + 1]= at[i] + int(ps[i].size());
  const int cap= at[m] + 1;
  vec<C> txt(cap);
  for(int i= 0, k= 0; i < m; ++i)
   for(const auto& x: ps[i]) txt[k++]= C(ab.column(symbol_t(x)));
  rows_= std::min(cap, std::max(1, ROWS / w_));
  tab.resize(std::size_t(rows_) * w_), nd.resize(cap - rows_), lnk.resize(cap), head.resize(cap), cnt.resize(cap), sym.resize(WIDE ? cap : 0);
  nxt.resize(m), fin.resize(m), std::fill_n(tab.begin(), w_, 0), lnk[0]= 0;
  // 深さ d の状態 [lo, up) を通るパターンを cur に並べ、状態 s の分は cur[st[s - lo]..st[s - lo + 1])。次の深さの分を to と su に書く。
  std::vector<int> cur(m), to(m), st(m + 2), su(m + 2);
  std::vector<u64> key;
  std::iota(cur.begin(), cur.end(), 0), st[1]= m;
  int hi= 1;
  for(int lo= 0, d= 0; lo < hi; ++d) {
   const int up= hi;
   int out= 0;
   const auto child= [&](int l, int c) __attribute__((always_inline)) {
    if constexpr(WIDE) sym[hi]= c;
    lnk[hi]= d ? step(l, c) : 0, su[hi++ - up]= out;
   };
   for(int s= lo; s < up; ++s) {
    const int a= st[s - lo], b= st[s - lo + 1], l= lnk[s], first= hi;
    int h= d ? head[l] : -1, own= 0;
    u64 mask= 0;
    for(int j= b; j-- > a;) {  // 後ろからつなぐと、リストは番号の小さい順になる
     const int i= cur[j], p= at[i] + d;
     if(p == at[i + 1]) nxt[i]= h, h= i, fin[i]= s, ++own;
     else if constexpr(!WIDE) mask|= u64(1) << txt[p];
    }
    head[s]= h, cnt[s]= own + (d ? cnt[l] : 0);
    if constexpr(WIDE) {
     key.clear();
     for(int j= a; j < b; ++j)
      if(const int i= cur[j], p= at[i] + d; p < at[i + 1]) key.push_back(u64(txt[p]) << 32 | unsigned(i));
     if(!std::is_sorted(key.begin(), key.end())) std::sort(key.begin(), key.end());
     for(std::size_t j= 0; j < key.size(); ++j) {
      const int c= int(key[j] >> 32);
      if(!j || int(key[j - 1] >> 32) != c) child(l, c);
      to[out++]= int(unsigned(key[j]));
     }
     mask= u64(hi - first);
    } else if(mask & (mask - 1)) {
     int pos[64]= {};  // 子ごとの、to での書き込み位置
     const auto rank= [&](int c) { return std::popcount(mask & ((u64(1) << c) - 1)); };
     for(int j= a; j < b; ++j)
      if(const int i= cur[j], p= at[i] + d; p < at[i + 1]) ++pos[rank(txt[p])];
     for(u64 t= mask; t; t&= t - 1) {
      const int q= hi - first, k= pos[q];
      pos[q]= out, child(l, std::countr_zero(t)), out+= k;
     }
     for(int j= a; j < b; ++j)
      if(const int i= cur[j], p= at[i] + d; p < at[i + 1]) to[pos[rank(txt[p])]++]= i;
    } else if(mask) {
     child(l, std::countr_zero(mask));
     for(int j= a; j < b; ++j)
      if(const int i= cur[j]; at[i] + d < at[i + 1]) to[out++]= i;
    }
    if(s < rows_) {
     int* r= &tab[std::size_t(s) * w_];
     if(d) std::copy_n(&tab[std::size_t(l) * w_], w_, r);
     if constexpr(WIDE)
      for(int v= first; v < hi; ++v) r[sym[v]]= v;
     else {
      int v= first;
      for(u64 t= mask; t; t&= t - 1) r[std::countr_zero(t)]= v++;
     }
    } else {
     int k= l;
     while(k >= rows_ && !(WIDE ? nd[k - rows_].mask : nd[k - rows_].mask & ~mask)) k= nd[k - rows_].skip;
     nd[s - rows_]= {mask, first, k};
    }
   }
   su[hi - up]= out, lo= up, cur.swap(to), st.swap(su);
  }
  n_= hi;
 }
 // 一致したパターンの番号の列。size() は長さで、要素は順にだけ読める。
 class Matched {
  const int* nx;
  int h, len;
 public:
  struct iterator {
   using iterator_category= std::forward_iterator_tag;
   using value_type= int;
   using difference_type= std::ptrdiff_t;
   using pointer= const int*;
   using reference= int;
   const int* nx= nullptr;
   int i= -1;
   int operator*() const { return i; }
   iterator& operator++() { return i= nx[i], *this; }
   iterator operator++(int) {
    iterator r= *this;
    return ++*this, r;
   }
   bool operator==(const iterator& r) const { return i == r.i; }
  };
  Matched(const int* nx, int h, int len): nx(nx), h(h), len(len) {}
  iterator begin() const { return {nx, h}; }
  iterator end() const { return {nx, -1}; }
  int size() const { return len; }
  bool empty() const { return !len; }
 };
public:
 AhoCorasickAutomaton()= default;
 // ps のパターンから作る。
 template <class Seq> explicit AhoCorasickAutomaton(const std::vector<Seq>& ps) {
  ab.build(ps), w_= int(ab.alpha.size()) + 1, wide_= w_ > 64;
  if(wide_) build<true>(ps);
  else build<false>(ps);
 }
 // 状態の数
 [[gnu::always_inline]] int size() const { return n_; }
 // 根。どの列を読んでも、ここから始める。
 [[gnu::always_inline]] int initial_state() const { return 0; }
 // 状態 s から記号 c を読んだ先。パターンに c が無ければ根。
 [[gnu::always_inline]] int transition(int s, symbol_t c) const { return step(s, ab.column(c)); }
 // 状態 s の suffix link (s の表す列の真の接尾辞のうち、トライにある最長のものの状態)。根は 0 で、ほかは link(s) < s。
 [[gnu::always_inline]] int link(int s) const { return lnk[s]; }
 // i 番目のパターンの状態。
 [[gnu::always_inline]] int state(int i) const { return fin[i]; }
 // 状態 s で終わるパターンがあるか (suffix link をたどった分を含む)。
 [[gnu::always_inline]] bool is_accept(int s) const { return head[s] >= 0; }
 // s で終わるパターンの数。
 [[gnu::always_inline]] int matched_count(int s) const { return cnt[s]; }
 // s で終わるパターンの番号。長い順で、同じパターンが重複していれば、その数だけ番号の小さい順に入る。
 Matched matched(int s) const { return {nxt.data(), head[s], cnt[s]}; }
};
template <class Seq> AhoCorasickAutomaton(const std::vector<Seq>&) -> AhoCorasickAutomaton<typename Seq::value_type>;
