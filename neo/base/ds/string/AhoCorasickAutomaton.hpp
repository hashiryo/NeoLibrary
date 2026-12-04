#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>
#include "neo/base/ds/string/aho_corasick.hpp"
// パターンの列から作る Aho–Corasick のオートマトン。状態 0 が根で、状態の番号は文字列を 0 番から順にトライへ入れたときにできる順。
// 遷移の表は幅 (使う記号の種類 + 1) で全部の状態に持ち、欄 0 はパターンに出てこない記号の行き先 (根) に使う。記号は構築のときに
// 詰めた番号へ直し、遷移は表を 1 回引くだけで、パターンに無い記号は根へ移る。トライと suffix link は、幅優先の順に頂点を
// 取り出し、子の欄を待ち行列に積んでから、空いた欄を suffix link の行で埋めて作る (aho_corasick.hpp の full と同じ形。ただし
// 遷移の表を返さないので、この型は自前で作る)。状態ごとの一致の数 (自分の分と suffix link をたどった分) は構築で求める。
// 一致したパターンの番号の列 (CSR) は、matched を初めて呼んだときに作る。is_accept と matched の長さだけを使う問題
// (a, aa, ..., a^k のような重なるパターンを持つと列の長さの合計が状態の数よりずっと大きくなる) で、列を作らずに済ませるため。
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
 using Alphabet= aho_corasick_automaton_internal::Alphabet<symbol_t>;
 int n_= 0, w_= 1;  // 状態の数、遷移の表の行の幅 (記号の種類 + 1)
 Alphabet ab;
 std::vector<int> tab, lnk, ord, off, own_off, own_lst;
 mutable std::vector<int> lst;  // matched の CSR の列 (初めて呼んだときに作る)
 mutable bool lst_built_= false;
 template <class Seq> void build(const std::vector<Seq>& ps) {
  using namespace aho_corasick_internal;
  ab.build(ps);
  w_= int(ab.alpha.size()) + 1;
  std::size_t total= 0;
  for(const Seq& p: ps) total+= p.size();
  const std::size_t cap= total + 1;
  tab.clear(), reserve_huge(tab, cap * std::size_t(w_)), tab.assign(cap * std::size_t(w_), 0);
  std::vector<int> term(ps.size());
  int n= 1;
  for(std::size_t i= 0; i < ps.size(); ++i) {
   int v= 0;
   for(const auto& x: ps[i]) {
    int& u= tab[std::size_t(v) * w_ + ab.column(symbol_t(x))];
    if(!u) u= n++;
    v= u;
   }
   term[i]= v;
  }
  n_= n;
  if(cap != std::size_t(n_)) {  // 上界の分をそのまま持たないよう、実際の状態の数に切り詰める
   std::vector<int> t;
   reserve_huge(t, std::size_t(n_) * w_), t.assign(tab.begin(), tab.begin() + std::size_t(n_) * w_), tab.swap(t);
  }
  // suffix link と、空いた欄を suffix link の行で埋める。状態 v を取り出したとき、link[v] は v より浅いので行は埋め終わっている。
  lnk.assign(n_, 0);
  ord.clear(), ord.reserve(n_);
  for(int c= 1; c < w_; ++c)
   if(const int u= tab[c]; u) ord.push_back(u);
  for(std::size_t h= 0; h < ord.size(); ++h) {
   const int v= ord[h], l= lnk[v];
   int* rv= tab.data() + std::size_t(v) * w_;
   const int* rl= tab.data() + std::size_t(l) * w_;
   for(int c= 1; c < w_; ++c) {
    if(const int u= rv[c]; u) lnk[u]= rl[c], ord.push_back(u);
    else rv[c]= rl[c];
   }
  }
  // 各状態で終わるパターンの番号 (CSR) と、状態ごとの一致の数 (suffix link をたどった分を含む)。
  own_off.assign(n_ + 1, 0);
  for(std::size_t i= 0; i < ps.size(); ++i) ++own_off[std::size_t(term[i]) + 1];
  for(int s= 0; s < n_; ++s) own_off[s + 1]+= own_off[s];
  own_lst.resize(ps.size());
  {
   std::vector<int> cur(own_off.begin(), own_off.end() - 1);
   for(std::size_t i= 0; i < ps.size(); ++i) own_lst[cur[term[i]]++]= int(i);
  }
  std::vector<int> cnt(n_, 0);
  cnt[0]= own_off[1] - own_off[0];
  for(const int v: ord) cnt[v]= (own_off[v + 1] - own_off[v]) + cnt[lnk[v]];
  off.assign(n_ + 1, 0);
  for(int s= 0; s < n_; ++s) off[s + 1]= off[s] + cnt[s];
  lst.clear(), lst_built_= false;
 }
 // matched の列を、suffix link の木の親 (link) が先に来る幅優先の順に作る。
 void build_lists() const {
  lst.assign(std::size_t(off.empty() ? 0 : off.back()), 0);
  if(n_ == 0) {
   lst_built_= true;
   return;
  }
  std::copy(own_lst.begin() + own_off[0], own_lst.begin() + own_off[1], lst.begin());
  for(const int v: ord) {
   const int l= lnk[v], c= off[v + 1] - off[v] - (off[l + 1] - off[l]);  // 自分の分の長さ
   int* dst= lst.data() + off[v];
   std::copy(own_lst.begin() + own_off[v], own_lst.begin() + own_off[v + 1], dst);
   std::copy(lst.data() + off[l], lst.data() + off[l + 1], dst + c);
  }
  lst_built_= true;
 }
public:
 AhoCorasickAutomaton()= default;
 // ps のパターンから作る。
 template <class Seq> explicit AhoCorasickAutomaton(const std::vector<Seq>& ps) { build(ps); }
 // 状態の数
 [[gnu::always_inline]] int size() const { return n_; }
 // 根。どの列を読んでも、ここから始める。
 [[gnu::always_inline]] int initial_state() const { return 0; }
 // 状態 s から記号 c を読んだ先。パターンに c が無ければ根。
 [[gnu::always_inline]] int transition(int s, symbol_t c) const { return tab[std::size_t(s) * w_ + ab.column(c)]; }
 // 状態 s の suffix link (s の表す列の真の接尾辞のうち、トライにある最長のものの状態)。根は 0。
 [[gnu::always_inline]] int link(int s) const { return lnk[s]; }
 // 状態 s がパターンで終わるか。
 [[gnu::always_inline]] bool is_accept(int s) const { return off[s] != off[s + 1]; }
 // s で終わるパターンの数 (matched(s).size() と同じだが、番号の列を作らない)。
 [[gnu::always_inline]] int matched_count(int s) const { return off[s + 1] - off[s]; }
 // s で終わるパターンの番号 (suffix link をたどった分を含む。同じパターンが重複していれば、その数だけ入る)。
 // 初めて呼んだときに列を作る。返り値はこのオートマトンの中を見る。
 std::span<const int> matched(int s) const {
  if(!lst_built_) build_lists();
  return {lst.data() + off[s], std::size_t(off[s + 1] - off[s])};
 }
};
template <class Seq> AhoCorasickAutomaton(const std::vector<Seq>&) -> AhoCorasickAutomaton<typename Seq::value_type>;
