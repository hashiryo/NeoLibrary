#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <type_traits>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/compress.hpp"
// 静的な列について、区間 [l, r) の転倒数 (i < j かつ a[i] > a[j] の組の数) を答える。値の型 T は < で比べられればよい
// (中で座標圧縮する)。0 <= l <= r <= N で、空の区間は 0。同じ値どうしは転倒に数えない。
// 平方分割で、次の 4 つの表を持つ。
//   P[b][v]    : [0, bB) の値が v 以下 (v は座標圧縮した順位) の個数
//   ans[bi][bj]: ブロック bi から bj まで (両端とも入る) の転倒数
//   pc[b][o][x]: ブロック b の先頭から o 個のうち、ブロックの中で小さい方から x 番目までの個数
//   pref, suff : ブロックの先頭から o 個、o 個からブロックの終わりまでの転倒数
// クエリ [l, r) は、左の端数 LP、まるごとのブロック M、右の端数 RP に分ける。LP はブロックの接尾辞、RP は接頭辞なので、
// inv(LP) と inv(RP) は suff と pref で O(1)。inv(M) は ans、LP と M の間と M と RP の間は P、LP と RP の間は P と pc で
// 数える。クエリは O(B)、構築は O(m (V + N) + N B)、記憶は O(m V + N B)。幅 B を sqrt(N) の前後に取ると記憶は
// O(N sqrt(N)) で、N = 10^5 で値が全部違う列のとき 190 MB ほどになる。表はどの要素も使う前に書くので、
// 確保のときの 0 埋めを省く (pc の各ブロックの 1 行目だけ 0 にする)。
// procon-judge の yosupo-static-range-inversions-query-online の blocks.hpp を NeoLibrary の書き方に書き直したもの。
// 同じ形 (幅 320) の blocks.hpp は、書き比べの束の x64-gcc で 584.3 ms の 2 位だった (1 位は幅 160 の blocks_fine.hpp の
// 536.7 ms。algo-notes の notes/non-monoid-range-queries.md)。
namespace range_inversions_internal {
using i64= long long;
// 1 MB 以上の表は 2 MB 境界に寄せ、Linux では huge page を頼む。
template <class T> using Vec= std::vector<T, alloc_internal::Alloc<T>>;
// どの要素も使う前に必ず書く表に使う。vector の resize の 0 埋めを省く (libstdc++ も、std::allocator
// 以外の確保器の construct を通すので 0 で埋めない)。
template <class T> using VecNoInit= std::vector<T, alloc_internal::AllocNoInit<T>>;
// 幅 B。P が O(N^2 / B)、pc が O(N B)、クエリが O(B) なので、B を sqrt(N) の前後に取る。32 の倍数に切り上げる
// (N = 10^5 で 320)。
inline int block_width(int n) { return std::max(1, ((int)std::sqrt((double)n) + 31) / 32 * 32); }
}  // namespace range_inversions_internal
template <class T> class RangeInversions {
 using i64= long long;
 int n_= 0, v_= 0, b_= 0, m_= 0;
 std::vector<int> rank_;                             // 座標圧縮した値
 std::vector<int> cum_;                              // ブロックの中で値が a[i] 以下の個数
 std::vector<int> pc_off_;                           // ブロックごとの pc_ の先頭
 range_inversions_internal::VecNoInit<int> p_;             // (m + 1) * v_
 range_inversions_internal::VecNoInit<std::uint16_t> pc_;  // ブロックごとに (L + 1) * L
 range_inversions_internal::VecNoInit<i64> ans_;           // m * m
 std::vector<int> pref_, suff_;                      // ブロックごとに (L + 1) 個。先頭から o 個、o 個から終わりまでの転倒数
 std::vector<int> off_;                              // ブロックごとの pref_ と suff_ の先頭
 [[gnu::always_inline]] int blen(int b) const { return std::min(n_, (b + 1) * b_) - b * b_; }
 [[gnu::always_inline]] int bbeg(int b) const { return b * b_; }
 // 整数の型は compress で順位を振る。ほかの型は値の昇順に添字を並べ、値が変わるたびに順位を 1 増やして振る
 // (同じ値には同じ順位)。T に要るのは < だけ。
 void compress_ranks(const std::vector<T>& a) {
  rank_.resize(n_);
  if constexpr(std::is_integral_v<T> && !std::is_same_v<T, bool>) {
   std::vector<T> b(a);
   v_= (int)compress(b).size();
   for(int i= 0; i < n_; ++i) rank_[i]= (int)b[i];
  } else {
   std::vector<int> ord(n_);
   std::iota(ord.begin(), ord.end(), 0);
   std::sort(ord.begin(), ord.end(), [&](int i, int j) { return a[i] < a[j]; });
   int r= -1;
   for(int k= 0; k < n_; ++k) {
    if(k == 0 || a[ord[k - 1]] < a[ord[k]]) ++r;
    rank_[ord[k]]= r;
   }
   v_= r + 1;
  }
 }
 // P[b][v] = [0, bB) で値が v 以下の個数。
 void build_p() {
  // 行はすべて書く。
  p_.resize((std::size_t)(m_ + 1) * v_);
  std::vector<int> hist(v_, 0);
  for(int b= 0; b <= m_; ++b) {
   if(b > 0)
    for(int i= bbeg(b - 1), e= bbeg(b - 1) + blen(b - 1); i < e; ++i) ++hist[rank_[i]];
   int* row= p_.data() + (std::size_t)b * v_;
   int s= 0;
   for(int v= 0; v < v_; ++v) s+= hist[v], row[v]= s;
  }
 }
 // cum_ と pc_。pc_ の行 o は、ブロックの先頭から o 個についての累積の個数。同じ値の要素は、同じ値のまとまりの
 // 終わり (値が a[i] 以下の個数) を境目にする (要素ごとの順位をそのまま使うと、同じ値どうしが転倒に数えられる)。
 void build_pc() {
  cum_.resize(n_);
  pc_off_.resize(m_);
  std::size_t total= 0;
  for(int b= 0; b < m_; ++b) {
   pc_off_[b]= (int)total;
   const std::size_t L= blen(b);
   total+= (L + 1) * L;
  }
  // 行 1 以降は前の行を写してから足すので、行 0 だけ 0 にする。
  pc_.resize(total);
  std::vector<int> idx, lr;
  for(int b= 0; b < m_; ++b) {
   const int bs= bbeg(b), L= blen(b);
   idx.resize(L), lr.resize(L);
   std::iota(idx.begin(), idx.end(), 0);
   std::sort(idx.begin(), idx.end(), [&](int i, int j) { return rank_[bs + i] < rank_[bs + j]; });
   for(int o= 0; o < L; ++o) lr[idx[o]]= o;
   for(int o= 0; o < L;) {
    int e= o;
    while(e < L && rank_[bs + idx[e]] == rank_[bs + idx[o]]) ++e;
    for(int k= o; k < e; ++k) cum_[bs + idx[k]]= e;
    o= e;
   }
   std::uint16_t* base= pc_.data() + pc_off_[b];
   std::fill_n(base, L, 0);
   for(int o= 1; o <= L; ++o) {
    std::copy(base + (std::size_t)(o - 1) * L, base + (std::size_t)(o - 1) * L + L, base + (std::size_t)o * L);
    for(int x= lr[o - 1]; x < L; ++x) ++base[(std::size_t)o * L + x];
   }
  }
 }
 // pref_ と suff_。ブロックの中で値を詰めて、Fenwick で数える。
 void build_pref_suff() {
  off_.assign(m_ + 1, 0);
  for(int b= 0; b < m_; ++b) off_[b + 1]= off_[b] + blen(b) + 1;
  pref_.assign(off_[m_], 0);
  suff_.assign(off_[m_], 0);
  std::vector<int> vals, fw;
  for(int b= 0; b < m_; ++b) {
   const int bs= bbeg(b), L= blen(b), of= off_[b];
   vals.assign(rank_.begin() + bs, rank_.begin() + bs + L);
   std::sort(vals.begin(), vals.end());
   vals.erase(std::unique(vals.begin(), vals.end()), vals.end());
   const int K= (int)vals.size();
   auto index= [&](int r) { return (int)(std::lower_bound(vals.begin(), vals.end(), r) - vals.begin()); };
   fw.assign(K + 1, 0);
   auto add= [&](int i) {
    for(++i; i <= K; i+= i & -i) ++fw[i];
   };
   auto count= [&](int i) {
    int s= 0;
    for(; i > 0; i-= i & -i) s+= fw[i];
    return s;
   };
   pref_[of]= 0;
   for(int o= 0; o < L; ++o) {
    const int i= index(rank_[bs + o]);
    pref_[of + o + 1]= pref_[of + o] + (o - count(i + 1));
    add(i);
   }
   std::fill(fw.begin(), fw.end(), 0);
   suff_[of + L]= 0;
   for(int o= L - 1; o >= 0; --o) {
    const int i= index(rank_[bs + o]);
    suff_[of + o]= suff_[of + o + 1] + count(i);
    add(i);
   }
  }
 }
 // ans_ (ブロックの組の転倒数)。隣のブロックとの間の転倒数は P の差で数える。
 void build_ans() {
  // bi <= bj の組はすべて書く (bi > bj は問いで読まない)。
  ans_.resize((std::size_t)m_ * m_);
  for(int bi= 0; bi < m_; ++bi) {
   ans_[(std::size_t)bi * m_ + bi]= pref_[off_[bi] + blen(bi)];
   const int* p_bi= p_.data() + (std::size_t)bi * v_;
   for(int bj= bi + 1; bj < m_; ++bj) {
    const int bs= bbeg(bj), L= blen(bj), len= bs - bbeg(bi);
    const int* p_bj= p_.data() + (std::size_t)bj * v_;
    i64 cross= 0;
    for(int j= bs; j < bs + L; ++j) cross+= len - (p_bj[rank_[j]] - p_bi[rank_[j]]);
    ans_[(std::size_t)bi * m_ + bj]= ans_[(std::size_t)bi * m_ + bj - 1] + pref_[off_[bj] + L] + cross;
   }
  }
 }
 void build(const std::vector<T>& a) {
  n_= (int)a.size();
  if(n_ == 0) return;
  compress_ranks(a);
  b_= range_inversions_internal::block_width(n_);
  m_= (n_ + b_ - 1) / b_;
  build_p();
  build_pc();
  build_pref_suff();
  build_ans();
 }
 // ブロック b のオフセット [ol, orr) の転倒数。
 i64 inv_within(int b, int ol, int orr) const {
  const std::uint16_t* base= pc_.data() + pc_off_[b];
  const int L= blen(b), bs= bbeg(b);
  i64 res= 0;
  for(int o= ol + 1; o < orr; ++o) {
   const int u= cum_[bs + o];
   res+= (o - ol) - (int)(base[(std::size_t)o * L + (u - 1)] - base[(std::size_t)ol * L + (u - 1)]);
  }
  return res;
 }
public:
 RangeInversions()= default;
 // T は < で比べられる型。a の値は座標圧縮して持つ。
 explicit RangeInversions(const std::vector<T>& a) { build(a); }
 // a[l, r) の転倒数 (i < j かつ a[i] > a[j] の組の数)。0 <= l <= r <= N。空の区間は 0。
 [[gnu::always_inline]] i64 query(int l, int r) const {
  if(l >= r) return 0;
  const int bl= l / b_, br= (r - 1) / b_;
  if(bl == br) return inv_within(bl, l - bbeg(bl), r - bbeg(bl));
  const int be_l= bbeg(bl) + blen(bl), bs_r= bbeg(br);
  const int ol= l - bbeg(bl), len_lp= be_l - l, len_m= bs_r - be_l;
  i64 res= suff_[off_[bl] + ol] + pref_[off_[br] + (r - bs_r)];
  if(bl + 1 <= br - 1) res+= ans_[(std::size_t)(bl + 1) * m_ + (br - 1)];
  const int *p_lo= p_.data() + (std::size_t)bl * v_, *p_l1= p_.data() + (std::size_t)(bl + 1) * v_, *p_r= p_.data() + (std::size_t)br * v_;
  // LP と M の間。
  for(int i= l; i < be_l; ++i) {
   const int ri= rank_[i];
   if(ri > 0) res+= p_r[ri - 1] - p_l1[ri - 1];
  }
  // M と RP の間。
  for(int j= bs_r; j < r; ++j) {
   const int rj= rank_[j];
   res+= len_m - (p_r[rj] - p_l1[rj]);
  }
  // LP と RP の間。
  {
   const std::uint16_t* base= pc_.data() + pc_off_[bl];
   const int L= blen(bl);
   for(int j= bs_r; j < r; ++j) {
    const int rj= rank_[j];
    const int ub= p_l1[rj] - p_lo[rj];  // ブロック bl 全体で値が a[j] 以下の個数
    const int le= ub > 0 ? (int)(base[(std::size_t)L * L + (ub - 1)] - base[(std::size_t)ol * L + (ub - 1)]) : 0;
    res+= len_lp - le;
   }
  }
  return res;
 }
};
