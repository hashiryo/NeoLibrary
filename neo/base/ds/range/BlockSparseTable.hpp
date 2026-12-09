#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/range/SparseTable.hpp"
// 塊に分ける静的な区間積。列を 16 個ずつの塊に分け、塊の中の左からの累積 pre と右からの累積 suf と、塊ごとの積の表を持つ。
// [l, r) の両端が別の塊なら、suf[l]、間の塊の表、pre[r - 1] の 3 つの積で O(1)。同じ塊の中なら、その塊の 16 個以下を
// 左から走査する (結合法則だけでよい)。単位元は要らない (空の区間は問わない)。
// このヘッダの BlockSparseTable は塊の表に SparseTable を使うので、M が冪等 (op(a, a) = a) のとき使える。
// 塊の表に DisjointSparseTable を使う BlockDisjointSparseTable (neo/base/ds/range/BlockDisjointSparseTable.hpp) は
// 結合法則だけで使える。2 つの共通の土台 BlockProduct はこのヘッダに置き、BlockDisjointSparseTable が include する。
// 表は値と pre と suf が n 個ずつと、塊の表が (n / 16) * log(n / 16) 個で、SparseTable の n log n より小さい。
// n = 5 * 10^5、4 byte の値で 7.5 MB ほど。値と pre と suf は 1 本の配列に詰め、1 MB 以上は 2 MB 境界に寄せて
// huge page を頼む (Linux のみ)。n が数十の列では、塊の表と確保の分だけ SparseTable より遅くなる。
// M は using T と static T op(T, T) を持つ struct で渡す。
namespace block_product_internal {
// 塊の大きさ。16 で固定する (32 は幅の狭い問いの多いケースで 4 割遅かった)。
inline constexpr int BLOCK= 16;
// 塊の表 BlockTable (SparseTable か DisjointSparseTable) に、塊の中の累積を足した土台。
template <class M, class BlockTable> class BlockProduct {
 using T= typename M::T;
 static_assert(Semigroup<M>, "BlockSparseTable と BlockDisjointSparseTable の M には using T と static T op(T, T) が要る");
public:
 using element_type= T;
 explicit BlockProduct(const std::vector<T>& a): n_(int(a.size())), nb_((n_ + BLOCK - 1) / BLOCK), mem_(std::size_t(n_) * 3) {
  T* v= mem_.data();
  T* pre= v + n_;
  T* suf= pre + n_;
  std::copy(a.begin(), a.end(), v);
  std::vector<T> bp(nb_);
  for(int b= 0; b < nb_; ++b) {
   const int s= b * BLOCK, e= std::min(n_, s + BLOCK);
   T acc= v[s];
   pre[s]= acc;
   for(int i= s + 1; i < e; ++i) acc= M::op(acc, v[i]), pre[i]= acc;
   acc= v[e - 1], suf[e - 1]= acc;
   for(int i= e - 2; i >= s; --i) acc= M::op(v[i], acc), suf[i]= acc;
   bp[b]= suf[s];
  }
  if(nb_) tab_= BlockTable(bp);
 }
 int size() const { return n_; }
 // [l, r) の積。0 <= l < r <= size()。
 [[gnu::always_inline]] T prod(int l, int r) const {
  const T* v= mem_.data();
  const int j= r - 1, bl= l / BLOCK, bj= j / BLOCK;
  if(bl == bj) {
   T x= v[l];
   for(int i= l + 1; i <= j; ++i) x= M::op(x, v[i]);
   return x;
  }
  // 結合法則だけでよいよう、suf[l]、間の塊の表、pre[j] の順に畳む (非可換でも順が合う)。
  T x= v[2 * std::size_t(n_) + l];
  if(bj - bl > 1) x= M::op(x, tab_.prod(bl + 1, bj));
  return M::op(x, v[n_ + j]);
 }
private:
 int n_= 0, nb_= 0;
 std::vector<T, alloc_internal::AllocNoInit<T>> mem_;
 BlockTable tab_;
};
}  // namespace block_product_internal
// 冪等 (op(a, a) = a) の演算のとき使える。塊の表に SparseTable を使う。
template <class M> class BlockSparseTable: public block_product_internal::BlockProduct<M, SparseTable<M>> {
public:
 using Base= block_product_internal::BlockProduct<M, SparseTable<M>>;
 using Base::Base;
};
