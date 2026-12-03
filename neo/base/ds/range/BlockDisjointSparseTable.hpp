#pragma once
#include <algorithm>
#include <cstddef>
#include <vector>
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/ds/range/BlockSparseTable.hpp"
#include "neo/base/ds/range/DisjointSparseTable.hpp"
// 塊に分ける静的な区間積。列を 16 個ずつの塊に分け、塊の中の左右からの累積と、塊ごとの積の表を持つ。土台は
// BlockSparseTable.hpp の BlockProduct で、このヘッダの BlockDisjointSparseTable は塊の表に DisjointSparseTable を使う。
// M が結合法則 (op(op(a, b), c) = op(a, op(b, c))) を満たせば何でも使える (非可換でもよい)。
// 塊の中の走査も、suf[l]、間の塊の表、pre[r - 1] の畳みも結合法則だけで並ぶので、順序は元の列のまま。
// 表の大きさは SparseTable の n log n より小さい (n = 5 * 10^5、4 byte の値で 7.6 MB ほど)。
// 冪等な演算なら、塊の表が軽い BlockSparseTable のほうが速い。
// M は using T と static T op(T, T) を持つ struct で渡す。
template <class M> class BlockDisjointSparseTable: public block_product_internal::BlockProduct<M, DisjointSparseTable<M>> {
public:
 using Base= block_product_internal::BlockProduct<M, DisjointSparseTable<M>>;
 using Base::Base;
};
