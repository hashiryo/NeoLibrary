#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>
#include "neo/base/ds/tree/Tree.hpp"
// 根付き木 (森は受けない) の各部分木の同型の分類。骨格 Tree の根を根として、頂点 v の部分木に、同型なら同じ番号を振る。
//   RootedSubtreeClasses rooted_subtree_classes(const Tree& t);
// 返すもの:
//   cls   頂点 → 部分木の類の番号。0 から詰める。番号は呼び出しごとに決まるもので、別の呼び出しの番号とは比べられない
//   count 類の数
// 子の類の番号を整列した列を鍵にして、同じ列に同じ番号を振る (AHU の方法)。鍵はハッシュ表で引き、整列した列そのものは類ごとに
// 1 つだけ持つ。乱数を使わないので、同じ骨格からはいつも同じ番号が出る。再帰しない。最悪は O(N log N) (星)、形が整っていれば O(N)。
namespace rooted_subtree_classes_internal {
using u64= unsigned long long;
// splitmix64 の仕上げ。鍵のハッシュに使う。衝突は表で実際の列を比べて解くので、速さのためだけのもの。
[[gnu::always_inline]] inline u64 mix(u64 x) {
 x^= x >> 30, x*= 0xBF58476D1CE4E5B9ULL;
 x^= x >> 27, x*= 0x94D049BB133111EBULL;
 return x ^ (x >> 31);
}
}  // namespace rooted_subtree_classes_internal
struct RootedSubtreeClasses {
 std::vector<int> cls;  // 頂点 → 部分木の類
 int count= 0;          // 類の数
};
inline RootedSubtreeClasses rooted_subtree_classes(const Tree& t) {
 using rooted_subtree_classes_internal::u64;
 RootedSubtreeClasses res;
 const int n= int(t.size());
 res.cls.assign(std::size_t(n), -1);
 if(n == 0) return res;
 int roots= 0;
 for(int v= 0; v < n; ++v) roots+= t.parent(v) < 0;
 assert(roots == 1);  // 森は受けない
 // 表は類の番号を持ち、空きは -1。負荷が 1/2 以下になる大きさにする。
 std::size_t cap= 1;
 while(cap < std::size_t(n) * 2) cap<<= 1;
 const std::size_t mask= cap - 1;
 std::vector<int> tab(cap, -1);
 // 類ごとの、代表の整列済みの子の列。sig_begin から sig_len 個が sig にある。
 std::vector<int> sig, sig_begin, sig_len;
 std::vector<u64> sig_hash;
 sig.reserve(std::size_t(n));
 sig_begin.reserve(std::size_t(n)), sig_len.reserve(std::size_t(n)), sig_hash.reserve(std::size_t(n));
 std::vector<int> buf;
 // 位置の逆順は、子が親より先に来る順。
 for(int i= n; i-- > 0;) {
  const int v= t.to_vertex(i);
  buf.clear();
  for(const int c: t.children(v)) buf.push_back(res.cls[std::size_t(c)]);
  // 位置の順で既に昇順なら並べ替えない (星のように子が全部同じ類のときに効く)。
  if(!std::is_sorted(buf.begin(), buf.end())) std::sort(buf.begin(), buf.end());
  u64 h= 0x9E3779B97F4A7C15ULL ^ u64(buf.size());
  for(const int x: buf) h= rooted_subtree_classes_internal::mix(h + u64(unsigned(x)) * 0x9E3779B97F4A7C15ULL);
  std::size_t j= std::size_t(h) & mask;
  while(true) {
   const int c= tab[j];
   if(c < 0) {
    const int nc= res.count++;
    res.cls[std::size_t(v)]= nc;
    tab[j]= nc;
    sig_begin.push_back(int(sig.size())), sig_len.push_back(int(buf.size())), sig_hash.push_back(h);
    sig.insert(sig.end(), buf.begin(), buf.end());
    break;
   }
   if(sig_hash[std::size_t(c)] == h && sig_len[std::size_t(c)] == int(buf.size()) &&
      std::equal(buf.begin(), buf.end(), sig.begin() + sig_begin[std::size_t(c)])) {
    res.cls[std::size_t(v)]= c;
    break;
   }
   j= (j + 1) & mask;
  }
 }
 return res;
}
