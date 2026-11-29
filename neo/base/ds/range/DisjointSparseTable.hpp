#pragma once
#include <algorithm>
#include <bit>
#include <cstddef>
#include <memory>
#include <new>
#include <vector>
#ifdef __linux__
#include <sys/mman.h>
#endif
// 静的な列の区間の積。演算が結合的 (op(op(a, b), c) = op(a, op(b, c))) なら何でも使える。最大、gcd、and、
// 2 x 2 行列の積、文字列の連結がこれに当たる。最小なら SparseTable か RangeMin のほうが軽い。
// 列を 2 の冪に切り上げ、段 h (h >= 0) では幅 2^(h + 1) の塊ごとに、真ん中から左へ畳んだ積と右へ畳んだ積を持つ
// (段 0 は元の列そのもの)。[l, r) は j = r - 1 として h = msb(l ^ j) の段の d[l] と d[j] を畳む。l と j が同じ塊の
// 左右に分かれるのは段 h だけなので、2 つの積は重ならない。構築は O(n log n)、1 回の prod は O(1)。
// 段は 1 本の配列に、段ごとに 64 byte ずつ先頭をずらして詰める。段の長さが 2 の冪なので、ずらさないと同じ添字の
// 別の段が同じキャッシュの組に入る。1 MB 以上は 2 MB 境界に寄せて huge page を頼む (Linux のみ)。
// 表は n log n 個で、n = 5 * 10^5、u32 で 40 MB になる。単位元は要らない (空の区間は問わない)。
// M は using T と static T op(T, T) を持つ struct で渡す。
namespace disjoint_sparse_table_internal {
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む (SegmentTree と同じ決まり)。
template <class T> struct Alloc {
 using value_type= T;
 template <class U> struct rebind {
  using other= Alloc<U>;
 };
 Alloc()= default;
 template <class U> Alloc(const Alloc<U>&) {}
 T* allocate(std::size_t n) {
  const std::size_t want= n * sizeof(T);
  if(want < (std::size_t(1) << 20)) return static_cast<T*>(::operator new(want, std::align_val_t(64)));
  const std::size_t H= std::size_t(1) << 21, bytes= (want + H - 1) & ~(H - 1);
  char* p= static_cast<char*>(::operator new(bytes, std::align_val_t(H)));
#ifdef __linux__
  madvise(p, bytes, MADV_HUGEPAGE);
#endif
  return reinterpret_cast<T*>(p);
 }
 void deallocate(T* p, std::size_t n) {
  const std::size_t want= n * sizeof(T);
  if(want < (std::size_t(1) << 20)) ::operator delete(p, std::align_val_t(64));
  else ::operator delete(p, std::align_val_t(std::size_t(1) << 21));
 }
 template <class U> bool operator==(const Alloc<U>&) const { return true; }
};
}  // namespace disjoint_sparse_table_internal
template <class M> class DisjointSparseTable {
 using T= typename M::T;
 static_assert(requires { typename M::T; &M::op; }, "DisjointSparseTable の M には using T と static T op(T, T) が要る");
 static constexpr std::size_t STAGGER= 64;
 int sz= 0;               // 元の列の長さ
 int n= 0;                // 2 の冪に切り上げた長さ
 int lg= 0;               // 段の本数 = log2(n) (段 0 を入れて)
 std::size_t stride= 0;   // 段の長さ (n + ずらし)
 std::vector<T, disjoint_sparse_table_internal::Alloc<T>> tab;
public:
 DisjointSparseTable()= default;
 explicit DisjointSparseTable(const std::vector<T>& a): sz(a.size()) {
  if(!sz) return;
  n= std::bit_ceil(unsigned(sz));
  lg= n > 1 ? std::bit_width(unsigned(n - 1)) : 1;
  stride= n + STAGGER / sizeof(T);
  // 2 の冪までの余りと段のずらしは最後の値で埋める。余りは問いに読まれない。
  tab.resize(std::size_t(lg) * stride, a.back());
  T* base= tab.data();
  std::copy(a.begin(), a.end(), base);
  for(int h= 1; h < lg; ++h) {
   T* d= base + std::size_t(h) * stride;
   const int half= 1 << h, block= half << 1;
   // 塊 [c - half, c + half) を、真ん中 c から左右へ畳む。塊の頭が元の列の外に出たら終わり。
   for(int c= half; c - half < sz; c+= block) {
    T acc= base[c - 1];
    d[c - 1]= acc;
    for(int i= c - 2; i >= c - half; --i) {
     acc= M::op(base[i], acc);
     d[i]= acc;
    }
    acc= base[c];
    d[c]= acc;
    const int e= std::min(n, c + half);
    for(int i= c + 1; i < e; ++i) {
     acc= M::op(acc, base[i]);
     d[i]= acc;
    }
   }
  }
 }
 int size() const { return sz; }
 // [l, r) の積。0 <= l < r <= size()。M::op が結合的であること。
 [[gnu::always_inline]] T prod(int l, int r) const {
  const int j= r - 1;
  if(l == j) return tab[std::size_t(l)];
  const T* p= tab.data() + std::size_t(std::bit_width(unsigned(l ^ j)) - 1) * stride;
  return M::op(p[l], p[j]);
 }
};
