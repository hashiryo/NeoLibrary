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
// 静的な列の区間の積。演算が冪等 (op(a, a) = a) のときだけ使える。最大、gcd、and、or、最小がこれに当たる。
// 段 k は幅 2^k の区間の積を並べる。区間 [l, r) は k = floor(log2(r - l - 1)) の段の [l, l + 2^k) と [r - 2^k, r) を
// 重ねて引く。冪等なので、重なった 2 区間の積がそのまま [l, r) の積になる。構築は O(n log n)、1 回の prod は O(1)。
// 表は段を 1 本の配列に詰める。段ごとに vector を持つと、クエリで段の vector をたどる読み込みが 1 回入る。
// 段 k の先頭は k * (n + 1) - (2^k - 1) で、段 k の長さは n - 2^k + 1。1 MB 以上は 2 MB 境界に寄せて
// huge page を頼む (Linux のみ)。表は n log n 個で、n = 5 * 10^5、u32 で 36 MB になる。
// 最小だけなら RangeMin のほうが速くて小さい。こちらは最小以外の演算を O(1) で引くためのもの。
// 単位元は要らない (空の区間は問わない)。M は using T と static T op(T, T) を持つ struct で渡す。
namespace sparse_table_internal {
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
}  // namespace sparse_table_internal
template <class M> class SparseTable {
 using T= typename M::T;
 static_assert(requires { typename M::T; &M::op; }, "SparseTable の M には using T と static T op(T, T) が要る");
 int n= 0, lg= 0;
 std::vector<T, sparse_table_internal::Alloc<T>> tab;
 // 段 k (幅 2^k) の先頭。段 k の長さは n - 2^k + 1。
 [[gnu::always_inline]] const T* row(int k) const { return tab.data() + std::size_t(k) * (n + 1) - ((std::size_t(1) << k) - 1); }
 [[gnu::always_inline]] T* row(int k) { return tab.data() + std::size_t(k) * (n + 1) - ((std::size_t(1) << k) - 1); }
public:
 SparseTable()= default;
 explicit SparseTable(const std::vector<T>& a): n(a.size()), lg(n > 1 ? std::bit_width(unsigned(n - 1)) - 1 : 0) {
  if(!n) return;
  std::size_t total= 0;
  for(int k= 0; k <= lg; ++k) total+= n - (std::size_t(1) << k) + 1;
  // 一度埋めてから書くと 2 度書くが、push_back で 1 個ずつ伸ばすと vector の大きさをメモリ経由で読み書きして
  // 1 要素ごとに依存が切れず、10 倍以上遅い (n = 5 * 10^5、u32、min の構築が 1.8 ms と 23.6 ms)。
  tab.resize(total, a.back());
  std::copy(a.begin(), a.end(), tab.data());
  for(int k= 0; k < lg; ++k) {
   const T* s= row(k);
   T* d= row(k + 1);
   const int h= 1 << k, len= n - (h << 1) + 1;
   for(int i= 0; i < len; ++i) d[i]= M::op(s[i], s[i + h]);
  }
 }
 int size() const { return n; }
 // [l, r) の積。0 <= l < r <= size()。M::op が冪等であること。
 [[gnu::always_inline]] T prod(int l, int r) const {
  if(r - l == 1) return tab[std::size_t(l)];
  const int k= std::bit_width(unsigned(r - l - 1)) - 1;
  const T* p= row(k);
  return M::op(p[l], p[r - (1 << k)]);
 }
};
