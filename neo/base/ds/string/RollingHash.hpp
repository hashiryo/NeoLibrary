#pragma once
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <random>
#include <string>
#include <vector>
#ifdef __linux__
#include <sys/mman.h>
#endif
// 法 2^61 - 1 の多項式のローリングハッシュ。基数 B はプロセスごとに乱択し、すべてのインスタンスで同じものを使う (別の文字列の部分文字列
// どうしも比べられる)。h[i] を s[0, i) のハッシュ、pw[i] を B^i として持ち、s[l, r) のハッシュは h[r] - h[l] B^(r - l)。2 つの部分文字列が
// 等しいかは、h[a + len] - h[b + len] = (h[a] - h[b]) B^len で見る (掛け算 1 回)。表は 2 MB 以上なら Linux では 2 MB 境界の mmap に置いて
// huge page を頼み、h は 512 個ごとに 1 つずらして置く (2 MB 境界から置いた h と pw の同じ添字の項や、2 の冪おきの項が、キャッシュの
// 同じ組に集まらないように)。procon-judge の self-string-substring-equal で書き比べた rh61_skew を写したもの。
namespace rolling_hash_internal {
using u64= std::uint64_t;
constexpr u64 M= (u64(1) << 61) - 1;
inline u64 mul(u64 a, u64 b) {
 const unsigned __int128 t= (unsigned __int128)a * b;
 const u64 r= (u64(t) & M) + u64(t >> 61);
 return r >= M ? r - M : r;
}
inline u64 add(u64 a, u64 b) {
 const u64 r= a + b;
 return r >= M ? r - M : r;
}
inline u64 sub(u64 a, u64 b) { return a >= b ? a - b : a + M - b; }
inline u64 base() {
 static const u64 B= [] {
  std::random_device rd;
  u64 z= (u64(rd()) << 32 | rd()) ^ u64(std::chrono::steady_clock::now().time_since_epoch().count());
  z= (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z= (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  z^= z >> 31;
  return z % (M - 512) + 256;
 }();
 return B;
}
inline u64 power(u64 k) {
 u64 r= 1, b= base();
 for(; k; k>>= 1, b= mul(b, b))
  if(k & 1) r= mul(r, b);
 return r;
}
// 2 MB 以上を Linux では 2 MB 境界の mmap に置いて MADV_HUGEPAGE を頼む allocator。
template <class T> struct HugeAlloc {
 using value_type= T;
 static constexpr std::size_t H= std::size_t(1) << 21, P= 4096;
 HugeAlloc()= default;
 template <class U> HugeAlloc(const HugeAlloc<U>&) {}
 T* allocate(std::size_t n) {
#ifdef __linux__
  if(n * sizeof(T) >= H) {
   const std::size_t bytes= (n * sizeof(T) + P - 1) & ~(P - 1);
   void* m= mmap(nullptr, bytes + H, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
   if(m == MAP_FAILED) throw std::bad_alloc();
   char *p= static_cast<char*>(m), *a= reinterpret_cast<char*>((reinterpret_cast<std::uintptr_t>(p) + H - 1) & ~(H - 1));
   if(a != p) munmap(p, a - p);
   munmap(a + bytes, p + H - a);
   madvise(a, bytes, MADV_HUGEPAGE);
   return reinterpret_cast<T*>(a);
  }
#endif
  return std::allocator<T>().allocate(n);
 }
 void deallocate(T* p, std::size_t n) {
#ifdef __linux__
  if(n * sizeof(T) >= H) {
   munmap(p, (n * sizeof(T) + P - 1) & ~(P - 1));
   return;
  }
#endif
  std::allocator<T>().deallocate(p, n);
 }
 template <class U> bool operator==(const HugeAlloc<U>&) const { return true; }
 template <class U> bool operator!=(const HugeAlloc<U>&) const { return false; }
};
}
class RollingHash {
 using u64= std::uint64_t;
 int n= 0;
 std::vector<u64, rolling_hash_internal::HugeAlloc<u64>> h, pw;
 static std::size_t at(int i) { return std::size_t(i) + (std::size_t(i) >> 9); }
 template <class F> void build(F&& val) {
  using namespace rolling_hash_internal;
  const u64 B= base();
  h.resize(at(n) + 1), pw.resize(n + 1);
  h[0]= 0, pw[0]= 1;
  u64 x= 0;
  for(int i= 0; i < n; ++i) x= add(mul(x, B), val(i)), h[at(i + 1)]= x, pw[i + 1]= mul(pw[i], B);
 }
public:
 RollingHash()= default;
 explicit RollingHash(const std::string& s): n(s.size()) {
  build([&](int i) { return u64((unsigned char)s[i]); });
 }
 // 値は 2^61 - 1 で割った余りで比べる。
 template <class T> explicit RollingHash(const std::vector<T>& s): n(s.size()) {
  build([&](int i) { return u64(s[i]) % rolling_hash_internal::M; });
 }
 int size() const { return n; }
 // 基数 B。プロセスごとに乱択した値で、すべてのインスタンスで同じ。
 static std::uint64_t base() { return rolling_hash_internal::base(); }
 // s[l, r) のハッシュ。0 <= l <= r <= n。
 [[gnu::always_inline]] u64 get(int l, int r) const {
  using namespace rolling_hash_internal;
  return rolling_hash_internal::sub(h[at(r)], mul(h[at(l)], pw[r - l]));
 }
 // s[a, a + len) と s[b, b + len) が等しいか。a + len <= n、b + len <= n。
 [[gnu::always_inline]] bool equal(int a, int b, int len) const {
  using namespace rolling_hash_internal;
  return rolling_hash_internal::sub(h[at(a + len)], h[at(b + len)]) == mul(rolling_hash_internal::sub(h[at(a)], h[at(b)]), pw[len]);
 }
 // s[l1, r1) と s[l2, r2) が等しいか。0 <= l1 <= r1 <= n、0 <= l2 <= r2 <= n。SuffixLCP と同じ名前と意味の口。
 [[gnu::always_inline]] bool equal(int l1, int r1, int l2, int r2) const {
  using namespace rolling_hash_internal;
  const int len= r1 - l1;
  return len == r2 - l2 && rolling_hash_internal::sub(h[at(r1)], h[at(r2)]) == mul(rolling_hash_internal::sub(h[at(l1)], h[at(l2)]), pw[len]);
 }
 // 部分列の参照。元のインスタンスより長く生きられない。基数はすべてのインスタンスで同じなので、別のインスタンスの部分列どうしも
 // 比べられる。== は長さも比べる (値が 0 の項が先頭にあってもハッシュが変わらないため)。< は、最初に違う項の値を 2^61 - 1 で
 // 割った余りで比べる (char と unsigned char の列では元の値の順と同じ)。
 struct Sub {
  const RollingHash* p;
  int b, n;
  int size() const { return n; }
  std::uint64_t hash() const { return p->get(b, b + n); }
  Sub sub(int l, int r) const {
   assert(0 <= l && l <= r && r <= n);
   return {p, b + l, r - l};
  }
  Sub sub(int l) const {
   assert(0 <= l && l <= n);
   return {p, b + l, n - l};
  }
  bool operator==(const Sub& r) const { return n == r.n && hash() == r.hash(); }
  bool operator!=(const Sub& r) const { return !(*this == r); }
 };
 // s[l, r) の参照。0 <= l <= r <= n。
 Sub sub(int l, int r) const {
  assert(0 <= l && l <= r && r <= n);
  return {this, l, r - l};
 }
 // s[l, n) の参照。0 <= l <= n。
 Sub sub(int l) const {
  assert(0 <= l && l <= n);
  return {this, l, n - l};
 }
 // 2 つの参照の最長共通接頭辞の長さ。1、2、4、... と長さを倍にして範囲を絞ってから二分探索する。
 static int common_prefix(const Sub& a, const Sub& b) {
  using namespace rolling_hash_internal;
  const int lim= std::min(a.n, b.n);
  if(a.p == b.p && a.b == b.b) return lim;
  const u64 d= rolling_hash_internal::sub(a.p->h[at(a.b)], b.p->h[at(b.b)]);
  auto eq= [&](int m) { return rolling_hash_internal::sub(a.p->h[at(a.b + m)], b.p->h[at(b.b + m)]) == mul(d, a.p->pw[m]); };
  int ok= 0, ng= lim + 1;
  for(int m= 1; m <= lim; m*= 2) {
   if(!eq(m)) {
    ng= m;
    break;
   }
   ok= m;
  }
  while(ng - ok > 1) {
   const int m= (ok + ng) / 2;
   (eq(m) ? ok : ng)= m;
  }
  return ok;
 }
 // 別のインスタンスの部分列どうしの最長共通接頭辞の長さ。
 friend int lcp(const Sub& a, const Sub& b) { return common_prefix(a, b); }
 // 辞書順。最初に違う項の値を 2^61 - 1 で割った余りで比べる (char と unsigned char の列では元の値の順と同じ)。
 friend bool operator<(const Sub& a, const Sub& b) {
  const int k= common_prefix(a, b);
  return k == std::min(a.n, b.n) ? a.n < b.n : a.p->get(a.b + k, a.b + k + 1) < b.p->get(b.b + k, b.b + k + 1);
 }
 // s[a, n) と s[b, n) の最長共通接頭辞の長さ。1、2、4、... と長さを倍にして範囲を絞ってから二分探索する (LCP が L なら比べるのは
 // 2 log L 回ほど)。
 int lcp(int a, int b) const {
  using namespace rolling_hash_internal;
  const int lim= n - std::max(a, b);
  if(a == b) return lim;
  const u64 d= rolling_hash_internal::sub(h[at(a)], h[at(b)]);
  auto eq= [&](int m) { return rolling_hash_internal::sub(h[at(a + m)], h[at(b + m)]) == mul(d, pw[m]); };
  int ok= 0, ng= lim + 1;
  for(int m= 1; m <= lim; m*= 2) {
   if(!eq(m)) {
    ng= m;
    break;
   }
   ok= m;
  }
  while(ng - ok > 1) {
   const int m= (ok + ng) / 2;
   (eq(m) ? ok : ng)= m;
  }
  return ok;
 }
 // s[l1, r1) と s[l2, r2) の最長共通接頭辞の長さ。0 <= l1 <= r1 <= n、0 <= l2 <= r2 <= n。
 // lcp(i, j) と違い、r1 と r2 で打ち切る。SuffixLCP と同じ名前と意味の口。
 int lcp(int l1, int r1, int l2, int r2) const {
  using namespace rolling_hash_internal;
  const int lim= std::min(r1 - l1, r2 - l2);
  if(l1 == l2) return lim;
  const u64 d= rolling_hash_internal::sub(h[at(l1)], h[at(l2)]);
  auto eq= [&](int m) { return rolling_hash_internal::sub(h[at(l1 + m)], h[at(l2 + m)]) == mul(d, pw[m]); };
  int ok= 0, ng= lim + 1;
  for(int m= 1; m <= lim; m*= 2) {
   if(!eq(m)) {
    ng= m;
    break;
   }
   ok= m;
  }
  while(ng - ok > 1) {
   const int m= (ok + ng) / 2;
   (eq(m) ? ok : ng)= m;
  }
  return ok;
 }
 // s[l1, r1) と s[l2, r2) の辞書順の大小。前が小さければ負、等しければ 0、大きければ正。SuffixLCP と同じ名前と意味の口。
 // 最初に違う項の値を 2^61 - 1 で割った余りで比べる (char と unsigned char の列では元の値の順と同じ)。
 int compare(int l1, int r1, int l2, int r2) const {
  const int a= r1 - l1, b= r2 - l2, m= std::min(a, b), k= lcp(l1, r1, l2, r2);
  if(k == m) return (a > b) - (a < b);
  return get(l1 + k, l1 + k + 1) < get(l2 + k, l2 + k + 1) ? -1 : 1;
 }
 // 文字列 t のハッシュ (get と同じ基数)。
 static u64 hash(const std::string& t) {
  using namespace rolling_hash_internal;
  const u64 B= base();
  u64 x= 0;
  for(unsigned char c: t) x= add(mul(x, B), c);
  return x;
 }
 template <class T> static u64 hash(const std::vector<T>& t) {
  using namespace rolling_hash_internal;
  const u64 B= base();
  u64 x= 0;
  for(const T& v: t) x= add(mul(x, B), u64(v) % M);
  return x;
 }
 // ハッシュ x の文字列の後ろに、ハッシュ y で長さ len_y の文字列をつないだもののハッシュ。O(log len_y)。
 static u64 concat(u64 x, u64 y, std::size_t len_y) {
  using namespace rolling_hash_internal;
  return add(mul(x, power(len_y)), y);
 }
};
