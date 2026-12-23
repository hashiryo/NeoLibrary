#pragma once
#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/util/monotone_minima.hpp"
#include "neo/base/core/util/simd.hpp"
// 凸な列どうしの min-plus convolution。c[k] = min_{i+j=k} a[i] + b[j]。
// 差分の列 a[i+1]-a[i] と b[j+1]-b[j] はどちらも広義単調増加なので、2 つを併合した列の前からの累積和が
// c の隣り合う差になる。O(n + m)。
template <class T> std::vector<T> min_plus_convolution_convex_convex(const std::vector<T>& a, const std::vector<T>& b) {
 const int n= (int)a.size(), m= (int)b.size();
 std::vector<T> c;
 if(n == 0 || m == 0) return c;
 c.resize(n + m - 1), c[0]= a[0] + b[0];
 int i= 0, j= 0, k= 1;
 while(i + 1 < n && j + 1 < m) {
  if(a[i + 1] - a[i] <= b[j + 1] - b[j]) c[k]= c[k - 1] + (a[i + 1] - a[i]), ++i;
  else c[k]= c[k - 1] + (b[j + 1] - b[j]), ++j;
  ++k;
 }
 while(i + 1 < n) c[k]= c[k - 1] + (a[i + 1] - a[i]), ++i, ++k;
 while(j + 1 < m) c[k]= c[k - 1] + (b[j + 1] - b[j]), ++j, ++k;
 return c;
}
namespace min_plus_convolution_internal {
// 値を最小値で 0 に寄せて 32 bit の道に載せられるか。和が u32 で回り込まず (a と b の幅の和)、
// 傾きの差 (a の幅の 2 倍) が int に収まり、交差の計算 (b の幅と n + m) が int に収まること。
template <class T> bool fits_32bit(T amin, T amax, T bmin, T bmax, int n, int m) {
 const __int128 ar= (__int128)amax - amin, br= (__int128)bmax - bmin;
 return ar < ((__int128)1 << 30) && ar + br + n + m < ((__int128)1 << 31);
}
// x[j] + y[j] (0 <= j < len、len >= 1) の最小値と、最小になる最初の j。和は 2^32 未満であること。
[[gnu::always_inline]] inline std::pair<std::uint32_t, int> argmin_sum(const std::uint32_t* x, const std::uint32_t* y, int len) {
#if defined(NEO_SIMD)
 if(len >= 16) {
  const auto add= [&](int k) { return _mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(x + k)), _mm256_loadu_si256((const __m256i*)(y + k))); };
  __m256i mv= add(0);
  int k= 8;
  for(; k + 8 <= len; k+= 8) mv= _mm256_min_epu32(mv, add(k));
  if(k < len) mv= _mm256_min_epu32(mv, add(len - 8));
  __m128i h= _mm_min_epu32(_mm256_castsi256_si128(mv), _mm256_extracti128_si256(mv, 1));
  h= _mm_min_epu32(h, _mm_shuffle_epi32(h, 0x4e));
  h= _mm_min_epu32(h, _mm_shuffle_epi32(h, 0xb1));
  const std::uint32_t best= std::uint32_t(_mm_cvtsi128_si32(h));
  const __m256i t= _mm256_set1_epi32(int(best));
  for(k= 0;; k+= 8) {
   const int at= std::min(k, len - 8);
   const unsigned hit= unsigned(_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(add(at), t))));
   if(hit) return {best, at + std::countr_zero(hit)};
  }
 }
#endif
 std::uint32_t best= x[0] + y[0];
 int bj= 0;
 for(int j= 1; j < len; ++j)
  if(const std::uint32_t v= x[j] + y[j]; v < best) best= v, bj= j;
 return {best, bj};
}
// 行 k の有効な列 [max(0, k-(n-1)), min(m-1, k)] を分割統治の候補の範囲に切り落とし、c[k] を作る。
// scan(k, wl, wr) は列 [wl, wr) の最小値と、最小になる最初の列を返す。
template <class T, class Scan> void convex_rows(T* c, int n, int m, const Scan& scan) {
 auto rec= [&](auto& rec, int h1, int h2, int w1, int w2) -> void {
  if(h1 == h2) return;
  const int hm= (h1 + h2) / 2;
  const int wl= std::max(w1, std::max(0, hm - (n - 1))), wr= std::min(w2, std::min(m - 1, hm) + 1);
  const auto [bv, bj]= scan(hm, wl, wr);
  c[hm]= bv;
  rec(rec, h1, hm, w1, bj + 1);
  rec(rec, hm + 1, h2, bj, w2);
 };
 rec(rec, 0, n + m - 1, 0, m);
}
}  // namespace min_plus_convolution_internal
// a が凸で b が任意の min-plus convolution。c[k] = min_{i+j=k} a[i] + b[j]。
// 行 k 列 j の値を a[k-j] + b[j] にすると (j > k や k-j >= n は最大値)、行の最小の列が行について
// 単調になるので、分割統治 (monotone_minima) で作れる。SMAWK でも作れるが、計測では 1 候補 1 評価の
// 分割統治のほうが x64 の gcc と clang の両方で 1.6 倍速かった (algo-notes の notes/dp-optimization.md)。
// ここでは monotone_minima に値を渡さず、行 k の有効な列 [max(0, k-(n-1)), min(m-1, k)] を
// 分割統治の候補の範囲に切り落とす。有効でない (k, j) を評価しないぶん、値の関数を渡す形より
// x64-gcc で 3 割ほど速い。整数で値の幅が 32 bit に収まるときは、最小値で 0 に寄せた u32 に直し、a を逆順に
// 置いて候補の範囲を 8 個ずつ比べる (行 k の列 j の値 a[k-j] + b[j] が、2 本の列の同じ向きの並びになる)。
// a[i] + b[j] が T に収まること。
template <class T> std::vector<T> min_plus_convolution_convex(const std::vector<T>& a, const std::vector<T>& b) {
 const int n= (int)a.size(), m= (int)b.size();
 std::vector<T> c;
 if(n == 0 || m == 0) return c;
 using namespace min_plus_convolution_internal;
 const int h= n + m - 1;
 if constexpr(std::is_integral_v<T>) {
  const T amin= *std::min_element(a.begin(), a.end()), amax= *std::max_element(a.begin(), a.end());
  const T bmin= *std::min_element(b.begin(), b.end()), bmax= *std::max_element(b.begin(), b.end());
  if(fits_32bit(amin, amax, bmin, bmax, n, m)) {
   std::vector<std::uint32_t> ra((std::size_t)n), bb((std::size_t)m), cv((std::size_t)h);
   for(int i= 0; i < n; ++i) ra[n - 1 - i]= std::uint32_t((__int128)a[i] - amin);
   for(int j= 0; j < m; ++j) bb[j]= std::uint32_t((__int128)b[j] - bmin);
   convex_rows(cv.data(), n, m, [&](int k, int wl, int wr) {
    const auto [v, j]= argmin_sum(ra.data() + (n - 1 - k + wl), bb.data() + wl, wr - wl);
    return std::pair<std::uint32_t, int>{v, wl + j};
   });
   const T base= amin + bmin;  // 凹の側と同じで、amin + bmin も足した値も T に収まる
   c.resize(h);
   for(int i= 0; i < h; ++i) c[i]= T(cv[i]) + base;
   return c;
  }
 }
 c.resize(h);
 convex_rows(c.data(), n, m, [&](int k, int wl, int wr) {
  int bj= wl;
  T bv= a[k - wl] + b[wl];
  for(int j= wl + 1; j < wr; ++j) {
   const T v= a[k - j] + b[j];
   if(v < bv) bv= v, bj= j;
  }
  return std::pair<T, int>{bv, bj};
 });
 return c;
}
namespace min_plus_convolution_internal {
// R(theta) の上下界。a の傾き s_y = a[y+1] - a[y] (y < n-1、広義単調減少) のうち s_y >= theta の本数。
// theta を 2^shift ずつの桶に入れ、桶ごとに R の上下界を持つ。D は傾きと閾値の型で、T の値を包む幅の型。
template <class T, class D> class SlopeRank {
 public:
  static constexpr int kBuckets= 1 << 15;
  struct Bounds {
   int low, high;
  };
  // table は kBuckets 個。a は n 個 (count = n - 1 本の傾き)。
  SlopeRank(const T* a, int n, Bounds* table): table_(table) {
   const int count= n - 1;
   if(count == 0) {
    max_= min_= D(0), shift_= 0, last_= 0, table_[0]= {0, 0};
    return;
   }
   max_= slope(a, 0), min_= slope(a, count - 1);
   // 桶の境目は D の幅を超えうるので、128 bit で作る。
   const __int128 span= (__int128)max_ - min_ + 1;  // theta は [min_, max_ + 1] を問われる
   while((span >> shift_) >= kBuckets) ++shift_;
   last_= int(span >> shift_);
   int rank= count;  // 最後に問い合わせた theta の R(theta)
   auto at_least= [&](__int128 theta) {
    while(rank > 0 && (__int128)slope(a, rank - 1) < theta) --rank;
    return rank;
   };
   for(int i= 0; i <= last_; ++i) {
    const __int128 first= (__int128)min_ + ((__int128)i << shift_);
    table_[i].high= at_least(first);
    table_[i].low= at_least(first + ((__int128)1 << shift_) - 1);
   }
  }
  // theta は [min_, max_ + 1] に挟んでから引くので、theta - min_ は span に収まる (D が 32 bit のときは、
  // 呼ぶ側が span の収まる幅を確かめてある)。
  Bounds operator()(D theta) const {
   if(theta <= min_) return table_[0];
   if(theta > max_) return table_[last_];
   return table_[int((theta - min_) >> shift_)];
  }
 private:
  static D slope(const T* a, int y) { return D(a[y + 1]) - D(a[y]); }
  Bounds* table_;
  D min_= 0, max_= 0;
  int shift_= 0, last_= 0;
};
// 走査の中の列。行 t での値は a[offset + Step t] + bias。下の entry には行 end まで勝ち、そのあとは負ける。
template <class T> struct Entry {
 int offset;
 T bias;
 int end;
};
// len 行 first, first + Step, ... を走査する (Step は +1 か -1)。列 enter_first + Step t は t < enter_count の
// t で行に加わる。c[x] = min(c[x], 行 x での包絡)。a は両側 8 個先まで読めなければならない。
template <class T, class D, int Step> class Sweep {
 public:
  Sweep(const T* a, const T* b, const SlopeRank<T, D>& rank, int first, int len, Entry<T>* stack)
      : a_(a), b_(b), rank_(rank), first_(first), len_(len), stack_(stack) {}
  void run(T* c, int enter_first, int enter_count) {
   // 加わる列は a[first - enter_first] にいる (a の最初か最後の値)。
   const T joining= a_[first_ - enter_first];
   Entry<T> top= {first_ - enter_first, b_[enter_first], len_ - 1};
   c[first_]= std::min(c[first_], joining + top.bias);
   int t= 1;
   for(; t < enter_count; ++t) {
    while(top.end < t && below_ > 0) top= stack_[--below_];
    T at_t= value(top, t);
    const int k= enter_first + Step * t;
    if(const T v= joining + b_[k]; v <= at_t) {
     top= insert({first_ - k, b_[k], 0}, t, top);
     at_t= v;
    }
    const int x= first_ + Step * t;
    c[x]= std::min(c[x], at_t);
   }
   // もう列は加わらない: 各 entry は自分の end までを持つ。
   stack_[below_++]= top;
   for(; t < len_ && below_ > 0; --below_) {
    const Entry<T>& e= stack_[below_ - 1];
    if(e.end < t) continue;
    const int x0= first_ + Step * t, x1= first_ + Step * e.end;
    t= e.end + 1;
    const int column= first_ - e.offset;  // 行 x での a の番号は x - column
    for(int x= std::min(x0, x1); x <= std::max(x0, x1); ++x) c[x]= std::min(c[x], a_[x - column] + e.bias);
   }
  }
 private:
  static constexpr int kNear= 1024;  // 列の間がこれ以下なら傾きの順位で挟む
  T value(const Entry<T>& e, int t) const { return a_[e.offset + Step * t] + e.bias; }
  bool beats(const Entry<T>& e, const Entry<T>& o, int t) const { return value(e, t) <= value(o, t); }
  // 行 t, t+1, ... で k が q に勝つ数 (最初に負けるまで、最大 8)。
  int window(const Entry<T>& k, const Entry<T>& q, int t) const {
#if defined(NEO_SIMD)
   if constexpr(std::is_same_v<T, std::uint32_t>) {
    constexpr int kShift= Step == 1 ? 0 : -7;  // Step -1 では行の値が後ろ向きに並ぶ
    const auto at= [&](const Entry<T>& e) {
     const auto* p= reinterpret_cast<const __m256i*>(a_ + (e.offset + Step * t) + kShift);
     return _mm256_add_epi32(_mm256_loadu_si256(p), _mm256_set1_epi32(int(e.bias)));
    };
    const unsigned loses= (unsigned)_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(at(k), at(q))));
    if constexpr(Step == 1) return std::countr_zero(loses | 0x100u);
    else return std::countl_zero(loses << 24 | 0x800000u);
   }
#endif
   int m= 0;
   for(; m < 8; ++m)
    if(!beats(k, q, t + m)) break;
   return m;
  }
  // [lo, hi) で k が q に勝つ最後の行。lo で k は勝ち、hi では負ける。
  int crossing(const Entry<T>& k, const Entry<T>& q, int lo, int hi) const {
   if(const int d= Step * (q.offset - k.offset); d <= kNear) {
    const D gap= D(k.bias) - D(q.bias);
    D theta= gap / D(d);
    if(theta * D(d) < gap) ++theta;  // ceil(gap / d)
    // 後ろ向きの走査では、k の a での位置は t とともに下がる: k は位置 >= R + d で勝ち、<= R で負ける。
    // R = R(1 - theta)。
    const auto r= rank_(Step == 1 ? theta : D(1) - theta);
    const int offset= k.offset;
    const int wins= Step == 1 ? r.low - d - offset : offset - r.high - d;
    const int loses= Step == 1 ? r.high - offset : offset - r.low;
    lo= std::max(lo, wins);
    hi= std::min(hi, loses);
    // 挟みが [lo, hi] の外を指しても、読む行を走査の内側に保つ (a の余白の外を読まない)。
    lo= std::min(lo, len_ - 1);
    hi= std::max(hi, lo);
   }
   int m= window(k, q, lo);
   if(m == 8 && hi - lo > 8) {
    lo+= 7;
    while(hi - lo > 8) {
     const int mid= lo + (hi - lo) / 2;
     (beats(k, q, mid) ? lo : hi)= mid;
    }
    m= window(k, q, lo);
   }
   return lo + m - 1;
  }
  // 列 k が行 t で加わる (t で q に勝つ。q は上)。新しい上を返す。
  Entry<T> insert(Entry<T> k, int t, Entry<T> q) {
   int lo= t;  // k が q に勝つ行
   for(;;) {
    if(!beats(k, q, q.end)) {
     // 前提 (a が凹) が破れた入力でも、行を走査の内側に保つ (a の余白の外を読まない)。
     k.end= std::min(crossing(k, q, lo, q.end), len_ - 1);
     stack_[below_++]= q;
     return k;
    }
    lo= q.end;  // k はそこで q に勝ち、q はその下の entry に勝つ
    if(below_ == 0) {
     k.end= len_ - 1;
     return k;
    }
    q= stack_[--below_];
   }
  }
  const T* a_;
  const T* b_;
  const SlopeRank<T, D>& rank_;
  int first_, len_;
  Entry<T>* stack_;  // 上の下にある entry
  int below_= 0;
};
// 傾き a[y+1] - a[y] が広義単調減少 (a が凹) か。
// sweeper の走査は、これが成り立つときだけ答えを保証する。
template <class T, class D> bool is_concave(const T* a, int n) {
 for(int y= 1; y + 1 < n; ++y)
  if(D(a[y + 1]) - D(a[y]) > D(a[y]) - D(a[y - 1])) return false;
 return true;
}
// ap は値の列 (両側 8 個の余白つき)、bp は b の列。塊ごとに前向きと後ろ向きの走査で c を作る。
template <class T, class D> std::vector<T> sweeper(const T* ap, const T* bp, int n, int m) {
 const int count= n + m - 1;
 std::vector<T> c(count, std::numeric_limits<T>::max());
 std::vector<typename SlopeRank<T, D>::Bounds> table(SlopeRank<T, D>::kBuckets);
 std::vector<Entry<T>> stack(std::min(n, m));
 // a が凹でないと、塊ごとの走査 (1 回しか交わらない包絡) の答えは保証されない。
 // 全域を見れば答えは正確だが O(n m) なので、n m が小さいときだけ確かめて、そうなら全域で答える。
 // 大きいときは走査の答えを返す (読む範囲は走査の内側に保つので、範囲外の読み込みはしない)。
 if((long long)n * m <= (1LL << 20) && !is_concave<T, D>(ap, n)) {
  for(int i= 0; i < n; ++i)
   for(int j= 0; j < m; ++j) {
    const T v= ap[i] + bp[j];
    if(v < c[i + j]) c[i + j]= v;
   }
  return c;
 }
 const SlopeRank<T, D> rank(ap, n, table.data());
 for(int j0= 0; j0 < m; j0+= n) {
  const int j1= std::min(m, j0 + n);
  Sweep<T, D, 1>(ap, bp, rank, j0, n, stack.data()).run(c.data(), j0, j1 - j0);
  Sweep<T, D, -1>(ap, bp, rank, j1 + n - 2, n, stack.data()).run(c.data(), j1 - 1, j1 - j0);
 }
 return c;
}
// 前の形: 階段を長い辺で半分に切る分割統治。浮動小数点数の費用に使う (丸めで交差の単調性が崩れても、
// こちらは各行を候補の範囲で素直に走査する)。
template <class T> std::vector<T> staircase(const std::vector<T>& a, const std::vector<T>& b) {
 const int n= (int)a.size(), m= (int)b.size();
 const int h= n + m - 1;
 // 行 x の有効な列 [y_min[x], y_max[x]] と、列 y の有効な行 [x_min[y], x_max[y]]。
 std::vector<int> y_min(h), y_max(h), x_min(m), x_max(m);
 for(int x= 0; x < h; ++x) y_min[x]= std::max(0, x - (n - 1)), y_max[x]= std::min(m - 1, x);
 for(int y= 0; y < m; ++y) x_min[y]= y, x_max[y]= y + n - 1;
 std::vector<T> c(h, std::numeric_limits<T>::max());
 auto rf= [&](auto& rf, int x1, int x2, int y1, int y2) -> void {
  // 矩形が全部有効なら、列を逆順にして Monge にし、monotone_minima で引く。
  if(y_max[x1] >= y2 && y1 >= y_min[x2]) {
   auto value= [&](int i, int jj) -> T {
    const int y= y2 - jj;
    return a[(x1 + i) - y] + b[y];
   };
   auto best= monotone_minima<T>(x2 - x1 + 1, y2 - y1 + 1, value);
   for(int i= 0, ie= x2 - x1; i <= ie; ++i)
    if(const T v= value(i, best[i]); v < c[x1 + i]) c[x1 + i]= v;
   return;
  }
  // 小さい矩形は素朴に見る。
  if((long long)(x2 - x1) * (y2 - y1) < 1000) {
   for(int x= x1; x <= x2; ++x)
    for(int y= std::max(y_min[x], y1), ye= std::min(y_max[x], y2); y <= ye; ++y)
     if(const T v= a[x - y] + b[y]; v < c[x]) c[x]= v;
   return;
  }
  // 長いほうの辺で半分に切る。切り口の階段の端で、子の範囲を狭める。
  if(x2 - x1 > y2 - y1) {
   const int xm= (x1 + x2) / 2;
   const int ny2= std::min(y_max[xm], y2);
   if(y1 <= ny2) rf(rf, x1, xm, y1, ny2);
   const int ny1= std::max(y_min[xm], y1);
   if(ny1 <= y2) rf(rf, xm + 1, x2, ny1, y2);
  } else {
   const int ym= (y1 + y2) / 2;
   const int nx2= std::min(x_max[ym], x2);
   if(x1 <= nx2) rf(rf, x1, nx2, y1, ym);
   const int nx1= std::max(x_min[ym], x1);
   if(nx1 <= x2) rf(rf, nx1, x2, ym + 1, y2);
  }
 };
 rf(rf, 0, h - 1, 0, m - 1);
 return c;
}
}
// a が凹で b が任意の min-plus convolution。c[k] = min_{i+j=k} a[i] + b[j]。
// 列 j を曲線 f_j(x) = a[x-j] + b[j] とみなす。a の傾きが広義単調減少なので、2 列 j < j' の値の差は x に
// ついて単調になり、包絡は 1 回しか交わらない。列を長さ n の塊に切り、塊の中の行を、列の始まりを担当する
// 前向きの走査と、列の終わりを担当する後ろ向きの走査の 2 回で覆う。各 entry は下の entry との交差を持ち、
// 交差は a の傾きの順位の表で挟んでから、8 行ずつの比較の二分法で詰める。O((n + m) log) だが、表の挟みが
// 強いほど詰める回数が減る。整数で値の幅が 32 bit に収まるときは、最小値で 0 に寄せた値を u32 に入れて、
// 8 行ずつの比較を AVX2 で回す。浮動小数点数の費用は前の形 (階段を長い辺で半分に切る分割統治) のまま。
// a の傾きが広義単調減少でないときは、この覆いの前提が成り立たない。
// n m が 2^20 以下なら全域の走査で正確な答えを返し、それより大きいときは走査の答えを返す (範囲外の読み込みはしない)。
// a[i] + b[j] が T に収まること。
template <class T> std::vector<T> min_plus_convolution_concave(const std::vector<T>& a, const std::vector<T>& b) {
 const int n= (int)a.size(), m= (int)b.size();
 std::vector<T> c;
 if(n == 0 || m == 0) return c;
 using namespace min_plus_convolution_internal;
 if constexpr(std::is_integral_v<T>) {
  // 値の幅を O(n + m) で見て、最小値で 0 に寄せた値を 32 bit の道に載せられるかを確かめる。
  const T amin= *std::min_element(a.begin(), a.end()), amax= *std::max_element(a.begin(), a.end());
  const T bmin= *std::min_element(b.begin(), b.end()), bmax= *std::max_element(b.begin(), b.end());
  if(fits_32bit(amin, amax, bmin, bmax, n, m)) {
   std::vector<std::uint32_t> abuf((size_t)n + 16, 0), bbuf((size_t)m);
   std::uint32_t* ap= abuf.data() + 8;
   for(int i= 0; i < n; ++i) ap[i]= std::uint32_t((__int128)a[i] - amin);
   for(int j= 0; j < m; ++j) bbuf[j]= std::uint32_t((__int128)b[j] - bmin);
   const std::vector<std::uint32_t> cv= sweeper<std::uint32_t, std::int32_t>(ap, bbuf.data(), n, m);
   // 答えは amin + bmin に cv[i] を足したもの。amin + bmin は a[imin] + b[jmin] なので T に収まり、
   // 足した値も T に収まる (a[i] + b[j] が T に収まるという前提)。ここを 128 bit にすると写す値が
   // ベクトル化されないので、T で足す。
   const T base= amin + bmin;
   c.resize((size_t)n + m - 1);
   for(int i= 0; i < n + m - 1; ++i) c[i]= T(cv[i]) + base;
   return c;
  }
  // 32 bit に収まらない: T のまま、傾きと閾値を 128 bit で持って走査する (比較はスカラー)。
  std::vector<T> abuf((size_t)n + 16, T(0));
  T* ap= abuf.data() + 8;
  std::copy(a.begin(), a.end(), ap);
  return sweeper<T, __int128>(ap, b.data(), n, m);
 } else {
  return staircase(a, b);
 }
}
// 呼ぶ側が、a と b をそれぞれの最小値で 0 に寄せた u32 に直してあるときの口。a は n 個の値の前後 8 個ずつを
// 余白に取った先頭を渡す (sweeper が a の前後 8 個先まで読む)。b は m 個 (余白は要らない)。返すのは 0 に寄せた
// 答えで、c[k] = min_{i+j=k} a[i] + b[j]。呼ぶ側が amin + bmin を足すと元の値の和になる。
// fits_32bit と同じ条件 (a の幅 < 2^30、a の幅 + b の幅 + n + m < 2^31) を満たすことは呼ぶ側の責任で、
// ここでは確かめない。中では sweeper を直に呼ぶので、最小と最大の走査と u32 への直しはしない。
inline std::vector<std::uint32_t> min_plus_convolution_concave_shifted(const std::uint32_t* a, const std::uint32_t* b, int n, int m) {
 std::vector<std::uint32_t> c;
 if(n == 0 || m == 0) return c;
 return min_plus_convolution_internal::sweeper<std::uint32_t, std::int32_t>(a, b, n, m);
}
