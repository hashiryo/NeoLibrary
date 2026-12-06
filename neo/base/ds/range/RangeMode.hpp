#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
// 差を取る核は、AVX2 が使えるとき (x86) と、SIMDe で 8 個ずつ組める ARM などで回す。SIMDe を通すと
// 1 個ずつ回すより 3 倍速い (手元の Apple M2 Max、n = 10^5、種類数 316、query 10^5 で 34.1 対 10.2 ms)。
#if defined(__AVX2__) || defined(USE_SIMDE) || defined(SIMDE_ENABLE_NATIVE_ALIASES)
#define NEO_RANGE_MODE_SIMD 1
#if defined(USE_SIMDE) || defined(SIMDE_ENABLE_NATIVE_ALIASES)
#include <simde/x86/avx2.h>
#else
#include <immintrin.h>
#endif
#endif
#include "neo/base/core/util/alloc.hpp"
#include "neo/base/core/util/compress.hpp"
// 静的な列について、区間 [l, r) の最頻値とその出現回数を答える。値の型 T は < で比べられればよい (座標圧縮する)。
// 返す最頻値が複数あるときは、どれを返してもよい。0 <= l < r <= N。
// 作るときに値の種類数 k と、全体の最頻値の回数 F、頻度が layer_capacity を超える値 (重い値) の分布を見て、次の道を 1 つ選ぶ。
//   - k = 1、F = 1 (全部違う値)、k = 2: 専用の O(1) の道
//   - F <= 256: 頻度ごとの層 (値の出現位置の列の控え) の道
//   - 重い値が 128 種類以下で 4 × (重い値の数) <= k のとき、k が 1024 を超えるか、重い値の合計が列の 1/4 以上なら、
//     層と重い値の頻度表の道
//   - k <= 1024: 16 個ごとの頻度表 (16 bit) の差で数える道 (16 個ずつ)
//   - それ以外: ブロックの組ごとの最頻値の表の道。端数は出現位置の列と、その中での番号で数える。
// 頻度表とブロックの表の道では、全体の最頻値の値の出現が狭いとき、区間がそれを丸ごと含むかを O(1) で見る控え
// (certificate) も作る。どの道も構築は列だけで決まり、query は const で、確保も変更もしない。
// 方式は Library Checker の提出 403022 (nandhagk、https://judge.yosupo.jp/submission/403022) の range mode から
// 借りて、NeoLibrary の書き方で書き直したもの。境目の値は、Library Checker のデータと、境目の前後を狙った分布で
// 手元 (Apple M2 Max、SIMDe を切ったスカラーと通した SIMDe の両方) で測って決め直した。重い値を分ける件と
// 頻度表の道の間に層の道を先に見る順にしたのは、k = 1024 でも F が小さいときは層が 10 倍以上速いため。
// procon-judge の yosupo-static-range-mode-query の同じ束の x64-gcc で、その提出の写しは 11.1 ms で首位だった
// (algo-notes の notes/non-monoid-range-queries.md)。
namespace range_mode_internal {
using u32= std::uint32_t;
using u64= std::uint64_t;
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
template <class T> using Vec= std::vector<T, alloc_internal::Alloc<T>>;
// どの要素も使う前に必ず書く表に使う。vector の resize の 0 埋めを省く (libstdc++ も、std::allocator
// 以外の確保器の construct を通すので 0 で埋めない)。
template <class T> using VecNoInit= std::vector<T, alloc_internal::AllocNoInit<T>>;
// 答えの候補 (値の番号と回数)。
struct Best {
 u32 id= 0;
 int count= 0;
};
enum class Strategy: unsigned char { empty, constant, distinct, binary, dense, layers, heavy, blocks };
// 道の選択の境目。手元の測定 (n = 10^5、問い 10^5) で決めた値。
inline constexpr int dense_capacity= 1024;  // 種類数がこれ以下なら、頻度表の道を考える (1 回の問いが k/8 に比例する)
inline constexpr int layer_capacity= 256;   // 頻度がこれより大きい値を重い値として分ける。層の表は N × 255 × 2 byte まで
inline constexpr int heavy_capacity= 128;   // 重い値がこれ以下なら、重い値の頻度表も作る (N × 128 × 2 byte まで。頻度が 65536 回以上の値は 32 bit で別に持つ)
inline constexpr int dense_block= 16;       // 頻度表の 1 行の長さ (2 の冪)
// last[i] - first[i] (回数) の最大の番号と回数を返す。Store なら回数を作業用の領域に書く。
// 8 個ずつ回せる環境 (x86 の AVX2 と、SIMDe を渡した ARM など) では 8 個ずつ、ほかは 1 個ずつ回す。
template <bool Store> [[gnu::always_inline]] inline Best difference(const u32* first, const u32* last, u32* scratch, int m) { Best res;
 int i= 0;
#if defined(NEO_RANGE_MODE_SIMD)
 if(m >= 8) {
  __m256i vmax= _mm256_setzero_si256(), vid= _mm256_setzero_si256(), lane= _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
  for(; i + 8 <= m; i+= 8) {
   const __m256i d= _mm256_sub_epi32(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(last + i)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(first + i)));
   if constexpr(Store) _mm256_storeu_si256(reinterpret_cast<__m256i*>(scratch + i), d);
   const __m256i up= _mm256_cmpgt_epi32(d, vmax);
   vmax= _mm256_max_epi32(vmax, d);
   vid= _mm256_blendv_epi8(vid, lane, up);
   lane= _mm256_add_epi32(lane, _mm256_set1_epi32(8));
  }
  // 8 個ずつの最大を 1 つに畳み、最大になった最初のレーンの番号を引く。
  __m128i r= _mm_max_epi32(_mm256_castsi256_si128(vmax), _mm256_extracti128_si256(vmax, 1));
  r= _mm_max_epi32(r, _mm_shuffle_epi32(r, 0x4e));
  r= _mm_max_epi32(r, _mm_shuffle_epi32(r, 0xb1));
  const int mx= _mm_cvtsi128_si32(r);
  const u32 mask= u32(_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(vmax, _mm256_set1_epi32(mx)))));
  alignas(32) int idx[8];
  _mm256_store_si256(reinterpret_cast<__m256i*>(idx), vid);
  res= {u32(idx[__builtin_ctz(mask)]), mx};
 }
#endif
 for(; i < m; ++i) {
  const u32 d= last[i] - first[i];
  if constexpr(Store) scratch[i]= d;
  if(int(d) > res.count) res= {u32(i), int(d)};
 }
 return res;
}
// 16 bit の列の差の最大と番号。値は 65536 で巻き戻るので、差も 16 bit で巻き戻してから広げる
// (値が 65536 未満どうしなら正しい)。Store なら差を 32 bit で作業領域にも書く。
// 8 個ずつ回せる環境では 16 lane ずつ、ほかは 1 個ずつ回す。
template <bool Store> [[gnu::always_inline]] inline Best difference16(const std::uint16_t* first, const std::uint16_t* last, u32* scratch, int m) { Best res;
 int i= 0;
#if defined(NEO_RANGE_MODE_SIMD)
 if(m >= 16) {
  __m256i vmax= _mm256_setzero_si256(), vid= _mm256_setzero_si256();
  __m256i lane= _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
  for(; i + 16 <= m; i+= 16) {
   const __m256i d= _mm256_sub_epi16(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(last + i)), _mm256_loadu_si256(reinterpret_cast<const __m256i*>(first + i)));
   if constexpr(Store) {
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(scratch + i), _mm256_cvtepu16_epi32(_mm256_castsi256_si128(d)));
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(scratch + i + 8), _mm256_cvtepu16_epi32(_mm256_extracti128_si256(d, 1)));
   }
   const __m256i nmax= _mm256_max_epu16(vmax, d);
   const __m256i up= _mm256_cmpeq_epi16(nmax, d);
   const __m256i gt= _mm256_andnot_si256(_mm256_cmpeq_epi16(nmax, vmax), up);
   vmax= nmax;
   vid= _mm256_blendv_epi8(vid, lane, gt);
   lane= _mm256_add_epi16(lane, _mm256_set1_epi16(16));
  }
  // 16 lane の最大を 1 つに畳み、最大になった最初のレーンの番号を引く。
  __m128i r= _mm_max_epu16(_mm256_castsi256_si128(vmax), _mm256_extracti128_si256(vmax, 1));
  r= _mm_max_epu16(r, _mm_shuffle_epi32(r, 0x4e));
  r= _mm_max_epu16(r, _mm_shuffle_epi32(r, 0xb1));
  r= _mm_max_epu16(r, _mm_shufflelo_epi16(r, 0x4e));
  r= _mm_max_epu16(r, _mm_shufflelo_epi16(r, 0xb1));
  const int mx= _mm_extract_epi16(r, 0);
  const unsigned mask= (unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi16(vmax, _mm256_set1_epi16((short)mx)));
  alignas(32) std::uint16_t idx[16];
  _mm256_store_si256(reinterpret_cast<__m256i*>(idx), vid);
  res= {u32(idx[__builtin_ctz(mask) >> 1]), mx};
 }
#endif
 for(; i < m; ++i) {
  const u32 d= u32(std::uint16_t(last[i] - first[i]));
  if constexpr(Store) scratch[i]= d;
  if(int(d) > res.count) res= {u32(i), int(d)};
 }
 return res;
}
// 4 byte 以下の整数の並べ替えの鍵。値の順が符号なしの順になるよう、符号付きの値は最上位 bit を反転する。
template <class T> [[gnu::always_inline]] inline u32 sort_key(T x) {
 if constexpr(std::is_signed_v<T>) return u32(std::int32_t(x)) ^ 0x80000000u;
 else return u32(x);
}
// sort_key の逆。
template <class T> [[gnu::always_inline]] inline T from_key(u32 x) {
 if constexpr(std::is_signed_v<T>) return T(std::int32_t(x ^ 0x80000000u));
 else return T(x);
}
}  // namespace range_mode_internal
template <class T> class RangeMode {
 using u32= std::uint32_t;
 using u64= std::uint64_t;
 using Best= range_mode_internal::Best;
 using Strategy= range_mode_internal::Strategy;
 // 値の昇順の表。位置 -> その番号と、値ごとの出現位置の列 (値の順、位置の昇順) と、位置のその列の中での番号
 // (列全体で数える)、値ごとの先頭。
 std::vector<T> dict_;
 std::vector<u32> ids_, pos_, rank_, off_;
 Strategy strategy_= Strategy::empty;
 int n_= 0, max_freq_= 0;
 u32 global_= 0;
 // 種類数が 2 のときの、値 0 の頻度の行 (位置の接頭辞)。
 range_mode_internal::VecNoInit<u32> prefix_;
 // 頻度表の道。16 個 (種類数が 8 以下のときは 1 個) ごとの頻度の行を 16 bit で持ち、頻度が 65536 回以上の
 // 値 (N / 65536 個以下) だけ 32 bit の行を別に持つ。16 bit の差は 65536 で巻き戻るので、その値の欄は 0 に
 // して差の最大に混ぜない。行はすべて書く (0 行目だけ 0 にする)。
 range_mode_internal::VecNoInit<std::uint16_t> dense16_;
 range_mode_internal::VecNoInit<u32> dense_big_;
 std::vector<u32> dense_big_ids_;
 int dense_stride_= 0, dense_shift_= 0, dense_block_= 1, dense_rows_= 0, dense_big_stride_= 0;
 // 層の道。層は位置ごとに、軽い値だけで f = 2..light_max_ 個をちょうど含む最短の区間の右端を持つ。
 // 右端は 16 bit の下位を layers_ に、16 bit を超える分を layer_cut_ の行ごとの境目で持つ (行の中で右端は
 // 単調なので、段の変わり目だけ分かる)。行は i からの残りの出現が足りる長さだけ持ち、layer_row_ が
 // 1 語で (始まり, 長さ) を返す。表は位置あたり 2 byte に、行ごとの 8 byte と段の境目の N/65536 byte を
 // 足したものになる。行の始まりは 32 bit に詰めるので、N × 255 が 2^32 を超える大きさ (表が 8 GB を
 // 超える) は扱わない。
 range_mode_internal::VecNoInit<std::uint16_t> layers_;
 range_mode_internal::VecNoInit<u64> layer_row_;
 range_mode_internal::VecNoInit<std::uint8_t> layer_cut_;
 int layer_stride_= 0, layer_levels_= 1, light_max_= 0;
 // 層の道で重い値を分けたときの、重い値の頻度の行 (位置の接頭辞)。行はすべて書く (0 行目だけ 0 にする)。
 // 頻度が 65536 未満の値は 16 bit で持ち、差は 16 bit で巻き戻して取る。65536 回以上の値は数が
 // 少ないので、その値だけ 32 bit の行を持つ (heavy_big_prefix_)。
 range_mode_internal::VecNoInit<std::uint16_t> heavy_prefix_;
 std::vector<u32> heavy_ids_;
 range_mode_internal::VecNoInit<u32> heavy_big_prefix_;
 std::vector<u32> heavy_big_ids_;
 int heavy_stride_= 0, heavy_big_stride_= 0;
 // ブロックの組の表の道。
 std::vector<Best> block_mode_;
 std::vector<u32> block_row_;
 int block_shift_= 0, block_width_= 1;
 // 全体の最頻値の値の出現が狭いときの控え。cert_[l] は、最初の出現が l 以降で、最後の出現が最小の値の最後の出現。
 std::vector<u32> cert_;
 void compress_ids(const std::vector<T>& a) {
  ids_.resize(n_);
  if constexpr(std::is_integral_v<T> && !std::is_same_v<T, bool>) {
#if defined(__AVX2__)
   std::vector<T> b(a);
   dict_= compress(b);
   for(int i= 0; i < n_; ++i) ids_[i]= u32(b[i]);
#else
   if constexpr(sizeof(T) <= 4) {
    if(!compress_ids_hash(a)) compress_ids_radix(a);
   } else {
    std::vector<T> b(a);
    dict_= compress(b);
    for(int i= 0; i < n_; ++i) ids_[i]= u32(b[i]);
   }
#endif
  } else {
   std::vector<int> ord(n_);
   std::iota(ord.begin(), ord.end(), 0);
   std::sort(ord.begin(), ord.end(), [&](int i, int j) { return a[i] < a[j]; });
   dict_.reserve(n_);
   dict_.push_back(a[ord[0]]);
   ids_[ord[0]]= 0;
   for(int p= 1; p < n_; ++p) {
    if(a[ord[p - 1]] < a[ord[p]]) dict_.push_back(a[ord[p]]);
    ids_[ord[p]]= u32(dict_.size() - 1);
   }
  }
 }
#if !defined(__AVX2__)
 // 種類数が 1024 以下のとき用の、ハッシュで番号を振る道。1024 種類を超えた時点で false を返し、ids_ には
 // 手を付けない。小さい種類数の列では radix の固定の費用 (桁の配列 512 KB と 2 回の振り分け) より速い
 // (手元の arm で n = 10^5、種類数 264 のとき 0.17 対 0.76 ms)。
 bool compress_ids_hash(const std::vector<T>& a) {
  static_assert(sizeof(T) <= 4);
  constexpr u32 LIM= 1024, B= 12, S= 1u << B;
  const auto slot= [](u32 x) { return (x * 0x9E3779B1u) >> (32 - B); };
  std::vector<u64> tab(S, 0);  // 上位 32 bit が値の鍵、下位 32 bit が印 (0 は空、埋まったら 1、あとで順位 + 1)
  u32 k= 0;
  for(int i= 0; i < n_; ++i) {
   const u32 x= range_mode_internal::sort_key(a[i]);
   const u64 want= u64(x) << 32 | 1;
   for(u32 h= slot(x);; h= (h + 1) & (S - 1)) {
    const u64 y= tab[h];
    if(y == want) break;
    if(!y) {
     if(++k > LIM) return false;
     tab[h]= want;
     break;
    }
   }
  }
  // 鍵を値の順に並べ、表の印を順位に書き換えてから、各要素に順位を振る。
  std::vector<u32> xs;
  xs.reserve(k);
  for(u32 h= 0; h < S; ++h)
   if(tab[h]) xs.push_back(u32(tab[h] >> 32));
  std::sort(xs.begin(), xs.end());
  dict_.reserve(k);
  for(u32 r= 0; r < k; ++r) {
   dict_.push_back(range_mode_internal::from_key<T>(xs[r]));
   u32 h= slot(xs[r]);
   while(u32(tab[h] >> 32) != xs[r]) h= (h + 1) & (S - 1);
   tab[h]= u64(xs[r]) << 32 | (r + 1);
  }
  for(int i= 0; i < n_; ++i) {
   const u32 x= range_mode_internal::sort_key(a[i]);
   u32 h= slot(x);
   while(u32(tab[h] >> 32) != x) h= (h + 1) & (S - 1);
   ids_[i]= u32(tab[h]) - 1;
  }
  return true;
 }
 // 4 byte 以下の整数を、値と位置の組の radix sort で座標圧縮する。AVX2 の無い環境では compress の核が
 // SIMDe を通るので、この振り分けより 2 倍ほど遅い (手元の arm で n = 10^5、種類数 5 万のとき 1.15 対
 // 0.54 ms)。同じ値どうしの順は問わないので、鍵の下位 16 bit、上位 16 bit の 2 回で値の順に並ぶ。
 void compress_ids_radix(const std::vector<T>& a) {
  static_assert(sizeof(T) <= 4);
  std::vector<u64> ord(n_), tmp(n_);
  for(int i= 0; i < n_; ++i) ord[i]= u64(range_mode_internal::sort_key(a[i])) << 32 | u32(i);
  // 下位 16 bit と上位 16 bit の桁を 1 回の走査で数え、下位から順に 2 回振り分ける。
  std::vector<u32> lo(std::size_t(1) << 16), hi(std::size_t(1) << 16);
  for(int i= 0; i < n_; ++i) {
   const u32 k= u32(ord[i] >> 32);
   ++lo[k & 0xFFFF], ++hi[k >> 16];
  }
  u32 s= 0;
  for(int d= 0; d < 65536; ++d) s+= lo[d], lo[d]= s;
  for(int i= n_; i--;) tmp[--lo[(ord[i] >> 32) & 0xFFFF]]= ord[i];
  s= 0;
  for(int d= 0; d < 65536; ++d) s+= hi[d], hi[d]= s;
  for(int i= n_; i--;) ord[--hi[tmp[i] >> 48]]= tmp[i];
  dict_.reserve(n_);
  u32 id= 0;
  dict_.push_back(a[u32(ord[0])]);
  ids_[u32(ord[0])]= 0;
  for(int i= 1; i < n_; ++i) {
   const u64 x= ord[i], y= ord[i - 1];
   if((x >> 32) != (y >> 32)) dict_.push_back(a[u32(x)]), ++id;
   ids_[u32(x)]= id;
  }
 }
#endif
 // 値ごとの出現位置の列 (値の順、位置の昇順) と、位置のその列の中での番号 (列全体で数える)、値ごとの先頭。
 void build_occurrences(const std::vector<u32>& cnt) {
  const int k= (int)dict_.size();
  off_.assign(k + 1, 0);
  for(int id= 0; id < k; ++id) off_[id + 1]= off_[id] + cnt[id];
  pos_.resize(n_), rank_.resize(n_);
  std::vector<u32> cur(off_.begin(), off_.end() - 1);
  for(int i= 0; i < n_; ++i) {
   const u32 id= ids_[i], j= cur[id]++;
   pos_[j]= u32(i), rank_[i]= j;
  }
 }
 // 全体の最頻値の値の出現が狭ければ、区間がそれを丸ごと含むかを O(1) で見る控えを作る。
 void build_cert(const std::vector<u32>& cnt) {
  const int k= (int)dict_.size();
  std::vector<u32> first(k, u32(n_)), last(k, 0);
  for(int i= 0; i < n_; ++i) {
   const u32 id= ids_[i];
   if(int(first[id]) == n_) first[id]= u32(i);
   last[id]= u32(i);
  }
  bool useful= false;
  for(int id= 0; id < k && !useful; ++id)
   if(int(cnt[id]) == max_freq_ && int(last[id] - first[id]) + 1 <= n_ / 4) useful= true;
  if(!useful) return;
  cert_.assign(n_, u32(n_));
  for(int id= 0; id < k; ++id)
   if(int(cnt[id]) == max_freq_) cert_[first[id]]= last[id];
  u32 best= u32(n_);
  for(int i= n_; i--;) cert_[i]= best= std::min(best, cert_[i]);
 }
 void build_binary() {
  strategy_= Strategy::binary;
  prefix_.assign(n_ + 1, 0);
  for(int i= 0; i < n_; ++i) prefix_[i + 1]= prefix_[i] + (ids_[i] == 0);
 }
 void build_dense(const std::vector<u32>& cnt) {
  const int k= (int)dict_.size();
  strategy_= Strategy::dense;
  dense_stride_= (k + 7) & ~7;
  dense_block_= k <= 8 ? 1 : range_mode_internal::dense_block;
  dense_shift_= (int)std::countr_zero(u32(dense_block_));
  dense_rows_= (n_ >> dense_shift_) + 1;
  // 頻度が 65536 回以上の値 (N / 65536 個以下) は、16 bit の差が巻き戻るので 32 bit の行を別に持つ。
  // 16 bit の表のその欄は 0 のままにして、差の最大に混ぜない。
  dense_big_ids_.clear();
  for(int id= 0; id < k; ++id)
   if(cnt[id] >= 0x10000) dense_big_ids_.push_back(u32(id));
  dense_big_stride_= (int)dense_big_ids_.size();
  // 行 1 以降はまるごと書き、行 0 だけ 0 にする。
  dense16_.resize(std::size_t(dense_rows_) * dense_stride_);
  std::fill_n(dense16_.data(), dense_stride_, 0);
  if(dense_big_stride_) {
   dense_big_.resize(std::size_t(dense_rows_) * dense_big_stride_);
   std::fill_n(dense_big_.data(), dense_big_stride_, 0);
  }
  std::array<u32, range_mode_internal::dense_capacity> counts{};
  for(int i= 0; i < n_; ++i) {
   ++counts[ids_[i]];
   if(((i + 1) & (dense_block_ - 1)) == 0) {
    const std::size_t row= (i + 1) >> dense_shift_;
    std::uint16_t* dst= dense16_.data() + row * dense_stride_;
    for(int id= 0; id < dense_stride_; ++id) dst[id]= std::uint16_t(counts[id]);
    for(int j= 0; j < dense_big_stride_; ++j) {
     dst[dense_big_ids_[j]]= 0;
     dense_big_[row * dense_big_stride_ + j]= counts[dense_big_ids_[j]];
    }
   }
  }
  build_cert(cnt);
 }
 void build_layers(const std::vector<int>& heavy_of, std::vector<u32> heavy_ids, const std::vector<u32>& cnt, bool split) {
  strategy_= split ? Strategy::heavy : Strategy::layers;
  build_occurrences(cnt);
  if(split) {
   // 頻度が 65536 未満の重い値は接頭辞の下位 16 bit だけを持ち、差は 16 bit で巻き戻して取る。
   // 65536 回以上の値は数が少ないので、その値だけ 32 bit の接頭辞を持つ。
   std::vector<int> lane_of(heavy_ids.size(), -1), blane_of(heavy_ids.size(), -1);
   for(int h= 0; h < (int)heavy_ids.size(); ++h) {
    if(cnt[heavy_ids[h]] < 0x10000) lane_of[h]= (int)heavy_ids_.size(), heavy_ids_.push_back(heavy_ids[h]);
    else blane_of[h]= (int)heavy_big_ids_.size(), heavy_big_ids_.push_back(heavy_ids[h]);
   }
   heavy_stride_= (int)heavy_ids_.size();
   if(heavy_stride_ > 2) heavy_stride_= (heavy_stride_ + 15) & ~15;
   heavy_big_stride_= (int)heavy_big_ids_.size();
   // 行 1 以降はまるごと書き、行 0 だけ 0 にする。
   heavy_prefix_.resize(std::size_t(n_ + 1) * heavy_stride_);
   std::fill_n(heavy_prefix_.data(), heavy_stride_, 0);
   heavy_big_prefix_.resize(std::size_t(n_ + 1) * heavy_big_stride_);
   std::fill_n(heavy_big_prefix_.data(), heavy_big_stride_, 0);
   std::array<u32, range_mode_internal::heavy_capacity> hl{}, hb{};
   for(int i= 0; i < n_; ++i) {
    const int h= heavy_of[ids_[i]];
    if(h >= 0) (lane_of[h] >= 0 ? hl[lane_of[h]] : hb[blane_of[h]])+= 1;
    std::uint16_t* lo= heavy_prefix_.data() + std::size_t(i + 1) * heavy_stride_;
    for(int j= 0; j < heavy_stride_; ++j) lo[j]= std::uint16_t(hl[j]);
    if(heavy_big_stride_) std::copy_n(hb.data(), heavy_big_stride_, heavy_big_prefix_.data() + std::size_t(i + 1) * heavy_big_stride_);
   }
  }
  layer_stride_= light_max_ > 1 ? light_max_ - 1 : 0;
  if(layer_stride_ == 0) return;
  // 右端は 16 bit の下位と、65536 ごとの段に分ける。行の中では右端が単調なので、段の変わり目だけ持つ。
  layer_levels_= (int)(u32(n_) >> 16) + 1;  // 番兵の n_ まで収まる段の数
  const int cuts= layer_levels_ - 1;
  // 行 i は、i からの残りの出現が足りる f までしか持たない。残りの最大の回数は i を左に動かすと 1 ずつ増える。
  layer_row_.resize(n_);
  int maxf= 0;
  std::size_t cells= 0;
  for(int i= n_; i--;) {
   const u32 id= ids_[i], rk= rank_[i];
   if(heavy_of[id] < 0) maxf= std::max(maxf, int(off_[id + 1] - rk));
   const int len= std::min(layer_stride_, maxf > 1 ? maxf - 1 : 0);
   layer_row_[i]= u64(cells) | (u64(u32(len)) << 32);
   cells+= len;
  }
  layers_.resize(cells);
  layer_cut_.resize(std::size_t(n_) * cuts);
  std::array<u32, range_mode_internal::layer_capacity> best;
  std::fill_n(best.data(), layer_stride_, u32(n_));
  // 行 i は、軽い値だけで f = 2..light_max_ 個をちょうど含む、i から始まる最短の区間の右端を持つ。
  for(int i= n_; i--;) {
   const u32 id= ids_[i], rk= rank_[i];
   const int avail= heavy_of[id] < 0 ? int(off_[id + 1] - rk) - 1 : 0;
   for(int f= 0; f < avail; ++f) best[f]= std::min(best[f], pos_[rk + f + 1]);
   const int len= int(layer_row_[i] >> 32);
   std::uint16_t* lo= layers_.data() + u32(layer_row_[i]);
   for(int f= 0; f < len; ++f) lo[f]= std::uint16_t(best[f]);
   std::uint8_t* cut= layer_cut_.data() + std::size_t(i) * cuts;
   for(int c= 0; c < cuts; ++c) cut[c]= std::uint8_t(std::lower_bound(best.data(), best.data() + len, u32(c + 1) << 16) - best.data());
  }
  // 出現位置の列は層の表を作るのにだけ使う。問いでは使わないので、持たない。
  std::vector<u32>().swap(pos_);
  std::vector<u32>().swap(rank_);
 }
 void build_blocks(const std::vector<u32>& cnt) {
  const int k= (int)dict_.size();
  strategy_= Strategy::blocks;
  build_occurrences(cnt);
  int root= (int)std::sqrt(double(n_));
  block_width_= 1;
  while((block_width_ << 1) <= std::max(1, root)) block_width_<<= 1;
  block_shift_= (int)std::countr_zero(u32(block_width_));
  const int blocks= (n_ + block_width_ - 1) >> block_shift_;
  block_row_.resize(blocks);
  block_mode_.resize(std::size_t(blocks) * (blocks + 1) / 2);
  std::vector<u32> c(k, 0);
  std::size_t out= 0;
  for(int left= 0; left < blocks; ++left) {
   block_row_[left]= u32(out);
   std::fill(c.begin(), c.end(), 0);
   Best m;
   for(int right= left; right < blocks; ++right) {
    const int end= std::min(n_, (right + 1) * block_width_);
    for(int i= right * block_width_; i < end; ++i) {
     const u32 id= ids_[i];
     const int v= int(++c[id]);
     if(v > m.count) m= {id, v};
    }
    block_mode_[out++]= m;
   }
  }
  build_cert(cnt);
 }
 void build(const std::vector<T>& a) {
  n_= (int)a.size();
  if(n_ == 0) return;
  compress_ids(a);
  const int k= (int)dict_.size();
  std::vector<u32> cnt(k, 0);
  for(int i= 0; i < n_; ++i) ++cnt[ids_[i]];
  for(int id= 0; id < k; ++id)
   if(int(cnt[id]) > max_freq_) max_freq_= int(cnt[id]), global_= u32(id);
  if(k == 1) {
   strategy_= Strategy::constant;
   return;
  }
  if(max_freq_ == 1) {
   strategy_= Strategy::distinct;
   return;
  }
  if(k == 2) {
   build_binary();
   return;
  }
  std::vector<int> heavy_of(k, -1);
  std::vector<u32> heavy_ids;
  int heavy_mass= 0;
  for(int id= 0; id < k; ++id) {
   if(int(cnt[id]) > range_mode_internal::layer_capacity) {
    heavy_of[id]= (int)heavy_ids.size();
    heavy_ids.push_back(u32(id));
    heavy_mass+= int(cnt[id]);
   } else
    light_max_= std::max(light_max_, int(cnt[id]));
  }
  const bool split= !heavy_ids.empty() && (int)heavy_ids.size() <= range_mode_internal::heavy_capacity && (int)heavy_ids.size() * 4 <= k;
  // 層の道を先に見る。頻度表の道は 1 回の問いが k/8 に比例するので、F が層の上限以下なら、k が小さくても層が速い
  // (n = 10^5、問い 10^5、k = 1024、F = 127 で層 4.0 + 6.1 ms 対 頻度表 1.1 + 32 ms)。
  if(max_freq_ <= range_mode_internal::layer_capacity)
   build_layers(heavy_of, std::move(heavy_ids), cnt, false);
  // 重い値の道は、種類数が少ないときは頻度表に負ける (k = 316、重い値 5 種類では頻度表のほうが速い)。重い値の合計が
  // 列の 1/4 以上なら、種類数が少なくても重い値の道にする。
  else if(split && !(k <= range_mode_internal::dense_capacity && heavy_mass < n_ / 4))
   build_layers(heavy_of, std::move(heavy_ids), cnt, true);
  else if(k <= range_mode_internal::dense_capacity)
   build_dense(cnt);
  else
   build_blocks(cnt);
 }
 [[gnu::always_inline]] std::pair<T, int> decode(Best b) const { return {dict_[b.id], b.count}; }
 [[gnu::always_inline]] Best mode_layers(int l, int r) const {
  Best ans{ids_[l], 1};
  if(strategy_ == Strategy::heavy) {
   if(heavy_stride_) {
    const std::uint16_t* f= heavy_prefix_.data() + std::size_t(l) * heavy_stride_;
    const std::uint16_t* g= heavy_prefix_.data() + std::size_t(r) * heavy_stride_;
    const Best h= range_mode_internal::difference16<false>(f, g, nullptr, heavy_stride_);
    if(h.count > ans.count) ans= {heavy_ids_[h.id], h.count};
   }
   if(heavy_big_stride_) {
    const u32* f= heavy_big_prefix_.data() + std::size_t(l) * heavy_big_stride_;
    const u32* g= heavy_big_prefix_.data() + std::size_t(r) * heavy_big_stride_;
    const Best h= range_mode_internal::difference<false>(f, g, nullptr, heavy_big_stride_);
    if(h.count > ans.count) ans= {heavy_big_ids_[h.id], h.count};
   }
  }
  if(ans.count >= light_max_) return ans;
  // 軽い値の最頻値の回数は、層の右端が r より手前になる最大の f。
  const u64 meta= layer_row_[l];
  const std::uint16_t* row= layers_.data() + u32(meta);
  const int len= int(meta >> 32);
  int low= ans.count, high= std::min({light_max_, r - l, len + 1}) + 1;
  if(layer_levels_ == 2) {
   const int cut0= int(layer_cut_[std::size_t(l)]);
   while(low + 1 < high) {
    const int mid= (low + high) / 2, f= mid - 2;
    const int end= int(row[f]) + (f >= cut0 ? 0x10000 : 0);
    if(end < r) low= mid, ans= {ids_[end], mid};
    else high= mid;
   }
  } else if(layer_levels_ == 1) {
   while(low + 1 < high) {
    const int mid= (low + high) / 2, f= mid - 2;
    const int end= int(row[f]);
    if(end < r) low= mid, ans= {ids_[end], mid};
    else high= mid;
   }
  } else {
   const std::uint8_t* cut= layer_cut_.data() + std::size_t(l) * (layer_levels_ - 1);
   while(low + 1 < high) {
    const int mid= (low + high) / 2, f= mid - 2;
    int step= 0;
    for(int c= 0; c < layer_levels_ - 1; ++c) step+= f >= int(cut[c]);
    const int end= int(row[f]) + (step << 16);
    if(end < r) low= mid, ans= {ids_[end], mid};
    else high= mid;
   }
  }
  return ans;
 }
 Best mode_dense(int l, int r) const {
  std::array<u32, range_mode_internal::dense_capacity> counts;
  Best ans;
  if(r - l <= 64) {
   // 触った値だけを 0 に戻す。戻し切ってから数えるので、同じ値が重複していても正しい。
   for(int i= l; i < r; ++i) counts[ids_[i]]= 0;
   for(int i= l; i < r; ++i) {
    const u32 id= ids_[i];
    const int v= int(++counts[id]);
    if(v > ans.count) ans= {id, v};
   }
   return ans;
  }
  const int full_left= (l + dense_block_ - 1) >> dense_shift_, full_right= r >> dense_shift_;
  if(full_left < full_right) {
   const std::uint16_t* f= dense16_.data() + std::size_t(full_left) * dense_stride_;
   const std::uint16_t* g= dense16_.data() + std::size_t(full_right) * dense_stride_;
   ans= range_mode_internal::difference16<true>(f, g, counts.data(), dense_stride_);
   // 16 bit の表で 0 にしてある値を、32 bit の行の差で置き直す (数は N / 65536 個以下)。
   if(dense_big_stride_) {
    const u32* bf= dense_big_.data() + std::size_t(full_left) * dense_big_stride_;
    const u32* bg= dense_big_.data() + std::size_t(full_right) * dense_big_stride_;
    for(int j= 0; j < dense_big_stride_; ++j) {
     const u32 d= bg[j] - bf[j];
     counts[dense_big_ids_[j]]= d;
     if(int(d) > ans.count) ans= {dense_big_ids_[j], int(d)};
    }
   }
  } else
   std::fill_n(counts.data(), dense_stride_, 0);
  const int left_end= std::min(full_left * dense_block_, r);
  for(int i= l; i < left_end; ++i) {
   const u32 id= ids_[i];
   const int v= int(++counts[id]);
   if(v > ans.count) ans= {id, v};
  }
  for(int i= std::max(full_right * dense_block_, left_end); i < r; ++i) {
   const u32 id= ids_[i];
   const int v= int(++counts[id]);
   if(v > ans.count) ans= {id, v};
  }
  return ans;
 }
 Best mode_blocks(int l, int r) const {
  const int full_left= (l + block_width_ - 1) >> block_shift_, full_right= r >> block_shift_;
  Best ans;
  if(full_left < full_right) ans= block_mode_[block_row_[full_left] + (full_right - 1 - full_left)];
  // 左の端数。i 以降にある値の (ans.count + 1) 個目が r より手前なら、回数を伸ばす。
  const int left_end= std::min(full_left * block_width_, r);
  for(int i= l; i < left_end; ++i) {
   const u32 id= ids_[i], rk= rank_[i];
   if(int(rk) + ans.count < int(off_[id + 1]) && int(pos_[rk + ans.count]) < r) {
    int c= ans.count;
    do {
     ++c;
    } while(int(rk) + c < int(off_[id + 1]) && int(pos_[rk + c]) < r);
    ans= {id, c};
    if(c >= (r - l + 1) / 2) return ans;
   }
  }
  // 右の端数。i までにある値の (ans.count + 1) 個前が l 以上なら、回数を伸ばす。
  const int right_begin= std::max(full_right * block_width_, left_end);
  for(int i= r; i-- > right_begin;) {
   const u32 id= ids_[i], rk= rank_[i];
   if(ans.count <= int(rk) - int(off_[id]) && int(pos_[rk - ans.count]) >= l) {
    int c= ans.count;
    do {
     ++c;
    } while(c <= int(rk) - int(off_[id]) && int(pos_[rk - c]) >= l);
    ans= {id, c};
    if(c >= (r - l + 1) / 2) return ans;
   }
  }
  return ans;
 }
public:
 RangeMode()= default;
 // T は < で比べられる型。a の値は座標圧縮して持つ。
 explicit RangeMode(const std::vector<T>& a) { build(a); }
 // [l, r) の最頻値とその出現回数。0 <= l < r <= N。最頻値が複数あるときはどれを返してもよい。
 [[gnu::always_inline]] std::pair<T, int> query(int l, int r) const {
  const int len= r - l;
  if(len == n_) return decode({global_, max_freq_});
  if(len == 1 || strategy_ == Strategy::distinct) return decode({ids_[l], 1});
  if(strategy_ == Strategy::constant) return decode({0, len});
  if(strategy_ == Strategy::binary) {
   const int c0= int(prefix_[r] - prefix_[l]);
   return decode(c0 >= len - c0 ? Best{0, c0} : Best{1, len - c0});
  }
  if(strategy_ == Strategy::layers || strategy_ == Strategy::heavy) return decode(mode_layers(l, r));
  if(!cert_.empty() && int(cert_[l]) < r) return decode({ids_[cert_[l]], max_freq_});
  return decode(strategy_ == Strategy::dense ? mode_dense(l, r) : mode_blocks(l, r));
 }
};
#undef NEO_RANGE_MODE_SIMD
