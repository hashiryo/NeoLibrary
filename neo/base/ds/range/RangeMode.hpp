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
#if defined(__AVX2__)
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
// 作るときに値の種類数 k と、全体の最頻値の回数 F、頻度が 128 を超える値 (重い値) の分布を見て、次の道を 1 つ選ぶ。
//   - k = 1、F = 1 (全部違う値)、k = 2: 専用の O(1) の道
//   - k <= 1024: 32 個ごとの頻度表の差で数える道 (AVX2 のときは 8 個ずつ)
//   - F <= 128、または重い値が 32 種類以下で全体の 1/4 以下: 頻度ごとの層 (値の出現位置の列の控え) と、
//     重い値の頻度表 (重い値があるとき) の道
//   - それ以外: ブロックの組ごとの最頻値の表の道。端数は出現位置の列と、その中での番号で数える。
// 頻度表とブロックの表の道では、全体の最頻値の値の出現が狭いとき、区間がそれを丸ごと含むかを O(1) で見る控え
// (certificate) も作る。どの道も構築は列だけで決まり、query は const で、確保も変更もしない。
// 方式は Library Checker の提出 403022 (nandhagk、https://judge.yosupo.jp/submission/403022) の range mode から
// 借りて、NeoLibrary の書き方で書き直したもの。境目の値 (1024、128、32、頻度表の幅 32) はその提出の値のまま。
// procon-judge の yosupo-static-range-mode-query の同じ束の x64-gcc で、その提出の写しは 11.1 ms で首位だった
// (algo-notes の notes/non-monoid-range-queries.md)。
namespace range_mode_internal {
using u32= std::uint32_t;
// 1 MB 以上の確保は 2 MB 境界に寄せ、Linux では huge page を頼む。
template <class T> using Vec= std::vector<T, alloc_internal::Alloc<T>>;
// 答えの候補 (値の番号と回数)。
struct Best {
 u32 id= 0;
 int count= 0;
};
enum class Strategy: unsigned char { empty, constant, distinct, binary, dense, layers, heavy, blocks };
// 道の選択の境目。
inline constexpr int dense_capacity= 1024;  // 種類数がこれ以下なら、頻度表の道を考える
inline constexpr int layer_capacity= 128;   // 頻度がこれより大きい値を重い値として分ける
inline constexpr int heavy_capacity= 32;    // 重い値がこれ以下なら、重い値の頻度表も作る
inline constexpr int dense_block= 32;       // 頻度表の 1 行の長さ (2 の冪)
// last[i] - first[i] (回数) の最大の番号と回数を返す。Store なら回数を作業用の領域に書く。
// AVX2 が使えるときは 8 個ずつ、ほかは 1 個ずつ回す。
template <bool Store> [[gnu::always_inline]] inline Best difference(const u32* first, const u32* last, u32* scratch, int m) {
 Best res;
 int i= 0;
#if defined(__AVX2__)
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
}  // namespace range_mode_internal
template <class T> class RangeMode {
 using u32= std::uint32_t;
 using Best= range_mode_internal::Best;
 using Strategy= range_mode_internal::Strategy;
 // 値の昇順の表。位置 -> その番号と、値ごとの出現位置の列 (値の順) と、位置のその列の中での番号、値ごとの先頭。
 std::vector<T> dict_;
 std::vector<u32> ids_, pos_, rank_, off_;
 Strategy strategy_= Strategy::empty;
 int n_= 0, max_freq_= 0;
 u32 global_= 0;
 // 頻度表の道。dense_ は 32 個 (種類数が 8 以下のときは 1 個) ごとの頻度の行。
 range_mode_internal::Vec<u32> prefix_;
 int dense_stride_= 0, dense_shift_= 0, dense_block_= 1, dense_rows_= 0;
 // 層の道。層は位置ごとに、軽い値だけで f = 2..light_max_ 個をちょうど含む最短の区間の右端を持つ。
 range_mode_internal::Vec<u32> layers_;
 int layer_stride_= 0, light_max_= 0;
 // 層の道で重い値を分けたときの、重い値の頻度の行 (位置の接頭辞)。
 range_mode_internal::Vec<u32> heavy_prefix_;
 std::vector<u32> heavy_ids_;
 int heavy_stride_= 0;
 // ブロックの組の表の道。
 std::vector<Best> block_mode_;
 std::vector<u32> block_row_;
 int block_shift_= 0, block_width_= 1;
 // 全体の最頻値の値の出現が狭いときの控え。cert_[l] は、最初の出現が l 以降で、最後の出現が最小の値の最後の出現。
 std::vector<u32> cert_;
 void compress_ids(const std::vector<T>& a) {
  ids_.resize(n_);
  if constexpr(std::is_integral_v<T> && !std::is_same_v<T, bool>) {
   std::vector<T> b(a);
   dict_= compress(b);
   for(int i= 0; i < n_; ++i) ids_[i]= u32(b[i]);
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
 // 値ごとの出現位置の列 (値の順、位置の昇順) と、位置のその列の中での番号、値ごとの先頭。
 void build_occurrences(const std::vector<u32>& cnt) {
  const int k= (int)dict_.size();
  off_.assign(k + 1, 0);
  for(int id= 0; id < k; ++id) off_[id + 1]= off_[id] + cnt[id];
  pos_.resize(n_), rank_.resize(n_);
  std::vector<u32> cur(off_.begin(), off_.end() - 1);
  for(int i= 0; i < n_; ++i) {
   const u32 id= ids_[i], j= cur[id]++;
   pos_[j]= u32(i), rank_[i]= j - off_[id];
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
  prefix_.assign(std::size_t(dense_rows_) * dense_stride_, 0);
  std::array<u32, range_mode_internal::dense_capacity> counts{};
  for(int i= 0; i < n_; ++i) {
   ++counts[ids_[i]];
   if(((i + 1) & (dense_block_ - 1)) == 0)
    std::copy_n(counts.data(), dense_stride_, prefix_.data() + std::size_t((i + 1) >> dense_shift_) * dense_stride_);
  }
  build_cert(cnt);
 }
 void build_layers(const std::vector<int>& heavy_of, std::vector<u32> heavy_ids, const std::vector<u32>& cnt, bool split) {
  strategy_= split ? Strategy::heavy : Strategy::layers;
  build_occurrences(cnt);
  if(split) {
   heavy_ids_= std::move(heavy_ids);
   heavy_stride_= (int)heavy_ids_.size();
   if(heavy_stride_ > 2) heavy_stride_= (heavy_stride_ + 7) & ~7;
   heavy_prefix_.assign(std::size_t(n_ + 1) * heavy_stride_, 0);
   std::array<u32, range_mode_internal::heavy_capacity> hc{};
   for(int i= 0; i < n_; ++i) {
    const int h= heavy_of[ids_[i]];
    if(h >= 0) ++hc[h];
    std::copy_n(hc.data(), heavy_stride_, heavy_prefix_.data() + std::size_t(i + 1) * heavy_stride_);
   }
  }
  layer_stride_= light_max_ > 1 ? light_max_ - 1 : 0;
  if(layer_stride_ == 0) return;
  layers_.assign(std::size_t(n_) * layer_stride_, 0);
  std::array<u32, range_mode_internal::layer_capacity> best;
  std::fill_n(best.data(), layer_stride_, u32(n_));
  // 行 i は、軽い値だけで f = 2..light_max_ 個をちょうど含む、i から始まる最短の区間の右端を持つ。
  for(int i= n_; i--;) {
   const u32 id= ids_[i], rk= off_[id] + rank_[i];
   const int avail= heavy_of[id] < 0 ? int(off_[id + 1] - rk) - 1 : 0;
   for(int f= 0; f < avail; ++f) best[f]= std::min(best[f], pos_[rk + f + 1]);
   std::copy_n(best.data(), layer_stride_, layers_.data() + std::size_t(i) * layer_stride_);
  }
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
  if(k <= range_mode_internal::dense_capacity && !(split && heavy_mass >= n_ / 4))
   build_dense(cnt);
  else if(max_freq_ <= range_mode_internal::layer_capacity || split)
   build_layers(heavy_of, std::move(heavy_ids), cnt, split);
  else
   build_blocks(cnt);
 }
 [[gnu::always_inline]] std::pair<T, int> decode(Best b) const { return {dict_[b.id], b.count}; }
 [[gnu::always_inline]] Best mode_layers(int l, int r) const {
  Best ans{ids_[l], 1};
  if(strategy_ == Strategy::heavy) {
   const u32* f= heavy_prefix_.data() + std::size_t(l) * heavy_stride_;
   const u32* g= heavy_prefix_.data() + std::size_t(r) * heavy_stride_;
   const Best h= range_mode_internal::difference<false>(f, g, nullptr, heavy_stride_);
   if(h.count > ans.count) ans= {heavy_ids_[h.id], h.count};
  }
  if(ans.count >= light_max_) return ans;
  // 軽い値の最頻値の回数は、層の右端が r より手前になる最大の f。
  const u32* row= layers_.data() + std::size_t(l) * layer_stride_;
  int low= ans.count, high= std::min(light_max_, r - l) + 1;
  while(low + 1 < high) {
   const int mid= (low + high) / 2, end= int(row[mid - 2]);
   if(end < r) low= mid, ans= {ids_[end], mid};
   else high= mid;
  }
  return ans;
 }
 [[gnu::always_inline]] Best mode_dense(int l, int r) const {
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
   const u32* f= prefix_.data() + std::size_t(full_left) * dense_stride_;
   const u32* g= prefix_.data() + std::size_t(full_right) * dense_stride_;
   ans= range_mode_internal::difference<true>(f, g, counts.data(), dense_stride_);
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
 [[gnu::always_inline]] Best mode_blocks(int l, int r) const {
  const int full_left= (l + block_width_ - 1) >> block_shift_, full_right= r >> block_shift_;
  Best ans;
  if(full_left < full_right) ans= block_mode_[block_row_[full_left] + (full_right - 1 - full_left)];
  // 左の端数。i 以降にある値の (ans.count + 1) 個目が r より手前なら、回数を伸ばす。
  const int left_end= std::min(full_left * block_width_, r);
  for(int i= l; i < left_end; ++i) {
   const u32 id= ids_[i], rk= off_[id] + rank_[i];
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
   const u32 id= ids_[i], rk= off_[id] + rank_[i];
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
