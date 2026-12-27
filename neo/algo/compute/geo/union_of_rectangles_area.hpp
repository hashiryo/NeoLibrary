#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <type_traits>
#include <vector>
#include "neo/base/core/util/radix_sort.hpp"
#include "neo/base/core/util/simd.hpp"
// 軸平行な長方形 [l, r) × [d, u) の和集合の面積。x で走査し、覆われていない y の長さを 8 分木で持つ。O(N log N)。
namespace union_of_rectangles_area_internal {
using u32 = unsigned;
using u64 = unsigned long long;
// y の区間の列の上の 8 分木。子 i を丸ごと覆う長方形の枚数が cover[i]、それを見ないときに子 i の中で覆われていない長さが gap[i]。
// cover が 0 の子の gap の和が、その節の中で覆われていない長さになる。
template <class U> struct Uncovered {
  struct alignas(sizeof(U) == 4 ? 64 : 32) Node {
    u32 cover[8] = {};
    U gap[8] = {};
  };
  std::vector<Node> a;
  std::vector<u32> top;  // 段ごとの、最初の節の番号。葉の段から並べる
  U rest;                // 全体で覆われていない長さ
  // 区間 i は [ys[i], ys[i + 1])。
  explicit Uncovered(const std::vector<U>& ys) : rest(ys.back() - ys[0]) {
    u32 s = 0;
    for (u32 m = u32(ys.size()) - 1; m = (m + 7) / 8, top.push_back(s), s += m, m > 1;) {}
    a.resize(s);
    for (std::size_t i = 0; i + 1 < ys.size(); ++i) a[i / 8].gap[i % 8] = ys[i + 1] - ys[i];
    for (std::size_t h = 1; h < top.size(); ++h)
      for (u32 i = top[h - 1]; i < top[h]; ++i)
        for (U g : a[i].gap) a[top[h] + (i - top[h - 1]) / 8].gap[(i - top[h - 1]) % 8] += g;
  }
  // 子 i の中の変化を受け、節の中の変化を返す。
  static U lift(Node& v, u32 i, U change) { return v.gap[i] += change, v.cover[i] ? U(0) : change; }
  // bit が立つ子を覆う枚数を 1 増やし (In が偽なら 1 減らし)、節の中の変化を返す。
  template <bool In> static U cover(Node& v, u32 lanes) {
    const __m256i bit = _mm256_setr_epi32(1, 2, 4, 8, 16, 32, 64, 128), use = _mm256_cmpeq_epi32(_mm256_and_si256(_mm256_set1_epi32(int(lanes)), bit), bit);
    const __m256i c = _mm256_load_si256((const __m256i*)v.cover), hit = _mm256_and_si256(use, _mm256_cmpeq_epi32(c, _mm256_set1_epi32(In ? 0 : 1)));
    _mm256_store_si256((__m256i*)v.cover, In ? _mm256_sub_epi32(c, use) : _mm256_add_epi32(c, use));
    U s;
    if constexpr (sizeof(U) == 4) {
      const __m256i g = _mm256_and_si256(hit, _mm256_load_si256((const __m256i*)v.gap));
      __m128i t = _mm_add_epi32(_mm256_castsi256_si128(g), _mm256_extracti128_si256(g, 1));
      t = _mm_add_epi32(t, _mm_shuffle_epi32(t, 0x4E));
      s = U(_mm_cvtsi128_si32(t)) + U(_mm_extract_epi32(t, 1));
    } else {
      const __m256i g = _mm256_add_epi64(_mm256_and_si256(_mm256_cvtepi32_epi64(_mm256_castsi256_si128(hit)), _mm256_load_si256((const __m256i*)v.gap)), _mm256_and_si256(_mm256_cvtepi32_epi64(_mm256_extracti128_si256(hit, 1)), _mm256_load_si256((const __m256i*)(v.gap + 4))));
      const __m128i t = _mm_add_epi64(_mm256_castsi256_si128(g), _mm256_extracti128_si256(g, 1));
      s = U(_mm_cvtsi128_si64(t)) + U(_mm_extract_epi64(t, 1));
    }
    return In ? U(0) - s : s;
  }
  // 区間 [l, r) を覆う枚数を 1 増やす (In が偽なら 1 減らす)。l < r。減る変化は 2 の補数で運ぶ。
  template <bool In> void add(u32 l, u32 r) {
    u32 x = l, y = r - 1;  // 両端の葉の先祖
    U cx = 0, cy = 0;      // その中の変化
    for (std::size_t h = 0; h < top.size(); ++h, x /= 8, y /= 8) {
      if (x == y) cx += cy, cy = 0;
      Node &p = a[top[h] + x / 8], &q = a[top[h] + y / 8];
      cx = lift(p, x % 8, cx), cy = lift(q, y % 8, cy);
      if (l < r) {
        const u32 b = (l + 7) / 8, e = r / 8;  // 1 つ上の段に任せる範囲
        if (b > e || h + 1 == top.size()) cx += cover<In>(p, ((1u << (r - l)) - 1) << l % 8);
        else {
          if (l % 8) cx += cover<In>(p, 0xFFu << l % 8);
          if (r % 8) cy += cover<In>(q, (1u << r % 8) - 1);
        }
        l = b, r = e;
      } else if (!(cx | cy)) return;
    }
    rest += cx + cy;
  }
  void prefetch(u32 l, u32 r) const { __builtin_prefetch(&a[l / 8], 1), __builtin_prefetch(&a[(r - 1) / 8], 1); }
};
template <class U> struct Item {
  U key;
  u32 id;
};
// 座標は最小値を引いて 0 以上にしたもの。
template <class U> u64 area(const std::vector<std::array<U, 4>>& rects) {
  const u32 n = u32(rects.size());
  const auto sorted = [&](int k) {  // k 番目と k + 2 番目の座標を並べる。番号は 2 i と 2 i + 1
    std::vector<Item<U>> v(2 * std::size_t(n));
    for (u32 i = 0; i < n; ++i) v[2 * i] = {rects[i][k], 2 * i}, v[2 * i + 1] = {rects[i][k + 2], 2 * i + 1};
    radix_sort(v, [](const Item<U>& e) { return e.key; });
    return v;
  };
  std::vector<std::array<u32, 2>> range(n);  // y の区間の番号の範囲
  std::vector<U> ys;
  ys.reserve(2 * std::size_t(n));
  for (const auto& [y, i] : sorted(1)) {
    if (ys.empty() || ys.back() != y) ys.push_back(y);
    range[i / 2][i % 2] = u32(ys.size()) - 1;
  }
  Uncovered<U> tree(ys);
  const U whole = tree.rest;
  const auto ev = sorted(0);
  u64 s = 0;
  for (std::size_t i = 0; i < ev.size(); ++i) {
    if (i) s += u64(whole - tree.rest) * (ev[i].key - ev[i - 1].key);
    if (i + 16 < ev.size()) {
      __builtin_prefetch(&range[ev[i + 16].id / 2]);
      const auto [l, r] = range[ev[i + 8].id / 2];
      tree.prefetch(l, r);
    }
    const auto [l, r] = range[ev[i].id / 2];
    if (ev[i].id % 2) tree.template add<false>(l, r);
    else tree.template add<true>(l, r);
  }
  return s;
}
}  // namespace union_of_rectangles_area_internal

// rects[i] = {l, d, r, u} は長方形 [l, r) × [d, u)。空の長方形は捨てる。
template <class K> long long union_of_rectangles_area(const std::vector<std::array<K, 4>>& rects) {
  static_assert(std::is_integral_v<K> && sizeof(K) <= 8, "座標は 64 bit までの整数");
  using namespace union_of_rectangles_area_internal;
  using union_of_rectangles_area_internal::u32, union_of_rectangles_area_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
  bool any = false;
  std::array<K, 2> lo{}, hi{};
  for (const auto& [l, d, r, u] : rects) {
    if (l >= r || d >= u) continue;
    if (!any) lo = {l, d}, hi = {r, u}, any = true;
    lo = {std::min(lo[0], l), std::min(lo[1], d)}, hi = {std::max(hi[0], r), std::max(hi[1], u)};
  }
  if (!any) return 0;
  const auto run = [&](auto zero) {
    using U = decltype(zero);
    std::vector<std::array<U, 4>> v;
    v.reserve(rects.size());
    const auto shift = [&](K x, int k) { return U(u64(x) - u64(lo[k])); };
    for (const auto& [l, d, r, u] : rects)
      if (l < r && d < u) v.push_back({shift(l, 0), shift(d, 1), shift(r, 0), shift(u, 1)});
    return (long long)area(v);
  };
  const u64 width = u64(hi[0]) - u64(lo[0]), height = u64(hi[1]) - u64(lo[1]);
  return (width | height) >> 32 ? run(u64(0)) : run(u32(0));
}
