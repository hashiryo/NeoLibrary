#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>
// 軸平行な長方形 [l, r) × [d, u) の和集合の面積。x で走査する走査線。
// y を座標圧縮して、区間 [ys[i], ys[i + 1]) が何枚の長方形に覆われているかを木で持つ。
// 節は、その節の区間を丸ごと覆う長方形の枚数 cnt と、覆われた長さ len を持ち、
// cnt > 0 なら len は区間の全体の長さ、そうでなければ子の len の和になる。
// x が同じ事象 (長方形の始まりと終わり) をまとめて処理してから、覆われた長さ × 次の x までの幅を足す。
// O(N log N)。
namespace union_of_rectangles_area_internal {
// 覆われた長さを持つ木。葉は y の区間。
template <class K> struct CoveredLength {
  std::vector<int> cnt;         // 丸ごと覆われた回数
  std::vector<long long> len;   // 覆われた長さ
  std::vector<long long> span;  // 節の区間の全体の長さ
  int size = 1;                 // 葉の数 (2 の冪)

  // ys は昇順で重複なし。区間 i は [ys[i], ys[i + 1])。
  void build(const std::vector<K>& ys) {
    const int m = (int)ys.size() - 1;
    size = 1;
    while (size < m) size <<= 1;
    cnt.assign(2 * std::size_t(size), 0), len.assign(2 * std::size_t(size), 0), span.assign(2 * std::size_t(size), 0);
    for (int i = 0; i < m; ++i) span[size + i] = (long long)ys[i + 1] - ys[i];
    for (int i = size - 1; i >= 1; --i) span[i] = span[2 * i] + span[2 * i + 1];
  }

  [[gnu::always_inline]] void pull(int i) {
    if (cnt[i] > 0) len[i] = span[i];
    else if (i >= size) len[i] = 0;
    else len[i] = len[2 * i] + len[2 * i + 1];
  }

  // [l, r) を覆う長方形の枚数を v だけ動かす。
  void add(int l, int r, int v) {
    int a = l + size, b = r + size;
    const int a0 = a, b0 = b - 1;
    for (; a < b; a >>= 1, b >>= 1) {
      if (a & 1) cnt[a] += v, pull(a), ++a;
      if (b & 1) --b, cnt[b] += v, pull(b);
    }
    // 覆った節の先祖を下から直す。境目の葉の先祖をたどれば全部含まれる。
    for (int i = a0 >> 1; i; i >>= 1) pull(i);
    for (int i = b0 >> 1; i; i >>= 1) pull(i);
  }

  long long covered() const { return len[1]; }
};
}  // namespace union_of_rectangles_area_internal

// rects[i] = {l, d, r, u} は長方形 [l, r) × [d, u)。空の長方形は捨てる。
template <class K> long long union_of_rectangles_area(const std::vector<std::array<K, 4>>& rects) {
  using namespace union_of_rectangles_area_internal;
  struct Event {
    K x;
    int lo, hi, delta;  // y の区間 [lo, hi) を delta 枚だけ動かす
  };
  std::vector<K> ys;
  for (const auto& e : rects)
    if (e[0] < e[2] && e[1] < e[3]) ys.push_back(e[1]), ys.push_back(e[3]);
  if (ys.empty()) return 0;
  std::sort(ys.begin(), ys.end());
  ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
  std::vector<Event> ev;
  ev.reserve(ys.size());
  for (const auto& e : rects) {
    if (!(e[0] < e[2] && e[1] < e[3])) continue;
    const int lo = (int)(std::lower_bound(ys.begin(), ys.end(), e[1]) - ys.begin());
    const int hi = (int)(std::lower_bound(ys.begin(), ys.end(), e[3]) - ys.begin());
    ev.push_back({e[0], lo, hi, +1}), ev.push_back({e[2], lo, hi, -1});
  }
  std::sort(ev.begin(), ev.end(), [](const Event& p, const Event& q) { return p.x < q.x; });
  CoveredLength<K> tree;
  tree.build(ys);
  long long area = 0;
  std::size_t i = 0;
  while (i < ev.size()) {
    const K x = ev[i].x;
    for (; i < ev.size() && ev[i].x == x; ++i) tree.add(ev[i].lo, ev[i].hi, ev[i].delta);
    if (i < ev.size()) area += tree.covered() * ((long long)ev[i].x - (long long)x);
  }
  return area;
}
