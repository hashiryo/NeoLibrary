#pragma once
#include <algorithm>
#include <array>
#include <vector>
// 長方形の加算と点の取得。座標を先に固定する形 (オフライン) で、加算する長方形を全部
// 作る前に渡す。x を座標圧縮し、x の各節が持つ y を 1 本の配列に連結し、その上に節ごとの
// BIT を同じく連結して置く。x の圧縮の添字は、値の範囲を 65536 個に分けた表と短い線形走査で引く。
//
// 長方形 [l, r) × [d, u) への w の加算は、差分配列の四隅 (l, d) += w、(r, d) -= w、
// (l, u) -= w、(r, u) += w の点加算に直り、点 (x, y) の値は x 以下 y 以下の四隅の和になる。
// 1 回の加算も取得も O(log^2 N)、構築は O(N log N)。同じ座標の四隅はまとまる。
template <class T = int, class W = long long> class RectangleAddPointGet {
 public:
  // これから加算する長方形を全部渡す。{l, d, r, u} の半開区間。
  explicit RectangleAddPointGet(const std::vector<std::array<T, 4>>& rects) {
    xs_.v.reserve(rects.size() * 4);
    for (const auto& e : rects) {
      xs_.v.push_back(e[0]);
      xs_.v.push_back(e[2]);
    }
    std::sort(xs_.v.begin(), xs_.v.end());
    xs_.v.erase(std::unique(xs_.v.begin(), xs_.v.end()), xs_.v.end());
    xs_.build();
    const int nx = (int)xs_.v.size();
    // 四隅の y を、その x が通る x の節すべてに積む。
    std::vector<int> cnt(nx + 2, 0);
    for (const auto& e : rects) {
      const T cx[2] = {e[0], e[2]};
      for (const T x : cx)
        for (int k = 0; k < 2; ++k)
          for (int i = xs_.lower((int)x) + 1; i <= nx; i += i & -i) ++cnt[i];
    }
    yoff_.assign(nx + 2, 0);
    for (int i = 1; i <= nx; ++i) yoff_[i + 1] = yoff_[i] + cnt[i];
    yv_.resize(yoff_[nx + 1]);
    {
      std::vector<int> fill(yoff_.begin(), yoff_.end());
      for (const auto& e : rects) {
        const T cx[2] = {e[0], e[2]}, cy[2] = {e[1], e[3]};
        for (const T x : cx)
          for (const T y : cy)
            for (int i = xs_.lower((int)x) + 1; i <= nx; i += i & -i) yv_[fill[i]++] = (int)y;
      }
    }
    // 節ごとに整列して重複を落とし、前に詰め直す。
    ylen_.assign(nx + 2, 0);
    {
      std::vector<int> start(nx + 2, 0);
      int w = 0;
      for (int i = 1; i <= nx; ++i) {
        const int b = yoff_[i], e = yoff_[i + 1];
        std::sort(yv_.begin() + b, yv_.begin() + e);
        const int u = (int)(std::unique(yv_.begin() + b, yv_.begin() + e) - (yv_.begin() + b));
        start[i] = w;
        for (int j = 0; j < u; ++j) yv_[w + j] = yv_[b + j];
        ylen_[i] = u;
        w += u;
      }
      yv_.resize(w);
      yoff_ = std::move(start);
    }
    // 節ごとの BIT の置き場。
    boff_.assign(nx + 2, 0);
    {
      int w = 0;
      for (int i = 1; i <= nx; ++i) boff_[i] = w, w += ylen_[i] + 1;
      bit_.assign(w, 0);
    }
    nx_ = nx;
  }

  // 長方形 [l, r) × [d, u) に w を足す。四隅は作るときに渡したものと同じ座標であること。
  void add(T l, T d, T r, T u, W w) {
    add_point(l, d, w);
    add_point(r, d, -w);
    add_point(l, u, -w);
    add_point(r, u, w);
  }

  // 点 (x, y) の値。
  W get(T x, T y) const {
    W s = 0;
    for (int i = xs_.upper((int)x); i > 0; i -= i & -i) {
      const int n = ylen_[i], b = yoff_[i];
      int j = (int)(std::upper_bound(yv_.begin() + b, yv_.begin() + b + n, (int)y) - yv_.begin()) - b;
      const W* d = bit_.data() + boff_[i];
      for (; j > 0; j -= j & -j) s += d[j];
    }
    return s;
  }

 private:
  // 座標の値から添字を引く表。値の範囲を 65536 個以下の区間に分け、区間の先頭の添字から
  // 線形に進める。
  struct Lookup {
    std::vector<int> v;  // 昇順、重複なし
    unsigned lo = 0, sh = 0;
    std::vector<int> t;  // t[k] は (v - lo) >> sh が k 未満のものの数
    void build() {
      t.clear();
      if (v.empty()) return;
      lo = (unsigned)v[0];
      const unsigned d = (unsigned)(v.back() - v[0]);
      sh = 0;
      while ((d >> sh) >= (1u << 16)) ++sh;
      const int K = (int)(d >> sh) + 1, m = (int)v.size();
      t.resize(K + 1);
      for (int i = 0, k = 0; k <= K; ++k) {
        while (i < m && (int)(((unsigned)(v[i] - (int)lo)) >> sh) < k) ++i;
        t[k] = i;
      }
    }
    // x 以上の最小の添字。
    int lower(int x) const {
      const int m = (int)v.size();
      if (m == 0 || x <= v[0]) return 0;
      if (v.back() < x) return m;
      int a = t[(unsigned)(x - (int)lo) >> sh];
      while (v[a] < x) ++a;
      return a;
    }
    // x 以下の個数。
    int upper(int x) const {
      const int m = (int)v.size();
      if (m == 0 || x < v[0]) return 0;
      if (v.back() <= x) return m;
      int a = t[(unsigned)(x - (int)lo) >> sh];
      while (v[a] <= x) ++a;
      return a;
    }
  };

  int nx_ = 0;
  Lookup xs_;
  std::vector<int> yv_, yoff_, ylen_;
  std::vector<W> bit_;
  std::vector<int> boff_;

  void add_point(T x, T y, W w) {
    for (int i = xs_.lower((int)x) + 1; i <= nx_; i += i & -i) {
      const int n = ylen_[i], b = yoff_[i];
      int j = (int)(std::lower_bound(yv_.begin() + b, yv_.begin() + b + n, (int)y) - yv_.begin()) - b + 1;
      W* d = bit_.data() + boff_[i];
      for (; j <= n; j += j & -j) d[j] += w;
    }
  }
};
