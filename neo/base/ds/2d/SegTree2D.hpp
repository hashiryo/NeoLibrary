#pragma once
// 2 次元の点の集合に対するモノイドの範囲積 (merge sort 木)。モノイドは構造体 M で渡す
// (using T、static T ti()、static T op(T a, T b))。x を座標圧縮してセグメント木の
// 葉に載せ、各節はその x の範囲に入る点を y の順に並べて持つ (同じ (x, y) もそのまま)。
// 節ごとに、その並びの上にモノイドのセグメント木 (葉を点の数にして 2 倍を持つ) を置く。
// 問いを降りるときは、親の並びの位置を子の位置に写す表 tol (先頭から何個が左の子由来か) を
// 使うので、節ごとの二分探索が要らない。二分探索は根の 2 回だけ。
//
// 節の並びは、全点を y の順に並べた 1 本の列を節ごとに切り出したものとして持つ。
// 点の番号からは、各節の並びの位置を ypos で直接引く。根の y の並びは検索用に int で別に持ち、
// 点ごとの (y, 番号) を全段に写した列は持たない。構築では、点の x の順位と y の順の並びを、
// (座標, 番号) を詰めた 64 bit を 2 回 std::sort して作る。
//
// 範囲 [l, r) x [d, u) の値は O(log^2 N)、1 点の更新も O(log^2 N)、構築は O(N log N)。
// モノイド M は M::T、M::op、M::ti を持ち、op は可換とする。
#include <algorithm>
#include <vector>

template <class M, class T = typename M::T> class SegTree2D {
 public:
  SegTree2D() {}
  SegTree2D(const std::vector<int> &x, const std::vector<int> &y, const std::vector<T> &v) {
    const int n = (int)x.size();
    cur_ = v;
    // x の順位を (x, 番号) を並べて 1 回で振り、座標の一覧 xs_ も同時に作る。
    {
      std::vector<long long> xo(n);
      for (int i = 0; i < n; ++i) xo[i] = ((long long)x[i] << 32) | (unsigned)i;
      std::sort(xo.begin(), xo.end());
      xs_.clear();
      xs_.reserve(n);
      leaf_.resize(n);
      for (int r = 0; r < n; ++r) {
        const int xv = (int)(xo[r] >> 32);
        if (r == 0 || xv != xs_.back()) xs_.push_back(xv);
        leaf_[(int)(xo[r] & 0xffffffff)] = (int)xs_.size() - 1;
      }
    }
    nx_ = (int)xs_.size();
    sz_ = 1;
    while (sz_ < nx_) sz_ <<= 1;
    nodes_ = 2 * sz_;
    levels_ = 0;
    for (int q = sz_; q; q >>= 1) ++levels_;
    // 各節の並びの長さ (その x の範囲の点の数) を葉から数え、先頭の位置の累積和を取る。
    std::vector<int> cnt(nodes_, 0);
    for (int i = 0; i < n; ++i) ++cnt[leaf_[i] + sz_];
    for (int p = sz_ - 1; p >= 1; --p) cnt[p] = cnt[2 * p] + cnt[2 * p + 1];
    for (int i = 0; i < n; ++i) leaf_[i] += sz_;
    off_.assign(nodes_ + 1, 0);
    for (int p = 1; p < nodes_; ++p) off_[p + 1] = off_[p] + cnt[p];
    const int total = off_[nodes_];
    // 全点を y の順に並べる (同じ y は点の番号の順)。根の並びがこれ全体になる。
    std::vector<long long> ord(n);
    for (int i = 0; i < n; ++i) ord[i] = ((long long)y[i] << 32) | (unsigned)i;
    std::sort(ord.begin(), ord.end());
    ry_.resize(n);
    for (int r = 0; r < n; ++r) ry_[r] = (int)(ord[r] >> 32);
    // tol は節ごとに 点の数 + 1 個。先頭は off_[p] + p で、節の番号の分だけずらして重ならない。
    tol_.assign((size_t)total + nodes_ + 1, 0);
    ypos_.assign((size_t)n * levels_, 0);
    val_.assign((size_t)total * 2, M::ti());
    // 葉に点を置き、ついでに tol と ypos を埋める。点は y の順に来るので、節の並びも y の順になる。
    {
      std::vector<int> ptr(off_);
      for (int r = 0; r < n; ++r) {
        const int i = (int)(ord[r] & 0xffffffff);
        int lvl = 0;
        for (int p = leaf_[i], j = -1; p; j = p, p >>= 1, ++lvl) {
          const int pos = ptr[p]++;
          const int loc = pos - off_[p];
          ypos_[(size_t)i * levels_ + lvl] = loc;
          val_[(size_t)off_[p] * 2 + cnt[p] + loc] = cur_[i];
          if (j != -1) tol_[(size_t)off_[p] + p + loc + 1] = !(j & 1);
        }
      }
    }
    // tol を節ごとに累積する。
    const int top = sz_ + nx_;
    for (int p = 1; p < top; ++p) {
      int *t = tol_.data() + off_[p] + p;
      for (int j = 0, e = cnt[p]; j < e; ++j) t[j + 1] += t[j];
    }
    for (int p = 1; p < top; ++p) build_tree(p);
  }

  int size() const { return (int)cur_.size(); }

  void set(int i, T v) {
    cur_[i] = v;
    update(i);
  }
  void mul(int i, T v) {
    cur_[i] = M::op(cur_[i], v);
    update(i);
  }

  T prod(int l, int d, int r, int u) const {
    if (l >= r || d >= u || nx_ == 0) return M::ti();
    xl_ = l <= xs_.front() ? 0 : (int)(std::lower_bound(xs_.begin(), xs_.end(), l) - xs_.begin());
    xr_ = xs_.back() < r ? nx_ : (int)(std::lower_bound(xs_.begin(), xs_.end(), r) - xs_.begin());
    if (xl_ >= xr_) return M::ti();
    const int *ry = ry_.data();
    const int c = d <= ry_.front() ? 0 : (int)(std::lower_bound(ry, ry + (int)ry_.size(), d) - ry);
    const int e = ry_.back() < u ? (int)ry_.size() : (int)(std::lower_bound(ry, ry + (int)ry_.size(), u) - ry);
    return prod_rec(1, 0, sz_, c, e);
  }

 private:
  int nx_ = 0, sz_ = 0, nodes_ = 0, levels_ = 0;
  std::vector<int> xs_, leaf_, off_, ry_, tol_, ypos_;
  std::vector<T> val_, cur_;
  mutable int xl_ = 0, xr_ = 0;

  void build_tree(int p) {
    const int off = off_[p], len = off_[p + 1] - off;
    T *d = val_.data() + (size_t)off * 2;
    for (int j = len - 1; j >= 1; --j) d[j] = M::op(d[2 * j], d[2 * j + 1]);
  }

  void set_leaf(int p, int j, T v) {
    const int off = off_[p], len = off_[p + 1] - off;
    T *d = val_.data() + (size_t)off * 2;
    int k = len + j;
    d[k] = v;
    for (k >>= 1; k; k >>= 1) d[k] = M::op(d[2 * k], d[2 * k + 1]);
  }

  T node_prod_range(int p, int c, int e) const {
    const int n = off_[p + 1] - off_[p];
    const T *t = val_.data() + (size_t)off_[p] * 2;
    T ret = M::ti();
    for (c += n, e += n; c < e; c >>= 1, e >>= 1) {
      if (c & 1) ret = M::op(ret, t[c++]);
      if (e & 1) ret = M::op(ret, t[--e]);
    }
    return ret;
  }

  T prod_rec(int p, int a, int b, int c, int e) const {
    if (b <= xl_ || xr_ <= a || c >= e) return M::ti();
    if (xl_ <= a && b <= xr_) return node_prod_range(p, c, e);
    const int *t = tol_.data() + off_[p] + p;
    const int m = (a + b) >> 1;
    const int ac = t[c], ae = t[e];
    return M::op(prod_rec(2 * p, a, m, ac, ae), prod_rec(2 * p + 1, m, b, c - ac, e - ae));
  }

  void update(int i) {
    const int *yp = ypos_.data() + (size_t)i * levels_;
    const T v = cur_[i];
    int lvl = 0;
    for (int p = leaf_[i]; p; p >>= 1, ++lvl) set_leaf(p, yp[lvl], v);
  }
};
