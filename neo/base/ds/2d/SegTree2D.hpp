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

  T get(int i) const { return cur_[i]; }
  void set(int i, T v) {
    cur_[i] = v;
    update(i);
  }
  void mul(int i, T v) {
    cur_[i] = M::op(cur_[i], v);
    update(i);
  }

  T prod(int l, int d, int r, int u) const {
    T acc = M::ti();
    if (l >= r || d >= u || nx_ == 0) return acc;
    const int xl = l <= xs_.front() ? 0 : (int)(std::lower_bound(xs_.begin(), xs_.end(), l) - xs_.begin());
    // 右端が全部の点より右なら、2 の冪に揃えた幅の端までとみなす (覆う節が減る)。
    const int xr = xs_.back() < r ? sz_ : (int)(std::lower_bound(xs_.begin(), xs_.end(), r) - xs_.begin());
    if (xl >= xr) return acc;
    const int *ry = ry_.data();
    // 節 p は x の順位の [a, b) を受け持ち、その点のうち y の順の [c, e) を見る。[xl, xr) が子に分かれる節まで下りる。
    int c = d <= ry_.front() ? 0 : (int)(std::lower_bound(ry, ry + (int)ry_.size(), d) - ry);
    int e = ry_.back() < u ? (int)ry_.size() : (int)(std::lower_bound(ry, ry + (int)ry_.size(), u) - ry);
    int p = 1, a = 0, b = sz_;
    for (; c < e && (a < xl || xr < b);) {
      const int *t = tol_.data() + off_[p] + p;
      const int m = (a + b) >> 1, lc = t[c], le = t[e];
      if (xr <= m) p = 2 * p, b = m, c = lc, e = le;
      else if (m <= xl) p = 2 * p + 1, a = m, c -= lc, e -= le;
      else {
        fold_from(2 * p, a, m, xl, lc, le, acc);
        fold_until(2 * p + 1, m, b, xr, c - lc, e - le, acc);
        return acc;
      }
    }
    fold(p, c, e, acc);
    return acc;
  }

 private:
  int nx_ = 0, sz_ = 0, nodes_ = 0, levels_ = 0;
  std::vector<int> xs_, leaf_, off_, ry_, tol_, ypos_;
  std::vector<T> val_, cur_;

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

  // 節 p の点のうち、y の順の [c, e) の値を acc に畳む。
  void fold(int p, int c, int e, T &acc) const {
    const int n = off_[p + 1] - off_[p];
    const T *t = val_.data() + (size_t)off_[p] * 2;
    for (c += n, e += n; c < e; c >>= 1, e >>= 1) {
      if (c & 1) acc = M::op(acc, t[c++]);
      if (e & 1) acc = M::op(acc, t[--e]);
    }
  }
  // 節 p (x の順位の [a, b)) のうち、xl から先。
  void fold_from(int p, int a, int b, int xl, int c, int e, T &acc) const {
    for (; c < e && a < xl;) {
      const int *t = tol_.data() + off_[p] + p;
      const int m = (a + b) >> 1, lc = t[c], le = t[e];
      if (xl < m) fold(2 * p + 1, c - lc, e - le, acc), p = 2 * p, b = m, c = lc, e = le;
      else p = 2 * p + 1, a = m, c -= lc, e -= le;
    }
    fold(p, c, e, acc);
  }
  // 節 p (x の順位の [a, b)) のうち、xr の手前まで。
  void fold_until(int p, int a, int b, int xr, int c, int e, T &acc) const {
    for (; c < e && xr < b;) {
      const int *t = tol_.data() + off_[p] + p;
      const int m = (a + b) >> 1, lc = t[c], le = t[e];
      if (m < xr) fold(2 * p, lc, le, acc), p = 2 * p + 1, a = m, c -= lc, e -= le;
      else p = 2 * p, b = m, c = lc, e = le;
    }
    fold(p, c, e, acc);
  }

  void update(int i) {
    const int *yp = ypos_.data() + (size_t)i * levels_;
    const T v = cur_[i];
    int lvl = 0;
    for (int p = leaf_[i]; p; p >>= 1, ++lvl) set_leaf(p, yp[lvl], v);
  }
};

// 座標の型 X をテンプレートにした 2 次元の点の集合。int に収まらない座標 (10^9 を超える和など) も渡せる。
// 中は SegTree2D を座標の順位で作り、x と y の座標の一覧 (重複なし、昇順) で範囲の境を順位に直す。
// 点は (x, y) で引ける。同じ (x, y) の点が複数あるとき、set、mul、get が触るのは点の番号が最小の 1 つで、
// prod はその座標の点をすべて (別々の点として) 数える。構築は O(N log N)、1 点の更新と長方形の積は
// O(log^2 N) に座標の二分探索 O(log N) を足したもの。余分な記憶は点ごとに 12 byte と座標の一覧。
template <class M, class T = typename M::T, class X = long long> class SegTree2DCoords {
 public:
  SegTree2DCoords() {}
  SegTree2DCoords(const std::vector<X> &x, const std::vector<X> &y, const std::vector<T> &v) {
    const int n = (int)x.size();
    xs_ = x, ys_ = y;
    std::sort(xs_.begin(), xs_.end());
    xs_.erase(std::unique(xs_.begin(), xs_.end()), xs_.end());
    std::sort(ys_.begin(), ys_.end());
    ys_.erase(std::unique(ys_.begin(), ys_.end()), ys_.end());
    rx_.resize(n), ry_.resize(n), ord_.resize(n);
    std::vector<int> xr(n), yr(n);
    for (int i = 0; i < n; ++i) {
      rx_[i] = (unsigned)(std::lower_bound(xs_.begin(), xs_.end(), x[i]) - xs_.begin());
      ry_[i] = (unsigned)(std::lower_bound(ys_.begin(), ys_.end(), y[i]) - ys_.begin());
      xr[i] = (int)rx_[i], yr[i] = (int)ry_[i];
      ord_[i] = (unsigned)i;
    }
    // (x, y, 点の番号) の順。同じ座標の点は点の番号の昇順に並ぶ。
    std::sort(ord_.begin(), ord_.end(), [&](unsigned a, unsigned b) {
      return rx_[a] != rx_[b] ? rx_[a] < rx_[b] : ry_[a] != ry_[b] ? ry_[a] < ry_[b] : a < b;
    });
    st_ = SegTree2D<M, T>(xr, yr, v);
  }

  int size() const { return st_.size(); }

  // (x, y) の点を v にする。その座標の点が無いときは何もしない。
  void set(X x, X y, T v) {
    const int i = find(x, y);
    if (i >= 0) st_.set(i, v);
  }
  // (x, y) の点を op(今の値, v) にする。その座標の点が無いときは何もしない。
  void mul(X x, X y, T v) {
    const int i = find(x, y);
    if (i >= 0) st_.mul(i, v);
  }
  // (x, y) の点の値。その座標の点が無いときは M::ti()。
  T get(X x, X y) const {
    const int i = find(x, y);
    return i >= 0 ? st_.get(i) : M::ti();
  }

  // [l, r) x [d, u) に入る点の積。空なら ti()。
  T prod(X l, X d, X r, X u) const {
    return st_.prod(rank(xs_, l), rank(ys_, d), rank(xs_, r), rank(ys_, u));
  }

 private:
  static int rank(const std::vector<X> &a, X v) { return (int)(std::lower_bound(a.begin(), a.end(), v) - a.begin()); }
  // (x, y) の点の番号。同じ座標が複数あれば最小の番号。無ければ -1。
  int find(X x, X y) const {
    const int xr = rank(xs_, x), yr = rank(ys_, y);
    if (xr == (int)xs_.size() || yr == (int)ys_.size() || xs_[xr] != x || ys_[yr] != y) return -1;
    const auto it = std::lower_bound(ord_.begin(), ord_.end(), std::pair<unsigned, unsigned>{(unsigned)xr, (unsigned)yr}, [&](unsigned i, const std::pair<unsigned, unsigned> &k) {
      return rx_[i] != k.first ? rx_[i] < k.first : ry_[i] < k.second;
    });
    return it != ord_.end() && rx_[*it] == (unsigned)xr && ry_[*it] == (unsigned)yr ? (int)*it : -1;
  }

  SegTree2D<M, T> st_;
  std::vector<X> xs_, ys_;
  std::vector<unsigned> rx_, ry_, ord_;
};
