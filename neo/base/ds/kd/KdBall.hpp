#pragma once
#include <algorithm>
#include <array>
#include <cstdlib>
#include <numeric>
#include <vector>
// K 次元の KD 木で、点を中心とする球に入る点を数える / 列挙する / 最近傍を引く。
// 1 点につき 1 ノードを置く形 (点を節に置き、左右の部分木に残りを分ける)。深さを K で割った
// 余りで軸を選び、中央値で分ける。各節は外接直方体 (半開) と、部分木の点の数を持つ。
//
// 球は中心 c と半径の 2 乗 r2 で受ける (距離は各軸の差の 2 乗の和)。外接直方体との距離の下限が
// r2 を超える節を打ち切り、上限が r2 以下なら節をまとめて数える。数え上げは O(sqrt N)、
// 列挙は O(sqrt N + 出る点の数)、最近傍は平均 O(log N)。
// 点の番号は id で受けて、列挙ではそれをそのまま渡す (同じ座標の点は別の節になる)。
template <class pos_t, int K> class KdBall {
 public:
  using Pos = std::array<pos_t, K>;

  KdBall() {}
  KdBall(const std::vector<Pos>& pt, const std::vector<int>& id) {
    n_ = (int)pt.size();
    pt_ = pt;
    id_ = id;
    t_.reserve(n_);
    if (n_ == 0) return;
    std::vector<int> idx(n_);
    std::iota(idx.begin(), idx.end(), 0);
    root_ = build(idx, 0, n_, 0);
  }

  int size() const { return n_; }

  // 中心 c、半径の 2 乗 r2 の球に入る点の数。
  long long count(const Pos& c, long long r2) const {
    if (n_ == 0) return 0;
    long long ret = 0;
    int st[128];
    int sp = 0;
    st[sp++] = root_;
    while (sp) {
      const int v = st[--sp];
      const Node& p = t_[v];
      if (min_dist2(p, c) > r2) continue;
      if (max_dist2(p, c) <= r2) {
        ret += p.cnt;
        continue;
      }
      if (dist2(p.p, c) <= r2) ++ret;
      if (p.ch[0] >= 0) st[sp++] = p.ch[0];
      if (p.ch[1] >= 0) st[sp++] = p.ch[1];
    }
    return ret;
  }

  // 球に入る点の番号を f に渡す。
  template <class F> void search(const Pos& c, long long r2, F f) const {
    if (n_ == 0) return;
    int st[128];
    int sp = 0;
    st[sp++] = root_;
    while (sp) {
      const int v = st[--sp];
      const Node& p = t_[v];
      if (min_dist2(p, c) > r2) continue;
      if (dist2(p.p, c) <= r2) f(id_[p.pt]);
      if (p.ch[0] >= 0) st[sp++] = p.ch[0];
      if (p.ch[1] >= 0) st[sp++] = p.ch[1];
    }
  }

  // 一番近い点までの距離の 2 乗。点が無ければ -1。
  long long nearest2(const Pos& c) const {
    if (n_ == 0) return -1;
    long long best = -1;
    near(root_, c, best);
    return best;
  }

 private:
  struct Node {
    Pos lo, hi;    // 外接直方体 (半開)
    Pos p;         // 自分の点
    int ch[2];     // 子。無ければ -1
    int pt;        // 自分の点の番号 (pt_ の添字)
    int cnt;       // 部分木の点の数
  };

  int n_ = 0, root_ = -1;
  std::vector<Node> t_;
  std::vector<Pos> pt_;
  std::vector<int> id_;

  // [lo[k], hi[k]) の外にあるときだけ正の距離。分岐を入れずに max で出す。
  [[gnu::always_inline]] static long long axis_dist(pos_t a, pos_t lo, pos_t hi) {
    const long long d = std::max((long long)lo - a, (long long)a - (long long)(hi - 1));
    return d > 0 ? d : 0;
  }
  [[gnu::always_inline]] static long long min_dist2(const Node& p, const Pos& c) {
    long long s = 0;
    for (int k = 0; k < K; ++k) {
      const long long d = axis_dist(c[k], p.lo[k], p.hi[k]);
      s += d * d;
    }
    return s;
  }
  [[gnu::always_inline]] static long long max_dist2(const Node& p, const Pos& c) {
    long long s = 0;
    for (int k = 0; k < K; ++k) {
      const long long a = std::abs((long long)p.lo[k] - c[k]), b = std::abs((long long)p.hi[k] - 1 - c[k]);
      const long long d = std::max(a, b);
      s += d * d;
    }
    return s;
  }
  [[gnu::always_inline]] static long long dist2(const Pos& a, const Pos& b) {
    long long s = 0;
    for (int k = 0; k < K; ++k) {
      const long long d = (long long)a[k] - b[k];
      s += d * d;
    }
    return s;
  }

  int build(std::vector<int>& idx, int l, int r, int dep) {
    if (l >= r) return -1;
    const int mid = (l + r) >> 1;
    const int dim = dep % K;
    const std::vector<Pos>& pt = pt_;
    std::nth_element(idx.begin() + l, idx.begin() + mid, idx.begin() + r,
                     [&pt, dim](int a, int b) { return pt[a][dim] < pt[b][dim]; });
    const int v = (int)t_.size();
    t_.emplace_back();
    const int i = idx[mid];
    const int ia = build(idx, l, mid, dep + 1);
    const int ib = build(idx, mid + 1, r, dep + 1);
    Node& p = t_[v];
    p.pt = i;
    p.p = pt_[i];
    p.ch[0] = ia;
    p.ch[1] = ib;
    for (int k = 0; k < K; ++k) p.lo[k] = p.p[k], p.hi[k] = p.p[k] + 1;
    p.cnt = 1;
    for (int c = 0; c < 2; ++c) {
      if (p.ch[c] < 0) continue;
      const Node& q = t_[p.ch[c]];
      for (int k = 0; k < K; ++k) p.lo[k] = std::min(p.lo[k], q.lo[k]), p.hi[k] = std::max(p.hi[k], q.hi[k]);
      p.cnt += q.cnt;
    }
    return v;
  }

  // 近い側の子から降り、外接直方体との距離が今の最善以上なら打ち切る。
  void near(int v, const Pos& c, long long& best) const {
    const Node& p = t_[v];
    if (best >= 0 && min_dist2(p, c) >= best) return;
    const long long d2 = dist2(p.p, c);
    if (best < 0 || d2 < best) best = d2;
    const int a = p.ch[0], b = p.ch[1];
    if (a < 0) {
      if (b >= 0) near(b, c, best);
      return;
    }
    if (b < 0) {
      near(a, c, best);
      return;
    }
    if (min_dist2(t_[a], c) <= min_dist2(t_[b], c)) {
      near(a, c, best);
      near(b, c, best);
    } else {
      near(b, c, best);
      near(a, c, best);
    }
  }
};
