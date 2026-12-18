#pragma once
#include <algorithm>
#include <array>
#include <cstdlib>
#include <numeric>
#include <vector>
// K 次元の KD 木。1 点につき 1 ノードを置く形 (点を節に置き、左右の部分木に残りを分ける)。
// 深さを K で割った余りで軸を選び、その軸の中央値で分ける。各節は外接直方体 (半開) と、
// 部分木のモノイドの値と、自分の点の値を持つ。
//
// モノイドは構造体 M で渡す (neo のセグメント木と同じ決まり)。M は可換を前提とする。
// 可換でない M を渡したときの積の順は決めない。
//   using T、static T ti() (単位元)、static T op(T a, T b)
//
// 点 i の値は set (置き換え) と mul (op で足す) で変えられる。直方体の範囲は半開
// [lo[0], hi[0]) × … で受け、空なら M::ti() を返す。1 点の更新は O(log N)、
// 範囲の値は O(sqrt N) (外接直方体が範囲に入る節を丸ごと足し、交わらない節を打ち切る)。
// 直方体に入る点の値は enum_cuboid で列挙できる (順序は問わない)。
// 球は中心 c と半径の 2 乗 r2 で受け (距離は各軸の差の 2 乗の和)、KdBall の数え上げと
// 同じ枝刈りで O(sqrt N)。同じ座標の点が複数あってもよい (別の節になる)。
template <class pos_t, int K, class M> class KdTree {
 public:
  using T = typename M::T;
  using Pos = std::array<pos_t, K>;

  KdTree() {}
  // pt[i] に値 v[i] を載せる。
  KdTree(const std::vector<Pos>& pt, const std::vector<T>& v) {
    n_ = (int)pt.size();
    pt_ = pt;
    cur_ = v;
    t_.reserve(n_);
    pos_.assign(n_, -1);
    if (n_ == 0) return;
    std::vector<int> idx(n_);
    std::iota(idx.begin(), idx.end(), 0);
    root_ = build(idx, 0, n_, 0, -1);
  }

  int size() const { return n_; }

  // 点 i の値を v にする。
  [[gnu::always_inline]] void set(int i, T v) {
    cur_[i] = v;
    int p = pos_[i];
    t_[p].val = v;
    for (; p >= 0; p = t_[p].par) pull(p);
  }

  // 点 i の値を M::op(今の値, v) にする。
  [[gnu::always_inline]] void mul(int i, T v) { set(i, M::op(cur_[i], v)); }

  // [lo[0], hi[0]) × … × [lo[K-1], hi[K-1]) の値。空なら M::ti()。
  T prod(const Pos& lo, const Pos& hi) const {
    for (int k = 0; k < K; ++k)
      if (!(lo[k] < hi[k])) return M::ti();
    if (n_ == 0) return M::ti();
    return prod_(root_, lo, hi);
  }

  // 中心 c、半径の 2 乗 r2 の球 (各軸の差の 2 乗の和が r2 以下) に入る点の値の積。
  // 球が無ければ (r2 < 0 も) M::ti()。
  T prod_ball(const Pos& c, long long r2) const {
    if (n_ == 0) return M::ti();
    return prod_ball_(root_, c, r2);
  }

  // [lo[0], hi[0]) × … × [lo[K-1], hi[K-1]) に入る点の値の列。順序は問わない。
  std::vector<T> enum_cuboid(const Pos& lo, const Pos& hi) const {
    std::vector<T> ret;
    for (int k = 0; k < K; ++k)
      if (!(lo[k] < hi[k])) return ret;
    if (n_ == 0) return ret;
    enum_(root_, lo, hi, ret);
    return ret;
  }

 private:
  struct Node {
    Pos lo, hi;    // 外接直方体 (半開)
    Pos p;         // 自分の点
    int ch[2];     // 子。無ければ -1
    int par;       // 親。根は -1
    T val;         // 自分の点の値
    T sum;         // 部分木の値
  };

  int n_ = 0, root_ = -1;
  std::vector<Node> t_;
  std::vector<Pos> pt_;
  std::vector<int> pos_;
  std::vector<T> cur_;

  [[gnu::always_inline]] void pull(int v) {
    Node& p = t_[v];
    p.sum = p.val;
    if (p.ch[0] >= 0) p.sum = M::op(p.sum, t_[p.ch[0]].sum);
    if (p.ch[1] >= 0) p.sum = M::op(p.sum, t_[p.ch[1]].sum);
  }

  int build(std::vector<int>& idx, int l, int r, int dep, int par) {
    if (l >= r) return -1;
    const int mid = (l + r) >> 1;
    const int dim = dep % K;
    const std::vector<Pos>& pt = pt_;
    std::nth_element(idx.begin() + l, idx.begin() + mid, idx.begin() + r,
                     [&pt, dim](int a, int b) { return pt[a][dim] < pt[b][dim]; });
    const int v = (int)t_.size();
    t_.emplace_back();
    const int i = idx[mid];
    const int ia = build(idx, l, mid, dep + 1, v);
    const int ib = build(idx, mid + 1, r, dep + 1, v);
    Node& p = t_[v];
    p.p = pt_[i];
    p.ch[0] = ia;
    p.ch[1] = ib;
    p.par = par;
    p.val = cur_[i];
    for (int k = 0; k < K; ++k) p.lo[k] = p.p[k], p.hi[k] = p.p[k] + 1;
    for (int c = 0; c < 2; ++c) {
      if (p.ch[c] < 0) continue;
      const Node& q = t_[p.ch[c]];
      for (int k = 0; k < K; ++k) p.lo[k] = std::min(p.lo[k], q.lo[k]), p.hi[k] = std::max(p.hi[k], q.hi[k]);
    }
    pull(v);
    pos_[i] = v;
    return v;
  }

  T prod_(int v, const Pos& lo, const Pos& hi) const {
    const Node& p = t_[v];
    bool out = false, all = true;
    for (int k = 0; k < K; ++k) {
      if (p.hi[k] <= lo[k] || hi[k] <= p.lo[k]) out = true;
      if (!(lo[k] <= p.lo[k] && p.hi[k] <= hi[k])) all = false;
    }
    if (out) return M::ti();
    if (all) return p.sum;
    T ret = M::ti();
    bool in = true;
    for (int k = 0; k < K; ++k)
      if (!(lo[k] <= p.p[k] && p.p[k] < hi[k])) in = false;
    if (in) ret = p.val;
    if (p.ch[0] >= 0) ret = M::op(ret, prod_(p.ch[0], lo, hi));
    if (p.ch[1] >= 0) ret = M::op(ret, prod_(p.ch[1], lo, hi));
    return ret;
  }

  // 球との距離の下限と上限 (KdBall と同じ)。外接直方体は半開 [lo, hi)。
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

  // 外接直方体との距離の下限が r2 を超える節を打ち切り、上限が r2 以下なら節をまとめて返す。
  T prod_ball_(int v, const Pos& c, long long r2) const {
    const Node& p = t_[v];
    if (min_dist2(p, c) > r2) return M::ti();
    if (max_dist2(p, c) <= r2) return p.sum;
    T ret = M::ti();
    if (dist2(p.p, c) <= r2) ret = p.val;
    if (p.ch[0] >= 0) ret = M::op(ret, prod_ball_(p.ch[0], c, r2));
    if (p.ch[1] >= 0) ret = M::op(ret, prod_ball_(p.ch[1], c, r2));
    return ret;
  }

  // 交わらない節を打ち切り、自分の点が範囲に入っていれば値を積む。
  void enum_(int v, const Pos& lo, const Pos& hi, std::vector<T>& ret) const {
    const Node& p = t_[v];
    for (int k = 0; k < K; ++k)
      if (p.hi[k] <= lo[k] || hi[k] <= p.lo[k]) return;
    bool in = true;
    for (int k = 0; k < K; ++k)
      if (!(lo[k] <= p.p[k] && p.p[k] < hi[k])) in = false;
    if (in) ret.push_back(p.val);
    if (p.ch[0] >= 0) enum_(p.ch[0], lo, hi, ret);
    if (p.ch[1] >= 0) enum_(p.ch[1], lo, hi, ret);
  }
};
