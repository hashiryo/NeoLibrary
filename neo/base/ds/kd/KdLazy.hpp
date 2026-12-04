#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <numeric>
#include <vector>
// K 次元の KD 木で、直方体の範囲への作用を積み、直方体の範囲の値のモノイドの積を返す (遅延)。
// 1 点につき 1 ノードを置く形 (点を節に置き、左右の部分木に残りを分ける)。深さを K で割った
// 余りで軸を選び、その軸の中央値で分ける。各節は外接直方体 (半開) と、自分の点の値と、
// 部分木の値の積と、まだ子に配っていない作用を持つ。
//
// モノイドは構造体 M で渡す (neo のセグメント木と同じ決まり)。
//   using T、static T ti() (単位元)、static T op(T a, T b)
// 作用は構造体 A で渡す。
//   using E、static void mp(T& v, const E& e)、static void cp(E& pre, const E& suf)
// mp は点の値にも、節が持つ部分木の積にも当てる。積の上でも同じ形で書ける作用だけを受ける
// (和に v -> a v + b を当てるときは、値に点の数を並べて b の分を数で掛ける)。
//
// 直方体の範囲は半開 [lo[0], hi[0]) × … で受け、空なら M::ti() を返す。1 点の更新は O(log N)、
// 直方体の作用と積は O(sqrt N) が期待値 (外接直方体が範囲に入る節にまとめて当て、交わらない節を
// 打ち切る。積は作用を子に配ってから降りる)。同じ座標の点が複数あってもよい (別の節になる)。
// 作用の型 E は、既定で作れること (節の並びを既定で作るため)。
template <class pos_t, int K, class M, class A> class KdLazy {
 public:
  using T = typename M::T;
  using E = typename A::E;
  using Pos = std::array<pos_t, K>;

  KdLazy() {}
  // pt[i] に値 v[i] を載せる。
  KdLazy(const std::vector<Pos>& pt, const std::vector<T>& v) {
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

  // 点 i の値を v にする。根からその節まで作用を配ってから書き、戻りに積を直す。
  void set(int i, T v) {
    int path[64];
    int len = 0;
    for (int p = pos_[i]; p >= 0; p = t_[p].par) path[len++] = p;
    for (int j = len - 1; j >= 0; --j) push(path[j]);
    t_[pos_[i]].val = v;
    for (int j = 0; j < len; ++j) pull(path[j]);
  }

  // 点 i の値。根からその節まで作用を配ってから読む。
  T get(int i) {
    int path[64];
    int len = 0;
    for (int p = pos_[i]; p >= 0; p = t_[p].par) path[len++] = p;
    for (int j = len - 1; j >= 1; --j) push(path[j]);
    return t_[pos_[i]].val;
  }

  // [lo[0], hi[0]) × … の点に e を当てる。
  void apply(const Pos& lo, const Pos& hi, E e) {
    for (int k = 0; k < K; ++k)
      if (!(lo[k] < hi[k])) return;
    if (n_ == 0) return;
    apply_(root_, lo, hi, e);
  }

  // [lo[0], hi[0]) × … の点の値の積。空なら M::ti()。作用を配るので const ではない。
  T prod(const Pos& lo, const Pos& hi) {
    for (int k = 0; k < K; ++k)
      if (!(lo[k] < hi[k])) return M::ti();
    if (n_ == 0) return M::ti();
    return prod_(root_, lo, hi);
  }

 private:
  struct Node {
    Pos lo, hi;    // 外接直方体 (半開)
    Pos p;         // 自分の点
    int ch[2];     // 子。無ければ -1
    int par;       // 親。根は -1
    T val;         // 自分の点の値
    T sum;         // 部分木の値
    E laz;         // まだ子に配っていない作用
    bool has;      // laz があるか
  };

  int n_ = 0, root_ = -1;
  std::vector<Node> t_;
  std::vector<Pos> pt_;
  std::vector<int> pos_;
  std::vector<T> cur_;

  [[gnu::always_inline]] void apply_node(int v, const E& e) {
    Node& p = t_[v];
    A::mp(p.val, e);
    A::mp(p.sum, e);
    if (p.has) A::cp(p.laz, e);
    else p.laz = e, p.has = true;
  }

  [[gnu::always_inline]] void push(int v) {
    Node& p = t_[v];
    if (!p.has) return;
    if (p.ch[0] >= 0) apply_node(p.ch[0], p.laz);
    if (p.ch[1] >= 0) apply_node(p.ch[1], p.laz);
    p.has = false;
  }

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
    p.has = false;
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

  void apply_(int v, const Pos& lo, const Pos& hi, const E& e) {
    Node& p = t_[v];
    bool out = false, all = true;
    for (int k = 0; k < K; ++k) {
      if (p.hi[k] <= lo[k] || hi[k] <= p.lo[k]) out = true;
      if (!(lo[k] <= p.lo[k] && p.hi[k] <= hi[k])) all = false;
    }
    if (out) return;
    if (all) {
      apply_node(v, e);
      return;
    }
    push(v);
    bool in = true;
    for (int k = 0; k < K; ++k)
      if (!(lo[k] <= p.p[k] && p.p[k] < hi[k])) in = false;
    if (in) A::mp(p.val, e);
    if (p.ch[0] >= 0) apply_(p.ch[0], lo, hi, e);
    if (p.ch[1] >= 0) apply_(p.ch[1], lo, hi, e);
    pull(v);
  }

  T prod_(int v, const Pos& lo, const Pos& hi) {
    Node& p = t_[v];
    bool out = false, all = true;
    for (int k = 0; k < K; ++k) {
      if (p.hi[k] <= lo[k] || hi[k] <= p.lo[k]) out = true;
      if (!(lo[k] <= p.lo[k] && p.hi[k] <= hi[k])) all = false;
    }
    if (out) return M::ti();
    if (all) return p.sum;
    push(v);
    T ret = M::ti();
    bool in = true;
    for (int k = 0; k < K; ++k)
      if (!(lo[k] <= p.p[k] && p.p[k] < hi[k])) in = false;
    if (in) ret = p.val;
    if (p.ch[0] >= 0) ret = M::op(ret, prod_(p.ch[0], lo, hi));
    if (p.ch[1] >= 0) ret = M::op(ret, prod_(p.ch[1], lo, hi));
    return ret;
  }
};
