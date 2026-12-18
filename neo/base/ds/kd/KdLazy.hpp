#pragma once
#include <algorithm>
#include <array>
#include <cstddef>
#include <numeric>
#include <vector>
// K 次元の KD 木で、直方体の範囲への作用を積み、直方体の範囲の値のモノイドの積を返す (遅延)。
// 葉に 8 点までの束を置く形で、節の添字はセグメント木と同じ (子は 2v と 2v+1) の 2 分木。
// 深さを K で割った余りで軸を選び、その軸の中央値で左右に半分に分け、残りが 8 点以下になったら葉にする。
// 内部の節は外接直方体 (半開) と部分木の値の積とまだ子に配っていない作用を持つ。
// 葉は外接直方体と束の範囲 [l, r) と束の点の値の積と、まだ束の点に当てていない作用を持つ。
// 点の番号 i から、その点がある葉の節と束の中の位置を引ける。
//
// モノイドは構造体 M で渡す (neo のセグメント木と同じ決まり)。M は可換を前提とする。
// 可換でない M を渡したときの積の順は決めない。
//   using T、static T ti() (単位元)、static T op(T a, T b)
// 作用は構造体 A で渡す。
//   using E、static void mp(T& v, const E& e)、static void cp(E& pre, const E& suf)
// mp は点の値にも、節が持つ部分木の積にも当てる。
// 積の上でも同じ形で書ける作用だけを受ける (和に v -> a v + b を当てるときは、値に点の数を並べて b の分を数で掛ける)。
//
// 直方体の範囲は半開 [lo[0], hi[0]) × … で受け、空なら M::ti() を返す。
// 1 点の更新は O(log N) (葉の束の 8 点までに作用を配ってから直す)。
// 直方体の作用と積は O(sqrt N) が期待値 (外接直方体が範囲に入る節にまとめて当て、交わらない節を打ち切る)。
// 葉まで来たら束の点を 1 つずつ見る。積は作用を子に配ってから降りる。
// 同じ座標の点が複数あってもよい (別の位置に入る)。
// 束を 8 点にしたのは、試作で 4、8、16、32、64 を比べて 8 が一番速かったため。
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
    if (n_ == 0) return;
    bpt_.resize(n_);
    val_.resize(n_);
    leaf_of_.resize(n_);
    slot_.resize(n_);
    t_.resize(max_index(n_, 1) + 1);
    std::vector<int> idx(n_);
    std::iota(idx.begin(), idx.end(), 0);
    build(idx, pt, v, 0, n_, 0, 1);
  }

  int size() const { return n_; }

  // 点 i の値を v にする。
  // 根から葉まで作用を配り、葉の束の点の値に配ってから書き、戻りに積を直す。
  void set(int i, T v) {
    const int lv = leaf_of_[i];
    push_path(lv);
    flush_leaf(lv);
    val_[slot_[i]] = v;
    t_[lv].sum = leaf_sum(lv);
    for (int x = lv >> 1; x; x >>= 1) pull(x);
  }

  // 点 i の値。根から葉まで作用を配ってから読む。
  T get(int i) {
    const int lv = leaf_of_[i];
    push_path(lv);
    T x = val_[slot_[i]];
    const Node& p = t_[lv];
    if (p.has) A::mp(x, p.laz);
    return x;
  }

  // [lo[0], hi[0]) × … の点に e を当てる。
  void apply(const Pos& lo, const Pos& hi, E e) {
    for (int k = 0; k < K; ++k)
      if (!(lo[k] < hi[k])) return;
    if (n_ == 0) return;
    apply_(1, lo, hi, e);
  }

  // [lo[0], hi[0]) × … の点の値の積。空なら M::ti()。作用を配るので const ではない。
  T prod(const Pos& lo, const Pos& hi) {
    for (int k = 0; k < K; ++k)
      if (!(lo[k] < hi[k])) return M::ti();
    if (n_ == 0) return M::ti();
    return prod_(1, lo, hi);
  }

 private:
  static constexpr int B = 8;  // 葉にまとめる点の数の上限

  struct Node {
    Pos lo, hi;  // 外接直方体 (半開)
    T sum;       // 部分木 (葉では束) の値の積
    E laz;       // まだ子または束の点に配っていない作用
    int l, r;    // 葉なら束の点の範囲 [l, r)。内部なら l = -1
    bool has;    // laz があるか
  };

  int n_ = 0;
  std::vector<Node> t_;
  std::vector<Pos> bpt_;      // 束の順に並べた点の座標
  std::vector<T> val_;        // 束の順の値 (葉の作用はまだ当てていない)
  std::vector<int> leaf_of_;  // 点 i がある葉の節
  std::vector<int> slot_;     // 点 i の束の位置 (bpt_ と val_ の添字)

  // num 点を node から build したときに使う、いちばん大きい節の添字。
  static int max_index(int num, int node) {
    if (num <= B) return node;
    const int left = num >> 1;
    return std::max(max_index(left, 2 * node), max_index(num - left, 2 * node + 1));
  }

  [[gnu::always_inline]] static bool in_box(const Pos& lo, const Pos& hi, const Pos& q) {
    for (int k = 0; k < K; ++k)
      if (!(lo[k] <= q[k] && q[k] < hi[k])) return false;
    return true;
  }

  [[gnu::always_inline]] void apply_node(int v, const E& e) {
    Node& p = t_[v];
    A::mp(p.sum, e);
    if (p.has) A::cp(p.laz, e);
    else p.laz = e, p.has = true;
  }

  [[gnu::always_inline]] void push(int v) {
    Node& p = t_[v];
    if (!p.has) return;
    apply_node(2 * v, p.laz);
    apply_node(2 * v + 1, p.laz);
    p.has = false;
  }

  [[gnu::always_inline]] void pull(int v) {
    t_[v].sum = M::op(t_[2 * v].sum, t_[2 * v + 1].sum);
  }

  // 葉 v の作用を束の点の値に配る。
  [[gnu::always_inline]] void flush_leaf(int v) {
    Node& p = t_[v];
    if (!p.has) return;
    for (int j = p.l; j < p.r; ++j) A::mp(val_[j], p.laz);
    p.has = false;
  }

  [[gnu::always_inline]] T leaf_sum(int v) const {
    const Node& p = t_[v];
    T s = val_[p.l];
    for (int j = p.l + 1; j < p.r; ++j) s = M::op(s, val_[j]);
    return s;
  }

  // 根から lv の親まで、上の節の作用を子に配る。
  [[gnu::always_inline]] void push_path(int lv) {
    int path[40];
    int len = 0;
    for (int x = lv >> 1; x; x >>= 1) path[len++] = x;
    for (int j = len - 1; j >= 0; --j) push(path[j]);
  }

  void build(std::vector<int>& idx, const std::vector<Pos>& pt, const std::vector<T>& v,
             int l, int r, int dep, int node) {
    if (r - l <= B) {
      Pos lo = pt[idx[l]], hi = lo;
      T s = v[idx[l]];
      {
        const int i = idx[l];
        bpt_[l] = pt[i];
        val_[l] = v[i];
        leaf_of_[i] = node;
        slot_[i] = l;
      }
      for (int j = l + 1; j < r; ++j) {
        const int i = idx[j];
        const Pos& q = pt[i];
        bpt_[j] = q;
        val_[j] = v[i];
        leaf_of_[i] = node;
        slot_[i] = j;
        for (int k = 0; k < K; ++k) {
          if (q[k] < lo[k]) lo[k] = q[k];
          if (hi[k] < q[k]) hi[k] = q[k];
        }
        s = M::op(s, v[i]);
      }
      for (int k = 0; k < K; ++k) hi[k] = hi[k] + 1;
      Node& p = t_[node];
      p.lo = lo;
      p.hi = hi;
      p.sum = s;
      p.l = l;
      p.r = r;
      p.has = false;
      return;
    }
    const int mid = (l + r) >> 1;
    const int dim = dep % K;
    std::nth_element(idx.begin() + l, idx.begin() + mid, idx.begin() + r,
                     [&pt, dim](int a, int b) { return pt[a][dim] < pt[b][dim]; });
    build(idx, pt, v, l, mid, dep + 1, 2 * node);
    build(idx, pt, v, mid, r, dep + 1, 2 * node + 1);
    Node& p = t_[node];
    const Node& a = t_[2 * node];
    const Node& b = t_[2 * node + 1];
    for (int k = 0; k < K; ++k) {
      p.lo[k] = std::min(a.lo[k], b.lo[k]);
      p.hi[k] = std::max(a.hi[k], b.hi[k]);
    }
    p.sum = M::op(a.sum, b.sum);
    p.l = -1;
    p.has = false;
  }

  void apply_(int v, const Pos& lo, const Pos& hi, const E& e) {
    const Node& p = t_[v];
    bool out = false, all = true;
    for (int k = 0; k < K; ++k) {
      const pos_t a = p.lo[k], b = p.hi[k];
      if (b <= lo[k] || hi[k] <= a) out = true;
      if (!(lo[k] <= a && b <= hi[k])) all = false;
    }
    if (out) return;
    if (all) {
      apply_node(v, e);
      return;
    }
    if (p.l >= 0) {
      flush_leaf(v);
      const int l = p.l, r = p.r;
      for (int j = l; j < r; ++j)
        if (in_box(lo, hi, bpt_[j])) A::mp(val_[j], e);
      t_[v].sum = leaf_sum(v);
      return;
    }
    push(v);
    apply_(2 * v, lo, hi, e);
    apply_(2 * v + 1, lo, hi, e);
    pull(v);
  }

  T prod_(int v, const Pos& lo, const Pos& hi) {
    const Node& p = t_[v];
    bool out = false, all = true;
    for (int k = 0; k < K; ++k) {
      const pos_t a = p.lo[k], b = p.hi[k];
      if (b <= lo[k] || hi[k] <= a) out = true;
      if (!(lo[k] <= a && b <= hi[k])) all = false;
    }
    if (out) return M::ti();
    if (all) return p.sum;
    if (p.l >= 0) {
      T ret = M::ti();
      const bool has = p.has;
      const E& laz = p.laz;
      for (int j = p.l; j < p.r; ++j) {
        if (!in_box(lo, hi, bpt_[j])) continue;
        T x = val_[j];
        if (has) A::mp(x, laz);
        ret = M::op(ret, x);
      }
      return ret;
    }
    push(v);
    const T a = prod_(2 * v, lo, hi);
    return M::op(a, prod_(2 * v + 1, lo, hi));
  }
};
