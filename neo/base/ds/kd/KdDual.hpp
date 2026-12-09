#pragma once
#include <algorithm>
#include <array>
#include <cstdlib>
#include <numeric>
#include <type_traits>
#include <vector>
// K 次元の KD 木で、点の集合に直方体の作用を積み、点の値を読む (双対の形)。1 点につき 1 ノードを
// 置く形 (点を節に置き、左右の部分木に残りを分ける)。深さを K で割った余りで軸を選ぶ。
// 各節は外接直方体 (半開) と作用 (a, b) と自分の点の値を持ち、作用は値に v -> a v + b を当てる。
//
// 直方体が節の外接直方体を丸ごと覆えば節に積み (自分の点の値にも当てる)、部分的なら子に配ってから
// 自分の点を見て降りる。点の値は、根からその節まで作用を配ってから読む。作用は順序を持つので、
// 配らずに経路を重ねると、先祖に新しい作用が積まれたときに順序が入れ替わる (だから get で配る)。
// 範囲は球 (中心 c と半径の 2 乗 r2、距離は各軸の差の 2 乗の和) でも受ける。球の枝刈りは
// KdBall の数え上げと同じで、外接直方体との距離の下限が r2 を超える節を打ち切り、
// 上限が r2 以下なら節にまとめて積む。
//
// 環は構造体 M で渡す。
//   using T、static T mul(T a, T b)、static T add(T a, T b)、static T one()、static T zero()
// 加算だけのときは a = 1 を渡す。
namespace kd_dual_internal {
// 移行のための形。値の型は T で受ける (移行の間だけ、古い W も受ける)。
template <class M, class= void> struct value_type { using type= typename M::W; };
template <class M> struct value_type<M, std::void_t<typename M::T>> { using type= typename M::T; };
}  // namespace kd_dual_internal
template <class M, int K> class KdDual {
 public:
  using T = typename kd_dual_internal::value_type<M>::type;
  using Pos = std::array<int, K>;

  KdDual() {}
  // pt[i] の初期値を init[i] とする。
  KdDual(const std::vector<Pos>& pt, const std::vector<T>& init) {
    n_ = (int)pt.size();
    pt_ = pt;
    init_ = init;
    t_.reserve(n_);
    pos_.assign(n_, -1);
    if (n_ == 0) return;
    std::vector<int> idx(n_);
    std::iota(idx.begin(), idx.end(), 0);
    root_ = build(idx, 0, n_, 0, -1);
  }

  int size() const { return n_; }

  // [lo[0], hi[0]) × … の点に v -> a v + b を当てる。
  void apply(const Pos& lo, const Pos& hi, T a, T b) {
    for (int k = 0; k < K; ++k)
      if (!(lo[k] < hi[k])) return;
    if (n_ == 0) return;
    apply_(root_, lo, hi, a, b);
  }

  // 中心 c、半径の 2 乗 r2 の球に入る点に v -> a v + b を当てる。
  void apply_ball(const Pos& c, long long r2, T a, T b) {
    if (n_ == 0) return;
    apply_ball_(root_, c, r2, a, b);
  }

  // 点 i の値。根からその節まで作用を配ってから読む。
  T get(int i) {
    int path[64];
    int len = 0;
    for (int v = pos_[i]; v >= 0; v = t_[v].par) path[len++] = v;
    for (int j = len - 1; j >= 1; --j) push(path[j]);
    return t_[pos_[i]].own;
  }

 private:
  struct Node {
    Pos lo, hi;    // 外接直方体 (半開)
    Pos p;         // 自分の点
    int ch[2];     // 子。無ければ -1
    int par;       // 親。根は -1
    T a, b;        // 作用。恒等は (1, 0)
    T own;         // 自分の点の値
  };

  int n_ = 0, root_ = -1;
  std::vector<Node> t_;
  std::vector<Pos> pt_;
  std::vector<int> pos_;
  std::vector<T> init_;

  [[gnu::always_inline]] void apply_node(int v, T a, T b) {
    Node& p = t_[v];
    p.own = M::add(M::mul(a, p.own), b);
    p.a = M::mul(a, p.a);
    p.b = M::add(M::mul(a, p.b), b);
  }

  [[gnu::always_inline]] void push(int v) {
    Node& p = t_[v];
    if (p.a == M::one() && p.b == M::zero()) return;
    if (p.ch[0] >= 0) apply_node(p.ch[0], p.a, p.b);
    if (p.ch[1] >= 0) apply_node(p.ch[1], p.a, p.b);
    p.a = M::one();
    p.b = M::zero();
  }

  void apply_(int v, const Pos& lo, const Pos& hi, T a, T b) {
    const Node& p = t_[v];
    bool out = false, all = true;
    for (int k = 0; k < K; ++k) {
      if (p.hi[k] <= lo[k] || hi[k] <= p.lo[k]) out = true;
      if (!(lo[k] <= p.lo[k] && p.hi[k] <= hi[k])) all = false;
    }
    if (out) return;
    if (all) {
      apply_node(v, a, b);
      return;
    }
    push(v);
    bool in = true;
    for (int k = 0; k < K; ++k)
      if (!(lo[k] <= p.p[k] && p.p[k] < hi[k])) in = false;
    if (in) t_[v].own = M::add(M::mul(a, t_[v].own), b);
    if (p.ch[0] >= 0) apply_(p.ch[0], lo, hi, a, b);
    if (p.ch[1] >= 0) apply_(p.ch[1], lo, hi, a, b);
  }

  // 球との距離の下限と上限 (KdBall と同じ)。外接直方体は半開 [lo, hi)。
  [[gnu::always_inline]] static long long axis_dist(int a, int lo, int hi) {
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

  // 外接直方体との距離の下限が r2 を超える節を打ち切り、上限が r2 以下なら節にまとめて積む。
  void apply_ball_(int v, const Pos& c, long long r2, T a, T b) {
    const Node& p = t_[v];
    if (min_dist2(p, c) > r2) return;
    if (max_dist2(p, c) <= r2) {
      apply_node(v, a, b);
      return;
    }
    push(v);
    if (dist2(p.p, c) <= r2) t_[v].own = M::add(M::mul(a, t_[v].own), b);
    if (p.ch[0] >= 0) apply_ball_(p.ch[0], c, r2, a, b);
    if (p.ch[1] >= 0) apply_ball_(p.ch[1], c, r2, a, b);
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
    p.a = M::one();
    p.b = M::zero();
    p.own = init_[i];
    for (int k = 0; k < K; ++k) p.lo[k] = p.p[k], p.hi[k] = p.p[k] + 1;
    for (int c = 0; c < 2; ++c) {
      if (p.ch[c] < 0) continue;
      const Node& q = t_[p.ch[c]];
      for (int k = 0; k < K; ++k) p.lo[k] = std::min(p.lo[k], q.lo[k]), p.hi[k] = std::max(p.hi[k], q.hi[k]);
    }
    pos_[i] = v;
    return v;
  }
};

// 64 bit の整数環。作用は v -> a v + b。
struct KdRingI64 {
  using T = long long;
  static T mul(T a, T b) { return a * b; }
  static T add(T a, T b) { return a + b; }
  static T one() { return 1; }
  static T zero() { return 0; }
};

// mod 998244353 の環。
struct KdRingMod998 {
  using T = unsigned;
  static constexpr T MOD = 998244353;
  static T mul(T a, T b) { return (T)((unsigned long long)a * b % MOD); }
  static T add(T a, T b) {
    const T s = a + b;
    return s >= MOD ? s - MOD : s;
  }
  static T one() { return 1; }
  static T zero() { return 0; }
};
