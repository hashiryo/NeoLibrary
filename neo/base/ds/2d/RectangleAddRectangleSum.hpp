#pragma once
#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
// 2 次元の矩形への加算と矩形の和を、全部の操作を先に受け取ってまとめて解く形 (オフライン)。
// 加算する長方形 [l, r) × [d, u) に w を足したあと、長方形 [l, r) × [d, u) の和を答える。
//
// 長方形の加算の、左下 (X, Y) からの和への寄与は
//   w (max(0, X - l) - max(0, X - r)) (max(0, Y - d) - max(0, Y - u))
// で、展開すると角 (l, d), (l, u), (r, d), (r, u) に符号 +, -, -, + で置いた s (X - a) (Y - b)
// の和になる。x = a で角を有効にしながら問いの角を x の昇順に掃き、
//   S(X, Y) = Σ s (X - a) (Y - b) = X Y Σ s - X Σ s b - Y Σ s a + Σ s a b
// を b を圧縮した Fenwick で読む (4 つの係数を別の配列で持つ)。問いの和は
// S(r, u) - S(l, u) - S(r, d) + S(l, d)。全体で O((N + Q) log (N + Q))。
// 重みの型 W は、座標を W(n) で作れて + - * のできる型 (ZMod など) を受ける。
template <class T = int, class W = ZMod<998244353>> class RectangleAddRectangleSum {
 public:
  // 長方形 [l, r) × [d, u) に w を足す。空の長方形 (l >= r か d >= u) は捨てる。
  void add(T l, T d, T r, T u, W w) {
    if (!(l < r && d < u)) return;
    adds_.push_back({l, d, r, u});
    ws_.push_back(std::move(w));
  }

  // 長方形 [l, r) × [d, u) の和の問いを積み、問いの番号 (0 始まり) を返す。
  int sum(T l, T d, T r, T u) {
    qs_.push_back({l, d, r, u});
    return (int)qs_.size() - 1;
  }

  // 問いの番号の順に、和を返す。
  std::vector<W> solve() const {
    std::vector<W> ans(qs_.size());
    const int n = (int)adds_.size(), q = (int)qs_.size();
    if (n == 0 || q == 0) return ans;
    // 加算の角と、問いの角。
    std::vector<Corner> cs;
    cs.reserve(4 * n);
    for (int i = 0; i < n; ++i) {
      const Rect& e = adds_[i];
      const W& w = ws_[i];
      cs.push_back({e.l, e.d, w});
      cs.push_back({e.r, e.d, -w});
      cs.push_back({e.l, e.u, -w});
      cs.push_back({e.r, e.u, w});
    }
    std::vector<T> bs(cs.size());
    for (std::size_t i = 0; i < cs.size(); ++i) bs[i] = cs[i].b;
    std::sort(bs.begin(), bs.end());
    bs.erase(std::unique(bs.begin(), bs.end()), bs.end());
    std::sort(cs.begin(), cs.end(), [](const Corner& p, const Corner& e) { return p.a < e.a; });
    std::vector<Pt> ps;
    ps.reserve(4 * q);
    for (int i = 0; i < q; ++i) {
      const Rect& e = qs_[i];
      ps.push_back({e.r, e.u, i, false});
      ps.push_back({e.l, e.u, i, true});
      ps.push_back({e.r, e.d, i, true});
      ps.push_back({e.l, e.d, i, false});
    }
    std::sort(ps.begin(), ps.end(), [](const Pt& p, const Pt& e) { return p.x < e.x; });
    Fenwick fen(bs.size());
    std::size_t j = 0;
    for (const Pt& pt : ps) {
      while (j < cs.size() && cs[j].a <= pt.x) {
        const Corner& c = cs[j++];
        const W cb = W(c.b);
        fen.add(std::size_t(std::lower_bound(bs.begin(), bs.end(), c.b) - bs.begin()), c.s, c.s * cb, c.s * W(c.a), c.s * cb * W(c.a));
      }
      W s0, s1, s2, s3;
      fen.prefix(std::size_t(std::upper_bound(bs.begin(), bs.end(), pt.y) - bs.begin()), s0, s1, s2, s3);
      const W val = W(pt.x) * W(pt.y) * s0 - W(pt.x) * s1 - W(pt.y) * s2 + s3;
      ans[pt.id] = pt.neg ? ans[pt.id] - val : ans[pt.id] + val;
    }
    return ans;
  }

 private:
  struct Rect {
    T l, d, r, u;
  };
  // 角 (a, b) に符号つきの重み s を置く。
  struct Corner {
    T a, b;
    W s;
  };
  // 問いの角 (x, y)。neg なら引く。
  struct Pt {
    T x, y;
    int id;
    bool neg;
  };
  // b の添字について 4 つの係数 (Σs, Σ s b, Σ s a, Σ s a b) を別の配列で持つ。
  struct Fenwick {
    std::vector<W> s0, s1, s2, s3;
    explicit Fenwick(std::size_t n) : s0(n + 1), s1(n + 1), s2(n + 1), s3(n + 1) {}
    [[gnu::always_inline]] void add(std::size_t i, const W& a0, const W& a1, const W& a2, const W& a3) {
      const std::size_t n = s0.size();
      for (++i; i < n; i += i & -i) s0[i] += a0, s1[i] += a1, s2[i] += a2, s3[i] += a3;
    }
    // 添字 [0, i) の和。
    [[gnu::always_inline]] void prefix(std::size_t i, W& a0, W& a1, W& a2, W& a3) const {
      a0 = a1 = a2 = a3 = W();
      for (; i; i &= i - 1) a0 += s0[i], a1 += s1[i], a2 += s2[i], a3 += s3[i];
    }
  };

  std::vector<Rect> adds_, qs_;
  std::vector<W> ws_;
};
