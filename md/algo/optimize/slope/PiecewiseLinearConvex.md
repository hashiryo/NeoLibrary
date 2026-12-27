---
title: 区分線形な凸関数 (slope trick)
documentation_of: ../../neo/algo/optimize/slope/PiecewiseLinearConvex.hpp
---

区分線形な凸関数 f を持ち、足し算、平行移動、累積最小、窓の最小、inf-convolution、最小値と argmin の問いを載せます。

```cpp
template <class T = long long> class PiecewiseLinearConvex {
  PiecewiseLinearConvex();                                                   // f(x) = 0
  explicit PiecewiseLinearConvex(const std::vector<std::pair<T, T>>& ramps);  // f(x) = sum max(0, a(x-x0))
  void add_const(D c);                  // f(x) += c
  void add_linear(T a);                 // f(x) += a x
  void add_abs(T a, T x0);              // f(x) += a|x-x0|
  void add_ramp(T a, T x0);             // f(x) += max(0, a(x-x0))
  void add_max(T a, T b, T x0);         // f(x) += max(a(x-x0), b(x-x0)) (a < b)
  void add_inf(bool right, T x0);       // x < x0 (right=false) か x > x0 (right=true) で +inf
  void subtract_abs(T a, T x0);         // f(x) -= a|x-x0|
  void subtract_ramp(T a, T x0);        // f(x) -= max(0, a(x-x0))
  void subtract_max(T a, T b, T x0);    // f(x) -= max(a(x-x0), b(x-x0)) (a < b)
  void shift(T x0);                     // f(x) <- f(x-x0)
  void chmin_cum(bool rev = false);     // f(x) <- min_{y<=x} f(y)、rev=true で min_{x<=y}
  void chmin_slide_win(T lb, T ub);     // f(x) <- min_{lb<=y<=ub} f(x-y)
  void inf_convolve(PiecewiseLinearConvex g);  // f(x) <- min_{y+z=x} f(y) + g(z)
  std::optional<D> operator()(T x);     // f(x)。定義域の外は nullopt
  std::optional<D> min();               // 最小値。下に有界でなければ nullopt
  std::array<T, 2> argmin();            // 最小を取る x の区間。端の無い側へ伸びるときと解が無いときは {1, 0}
  std::size_t size() const;             // 折れ点の数
  PiecewiseLinearConvex& operator+=(PiecewiseLinearConvex g);
  PiecewiseLinearConvex operator+(PiecewiseLinearConvex g) const;
};
```

`T` は 32 bit か 64 bit の符号付き整数です。値の計算は、`T` が 32 bit なら 64 bit、64 bit なら 128 bit (`D`) で行います。`add_inf` で定義域を狭めると、外側では `operator()` と `min()` が nullopt を返します。

## 使い方

```cpp
// 列を狭義単調増加にする最小の変更量: f(x) = min_{y<=x} f(y) + |x - a_i|
PiecewiseLinearConvex<long long> f;
for (long long v : a) {
  f.chmin_cum();
  f.add_abs(1, v);
}
long long ans = (long long)f.min().value();
```

## inf-convolution

`inf_convolve` は、2 つの凸関数の inf-convolution

$$(f \square g)(x) = \min_{y+z=x} f(y) + g(z)$$

を f に代入します。和 (`operator+=`) が「同じ流量を 2 つの関数で分けずに足す」のに対して、inf-convolution は「流量 x を y と z に分け、2 つの関数の費用の和を最小にする」操作です。直並列の網の最小費用流では、直列が和、並列が inf-convolution になります ([直並列の最小費用 b-flow](../flow/SeriesParallelMinCostFlow.md))。

定義域はどちらも空でない区間で、片側だけ無限でも、両側とも無限でもかまいません。凸共役を取ると和と inf-convolution が入れ替わる ($(f \square g)^* = f^* + g^*$) ので、答えの関数は、2 つの関数の区間 (傾き, 幅) を傾きの順に細かく切り分け、同じ傾きの範囲にある折れ点の x を足したものになります。実装では、小さい方の木の節の傾きで大きい方の木を split し、節の区間の中にある大きい方の x に、小さい方の節の x を遅延で足して join します。定義域が有限の側は、共役が無限まで伸びるので、その側は定義域の端の x を遅延に使います。

計算量は O(s log(L/s + 1)) です (s は小さい方のノードの数、L は大きい方のノードの数)。和の併合と同じ形の見積もりで、小さい方の区間を 1 つずつ入れる O(s log L) の版より、大きさが偏ったときに軽くなります。inf-convolution は可換 (f □ g = g □ f) で、結合します。

答えが下に有界でない組 (共役の定義域に 0 が入らないとき) は `assert` で止めます。片側だけ無限の定義域を持つ関数どうしを畳んで、下に有界でなくなる場合です (f が左に無限で右端の傾きが負、g が右に無限で左端の傾きが正、など)。直並列の最小費用流のように定義域が両側とも有限なら、この `assert` は動きません。

```cpp
// 辺の遷移 f <- f □ (y >= 0 で |y - C|)
PiecewiseLinearConvex<long long> h;
h.add_abs(1, C), h.add_inf(false, 0);
f.inf_convolve(std::move(h));
```

## 中身

折れ点と、そこで傾きが増える量を WBT (左右の部分木の重みの比を 4 以下に保つ二分探索木) に載せ、最小を取る折れ点の左の部分木と右の部分木に分けて持ちます。重みは部分木の節の数に 1 を足したもので、空の番兵も 1 と数えます。join は、つないだあとの外側とつないだ側の比を見て、そのまま・1 回転・2 回転の 3 通りに直します (Blelloch, Ferizovic, Sun "Just Join for Parallel Ordered Sets" の重み平衡の join)。今の Library の版は、回転したあとの釣り合いを見ない 1 回転までの join で、重みも節の数だけです (2026-12-12 に NeoLibrary だけ直しました)。各部分木は x に足す遅延を持ち、2 回転で内側の節を動かす前にこれを配ります。足し算は 2 つの WBT の併合 (`unite`) です。

今の Library の PiecewiseLinearConvex から、永続 (`persistent`) とクラス static のノードプールを外したものです。ノードはインスタンスごとの配列に置き、0 番を番兵にするので、`reset` や `rebuild` は要りません。配列は `realloc` で伸ばします。`realloc` は大きい塊なら写さずにその場で伸ばせる (Linux は mremap、macOS も同じ) ので、計測区間の中で節が増えても、伸ばすたびに全部を写す代金がかかりません。`realloc` で先頭が動くので、ノードは添字でだけ触り、呼び出しをまたいで参照を持ち越しません。操作の範囲は、procon-judge の 33 問の提出が使うものに合わせています。

要らなくなった折れ点のノードは使い回すので、記憶は、それまでに同時に持った折れ点の数の最大に比例します。折れ点が数個の関数に何百万回操作を続けても増えません。64 KB 以上の配列は、関数を捨てたあとも 4 個まで取っておき、次に作る関数で使います。二分探索のたびに関数を写すような使い方で、OS から領域を取り直す時間を省くためです。

折れ点を 1 つ足す操作は、根からその折れ点までの道だけを書き換えます。木を割って継ぎ直していた前の作りと、procon-judge の x64-gcc の最大で比べると、yuki-2627 が 851 ms から 504 ms、aoj-0661 が 6.9 ms から 3.8 ms になりました (Xeon 6975P-C)。今の Library の提出は、yuki-2627 で 818 ms です。

書き比べの記録は、algo-notes の notes/dp-optimization.md にあります。直並列の最小費用流が流量を分けるのに使う x での両側の傾き (slope_range) と、傾きを指定した argmin (argmin_at) を、外から呼ばない内部の口として持っています。

2 本のヒープで持つ軽い版 (SlopeTrick) が別にあります。定義域の制限を重みの大きい壁で表すので使える条件がありますが、和以外の操作が軽いです。
