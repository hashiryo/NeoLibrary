---
title: 区分線形な凸関数 (2 ヒープの軽い版)
documentation_of: ../../neo/algo/optimize/slope/SlopeTrick.hpp
---

区分線形な凸関数 f を 2 本のヒープで持ちます。`PiecewiseLinearConvex` と同じ意味の操作を、折れ点を (座標, 重み) の組にして、最小を取る区間の左を最大ヒープ、右を最小ヒープに置いて行います。重み 1 の軽い版を重み付きにしたもので、折れ点の数 n に対して、和以外の操作が O(log n)、最小値と argmin が O(1) で動きます。

```cpp
template <class T = long long> class SlopeTrick {
  SlopeTrick();                          // f(x) = 0
  void add_const(D c);                   // f(x) += c
  void add_linear(T a);                  // f(x) += a x
  void add_abs(T a, T x0);               // f(x) += a|x-x0| (a >= 0)
  void add_ramp(T a, T x0);              // f(x) += max(0, a(x-x0))
  void add_max(T a, T b, T x0);          // f(x) += max(a(x-x0), b(x-x0)) (a < b)
  void add_inf(bool right, T x0);        // x < x0 (right=false) か x > x0 (right=true) で +inf
  void shift(T x0);                      // f(x) <- f(x-x0)
  void chmin_cum(bool rev = false);      // f(x) <- min_{y<=x} f(y)、rev=true で min_{x<=y}
  void chmin_slide_win(T lb, T ub);      // f(x) <- min_{lb<=y<=ub} f(x-y)
  std::optional<D> operator()(T x) const; // f(x)。定義域の外は nullopt
  std::optional<D> min() const;          // 最小値。下に有界でなければ nullopt
  std::array<T, 2> argmin() const;       // 最小を取る x の区間。端の無い側へ伸びるときは {1, 0}
  void operator+=(SlopeTrick g);         // f += g。g のヒープを移す (破壊的)
};
```

`T` は 32 bit か 64 bit の符号付き整数です。値の計算は、`T` が 32 bit なら 64 bit、64 bit なら 128 bit (`D`) で行います。各操作の意味は `PiecewiseLinearConvex` と同じです。

## 使い方

```cpp
// 列を広義単調増加にする最小の変更量: f(x) = min_{y<=x} f(y) + |x - a_i|
SlopeTrick<long long> f;
for (long long v : a) {
  f.chmin_cum();
  f.add_abs(1, v);
}
long long ans = (long long)f.min().value();
```

## 中身

f を次の形で持ちます。C は最小値の変数、`lin_` はまだ折れ点へ移していない傾きです。

```
f(x) = C + lin_ * x + sum_{p in L} w (p - x)_+ + sum_{q in R} w (x - q)_+
```

L は (座標, 重み) の最大ヒープ、R は最小ヒープで、それぞれに x へ足す遅延を 1 つ持ちます (遅延は `shift` と `chmin_slide_win` が動かします)。`lin_ = 0` のとき、L の最大を maxL、R の最小を minR として、最小を取る区間は [maxL, minR] です。

- `add_abs`、`add_ramp`、`add_max` は (x0, 重み) をヒープへ押し、maxL > minR の間だけ両方の先頭を同じ重みずつ入れ替えて C を直します。1 回の操作で入れ替わる折れ点はならし O(1) 個です。
- `add_linear(a)` は、傾き a の分だけ折れ点を反対のヒープへ移します。先頭の重みが a より大きいときは重みの途中で切り、小さいときは折れ点を 1 つずつ移します。移しきれない分は `lin_` に残します。
- `chmin_cum(false)` は R を、`true` は L を捨てます。関数が平らになる側の定義域の制限も外します。
- `chmin_slide_win(lb, ub)` は左の遅延に lb、右の遅延に ub を足し、定義域の両端も同じだけ動かします。

計算量は次のとおりです。

| 操作 | 計算量 |
| --- | --- |
| `add_const` | O(1) |
| `add_abs`、`add_ramp`、`add_max` | ならし O(log n) |
| `add_linear` | 移す折れ点の数 k に対して O(k log n)。k は、前の最小の位置と新しい最小の位置の間にある折れ点の数 |
| `add_inf` | ならし O(log n) |
| `shift`、`chmin_slide_win` | O(1) |
| `chmin_cum` | O(1) |
| `min` | O(1) |
| `argmin` | O(1)。`add_inf` を使ったときだけ、定義域の端に折れ点が全部あるかを調べるので O(n) |
| `operator()` | O(折れ点の数) |
| `operator+=` | 小さい方の折れ点を大きい方へ 1 つずつ押し込むので O(s log L) |

`add_linear` の重さは、`PiecewiseLinearConvex` が傾きを変数に足すだけなのに対する代金です。毎回 10^9 規模の傾きを足して戻す共役の形では、最小の位置が毎回 Θ(n) 個の折れ点をまたぐので、全体で O(n^2) になります。cses-2132 の共役の形 (`add_inf`、`add_linear(-a_i)`、`chmin_slide_win(-1, 1)`、`add_linear(a_i)`) は、n = 2×10^4 で 1.9 秒かかり、n = 2×10^5 は 1 分で終わりません。T が int でも long long でも同じです。同じ問題の主形式は、n = 2×10^5 で 31 ms です。傾きの大きい `add_linear` を繰り返す形には、`PiecewiseLinearConvex` を使ってください。

## 定義域の制限

`add_inf` は、定義域の端に重み `WALL = 2^(8*sizeof(T)-2)` の折れ点 (壁) を置きます。壁は定義域の外でしか値に効かないので、定義域の中では `PiecewiseLinearConvex` と同じ関数になります。壁が正しく効くのは、次の条件を満たすときです。

- 壁以外の折れ点の重みの和と、`add_linear` で壁から移った重みの和が `WALL` 未満であること。これを超えると、壁が折れ点に食われて、最小の位置が定義域の外へ出ます。int の T では `WALL` が 2^30 なので、10^9 の重みを足し続ける形はこの条件を超えやすいです。
- 重みの和 (壁を含む) が `T` の範囲に収まること。同じ座標の折れ点は先頭から取るときにまとめるので、まとめた和が `T` を超えないようにしています。
- 値 (C と、入替えの定数 w(l-r)) が `D` の範囲に収まること。

定義域が空になる `add_inf` は `assert` で止めます。定義域の外の `operator()` と `min()` は nullopt を返します。

`argmin` は、L の最大と R の最小を定義域の両端で挟んだ区間を返します。区間が定義域の端の無い側へ伸びるときは {1, 0} を返します。定義域の全体で関数が平らなときは、`PiecewiseLinearConvex` と同じく {bd0, bd1} を返します。片側にだけ定義域があるときの {bd0, bd1} は、定義域の端と、最後に平行移動で動かした既定の値です。

## PiecewiseLinearConvex との違い

- `subtract_max`、`subtract_ramp`、`subtract_abs`、`conjugate`、`inf_convolve` と、ramps のコンストラクタは持ちません。
- `add_inf` は壁で表すので、上の条件の下でだけ正しく動きます。`PiecewiseLinearConvex` は定義域を木から切り落とすので、この条件はありません。
- 定義域の全体で関数が平らで、かつ定義域が片側だけのとき、`argmin` が {1, 0} を返すか {bd0, bd1} を返すかが `PiecewiseLinearConvex` と違うことがあります。最小を取る点の集合は半直線なので、どちらの答えもその全体を表してはいません。

名前は仮です。書き比べの記録は、algo-notes の notes/dp-optimization.md にあります。
