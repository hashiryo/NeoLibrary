---
title: 線形計画 (単体法)
documentation_of: ../../neo/algo/optimize/simplex/Simplex.hpp
---

$A x \le b$、$x \ge 0$ の下で $c^T x$ を最大化する線形計画を、単体法 (2 段階法) で解きます。$b$ に負の成分があってもよく、最適、実行不可能、非有界を区別して返します。

```cpp
enum class SimplexStatus { optimal, infeasible, unbounded };
template <class T= double> struct SimplexResult {
 SimplexStatus status;
 T value;            // optimal なら最適値、unbounded なら +∞、infeasible なら -∞
 std::vector<T> x;   // optimal なら最適解 (x >= 0、長さは c と同じ)、ほかは空
};
template <class T= double>
SimplexResult<T> simplex(const std::vector<std::vector<T>>& A, const std::vector<T>& b, const std::vector<T>& c, T eps= T(0));
```

`A` は $m$ 行 $n$ 列、`b` は長さ $m$、`c` は長さ $n$ です。`status` が `infeasible` のときは、制約を満たす $x$ がありません。`unbounded` のときは、制約を満たす $x$ があり、$c^T x$ をいくらでも大きくできます。`value` が意味を持つのは `optimal` のときだけで、あとの 2 つでは番兵の値です。

## 使い方

問題文が LP のまま書かれている形の例です。「$x_1 + 2 x_2 \le 8$、$3 x_1 + x_2 \le 9$、$x_1, x_2 \ge 0$ の下で $2 x_1 + 3 x_2$ の最大を求めよ」は、次のように呼びます。

```cpp
std::vector<std::vector<double>> A = {{1, 2}, {3, 1}};
std::vector<double> b = {8, 9};
std::vector<double> c = {2, 3};
auto r = simplex(A, b, c);
if (r.status == SimplexStatus::optimal) {
  // r.value = 13 (x1 = 2、x2 = 3)
}
```

`unbounded` と `infeasible` の例です。

```cpp
// x >= 0 で x をいくらでも大きくできる (b >= 0 なので実行可能)
auto u = simplex<double>({{-1.0, 0.0}}, {1.0}, {1.0, 0.0});
// u.status == SimplexStatus::unbounded

// x + y >= 3 と x + y <= 2 は両立しない
auto f = simplex<double>({{-1.0, -1.0}, {1.0, 1.0}}, {-3.0, 2.0}, {1.0, 1.0});
// f.status == SimplexStatus::infeasible
```

## 値の型

`T` は `double`、`long double`、`float` のどれか (浮動小数型) です。既定は `double` です。

- 整数の LP を厳密に解く道具ではありません。係数と答えが整数でも、pivot は浮動小数で計算します。整数で厳密に解くには、有理数で計算する別の実装が要ります (このヘッダにはありません)。
- `long double` は x86 では 64 bit の仮数で計算できますが、arm の多くの環境では `double` と同じ 64 bit です。精度が上がるのは x86 だけなので、`double` で足りないときの選択肢として置いています。
- `float` は記憶が半分になりますが、eps も粗くなります。

## 誤差と eps

`eps` は 0 とみなす大きさです。正の値を渡すとその値を使い、0 以下を渡すと、入力 (`A`、`b`、`c`) の絶対値の最大を scale として $\sqrt{\varepsilon} \cdot \max(1, \mathrm{scale})$ に決めます。$\varepsilon$ は値の型の機械イプシロンで、`double` で scale が 1 ならおよそ $1.5 \times 10^{-8}$ です。

- 被約費用が eps 以下なら 0 とみなして止まります。
- pivot 要素が eps 以下なら、比を取る行の候補にしません。
- 第 1 段階の人工変数の和が eps 以下なら、実行可能とみなします。

pivot を重ねると桁落ちが積もるので、機械イプシロンそのものではなく、その平方根を使います。係数の大きさが大きく違う問題では、scale が大きい側に引かれて eps が粗くなり、小さな被約費用を見落とすことがあります。そのときは eps を小さくして呼んでください。

## 巡回を避ける規則

退化した LP では、目的関数が増えない pivot が続きます。規則によっては同じ基底を回って止まらなくなります。この実装は Bland の規則を使います。

- 入る列は、正の被約費用を持つ非基底の列のうち、変数の添字がいちばん小さいものです。
- 出る行は、比が最小の行のうち、基底変数の添字がいちばん小さいものです。

厳密な算術では、Bland の規則は有限回で止まることが証明されています。浮動小数では eps で 0 とみなすため、この保証は厳密ではありません。

## 中身

2 段階法です。

1. $b_i < -\mathrm{eps}$ の行だけ、行を $-1$ 倍して人工変数を足します。それ以外の行はスラックがそのまま基底になります。
2. 第 1 段階で、人工変数の和を最小にします ($-\sum a$ を最大化します)。最適値が $-\mathrm{eps}$ より小さければ実行不可能です。
3. 値が 0 の人工変数を基底から追い出します。追い出せる列が無い行は冗長なので消します。
4. 元の目的関数の行を作り直し、第 2 段階を回します。入る列が無ければ最適、比を取れる行が無ければ非有界です。

タブローは $m + 1$ 行、$n + m + (\text{人工変数の数}) + 1$ 列の密な配列です。

## 計算量

1 回の pivot は $O(N M)$ です。$N$ は列の数 ($n + m +$ 人工変数の数)、$M$ は行の数です。pivot の回数は入力と eps によって変わり、多項式時間の保証はありません。Bland の規則は、最悪の場合に指数回の pivot が要る例が知られています。ランダムな問題では、pivot の回数は行と列の数の数倍程度です。記憶は $O(N M)$ です。

## 注意

- `A` の各行の長さが $n$、`b` の長さが $m$ であることを前提にします (確かめません)。
- 最適解が複数あるとき、返す `x` はそのうちの 1 つです。
- 入力に NaN や無限大があると、結果は保証しません。
