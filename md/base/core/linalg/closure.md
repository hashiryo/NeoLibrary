---
title: 半環の閉包
documentation_of: ../../neo/base/core/linalg/closure.hpp
---

半環 ([MinPlus](../algebra/semiring.md)、MaxPlus など) の正方行列の閉包 $A^* = I \oplus A \oplus A^2 \oplus \cdots$ を、その場で求めます。$A[i][j]$ を辺 $i \to j$ の重みとみると、$A^k[i][j]$ は長さ $k$ の歩道の重みの和で、$A^*$ は長さを問わないすべての歩道の和です。MinPlus なら全点対の最短路、bool (OrAnd) なら到達、MaxMin ならボトルネックになります。

```cpp
template <class M> void closure(int n, typename M::T* a, std::size_t stride);
template <class M> void closure_with_cycle(int n, typename M::T* a, std::size_t stride);
```

`a` は $n \times n$ の正方行列を行優先で並べたもので、行の間隔は `stride` (stride >= n) です。$n \times n$ の外 (stride > n の詰め物) は読み書きしません。どちらも最初に対角へ 1 を足して ($a[i][i] \oplus= 1$)、$A^*$ が $I$ を含むようにします。入力の値は $M$ の範囲にあるようにしてください (MinPlus なら $-\mathrm{INF}$ 以上 INF 以下)。

半環であるだけでは閉包は成り立ちません。閉路のあるグラフで歩道を数えると無限になり、min-plus に負の閉路があると $-\infty$ になります。成り立つのは、閉路が無いとき、どの閉路の重み $c$ でも $1 \oplus c = 1$ のとき (閉路を回っても得にならない)、半環にスカラーの star $c^* = 1 \oplus c \oplus c^2 \oplus \cdots$ があるときなどです。最初の 2 つの条件は `closure` が受け、3 つ目は `closure_with_cycle` が受けます。

## closure (条件 2)

どの閉路でも $1 \oplus c = 1$ の半環で使います。閉路を含む歩道は閉路を抜いた歩道に吸収されるので、単純な道だけ見ればよく、Floyd–Warshall で求まります。負の辺があっても負の閉路が無い min-plus はこの条件に入ります。

Floyd–Warshall は、$k$ ごとに $a[i][j] \oplus= a[i][k] \otimes a[k][j]$ を回します。$i = k$ の行は条件から $(1 \oplus a[k][k]) \otimes a[k][j] = a[k][j]$ なので飛ばします。内側の $j$ のループは 2 行ずつ進め、$a[k][*]$ の読みを 2 行で分け合います (1 要素あたりの読みが 2 回から 1.5 回になります)。

## closure_with_cycle (条件 3)

スカラーの star を持つ半環だけで使えます (`M::star` を持たない半環では組めません)。MinPlus と MaxPlus が `star` を持ちます。

1. 入力の「辺がある」(値が `zero()` でない) 関係から、到達の bit 行列を求めます。
2. 条件 2 と同じ Floyd–Warshall を、行 $k$ 自身にも $k$ を掛けながら回します。閉路を回ると $1$ より良くなる頂点 (MinPlus なら負の閉路) は、対角の star が $1$ でなくなります。対角の値は歩道の重みなので、真の閉包より小さくなることはありません。
3. $i$ から届く発散した頂点 $k$ から $j$ に届く対 $(i, j)$ を、$k$ の star の値にします。印を通る歩道は閉路を何度でも回れるので、その対の閉包は star の値になります。印の付かない対は、閉じた歩道を回らないので、2. の値がそのまま閉包になります。

印の値は半環の `star` が決めます。MinPlus は $c \ge 0$ で $0$、$c < 0$ で $-\mathrm{INF}$ ($= -\texttt{MinPlus::INF}$)、MaxPlus は $c \le 0$ で $0$、$c > 0$ で INF です。印は足し算に使わず、印を付ける対を全部求めてから一括で置くので、印と値が混ざることはありません。

`zero()` を「辺が無い」に使うので、入力の `zero()` の意味に注意してください。MinPlus の `zero()` は INF ですが、問題のハーネスが 10^9 のような別の値を「辺が無い」に使っていると、到達を誤ります。入力に印 ($-\mathrm{INF}$ など) を含めないでください。

## 計算量と速い道

どちらも $O(n^3)$ です。`closure_with_cycle` は到達の bit 行列に $O(n^3 / 64)$ の語の演算を足します。

$M$ が行列の積の速い道 (`fast_mul` と `fast_one_sided`) を持ち (MinPlus と MaxPlus)、行列の値がすべて 0 以上 INF 以下 (MaxPlus は $-\mathrm{INF}$ 以上 0 以下) のときは、和を INF の比べのない $x + y$ にして min (max) で足します。この形は vpaddd と vpminsd (vpmaxsd) にベクトル化されます。負の値があるときは、INF に負の値を足すと INF を下回るので、厳密な積の道にして vpaddd、vpmaxsd、vpcmpgtd、vblendvps にします。どちらも GCC と clang の自動のベクトル化に乗ります。

行の更新は `noinline` の関数に分け、2 つの行が重ならないことを `__restrict` で伝えています。clang は always_inline の関数を展開すると `__restrict` を落とし、同じ行列の行どうしでは実行時の重なりの判定でスカラーの道に落ちます。手元の arm では 4.5 倍の差がありました。

## 使い方

```cpp
#include "neo/base/core/linalg/closure.hpp"
// MinPlus<int> の 3 × 3 (辺なしは MinPlus<int>::zero() = INF)。
int a[9] = {0, 5, MinPlus<int>::INF, MinPlus<int>::INF, 0, 2, MinPlus<int>::INF, MinPlus<int>::INF, 0};
closure<MinPlus<int>>(3, a, 3);
// 負の閉路に印を付ける道 (MinPlus の印は −INF)。
int b[9] = {0, -1, MinPlus<int>::INF, MinPlus<int>::INF, 0, MinPlus<int>::INF, MinPlus<int>::INF, MinPlus<int>::INF, 0};
closure_with_cycle<MinPlus<int>>(3, b, 3);
```

`Matrix` を受ける包み (`closure(A)`、`closure_with_cycle(A)`) は [matrix_closure](matrix_closure.md) にあります。bool の到達は [BitMatrix](BitMatrix.md) の `transitive_closure()` です。
