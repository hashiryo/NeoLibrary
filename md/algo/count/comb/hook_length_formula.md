---
title: フック長の公式 (標準ヤング盤の個数)
documentation_of: ../../neo/algo/count/comb/hook_length_formula.hpp
---

ヤング図形 $\lambda$ の標準ヤング盤の個数 $f^\lambda$ を、フック長の公式で求めます。$\lambda$ は行の長さの列で渡します。

```cpp
template <class Z> Z hook_length_formula(const std::vector<int>& rows);
template <class Z> Z hook_length_formula(const std::vector<int>& rows, Factorial<Z>& f);  // f の表を持ち回す
```

$Z$ は [ZMod](../../../base/core/algebra/ZMod.md) などの体です。`rows` は広義単調減少 (先頭が 1 行目の長さ) で、長さ $0$ の行は無視してかまいません。空の図形は $1$ を返します。

$$f^\lambda = \frac{(\sum_i \text{rows}[i])!}{\prod_{(i, j) \in \lambda} h(i, j)}$$

$$h(i, j) = \text{rows}[i] - j + \text{col}[j] - i - 1$$

$\text{col}[j]$ は長さが $j$ より大きい行の数です。フック長も階乗も $\sum \text{rows}$ 以下です。したがって $\sum \text{rows} < Z$ の法のときに使います。法が素数でないときは使えません。フック長が法と互いに素でないと `inv` で止まります。

$O(\sum \text{rows} + \text{行数})$ の時間と $O(\text{最長の行})$ の記憶 (ほかに [Factorial](../../../base/core/nt/factorial.md) の表) です。

```cpp
using Z= ZMod<998244353>;
Z f= hook_length_formula<Z>({3, 2, 1});  // 16
```

## 中身

列の数 $\text{col}[j]$ を、行の長さの分だけ足して作ります。次にすべての cell のフック長を掛け、1 回の `inv` で割ってから $\sum \text{rows}!$ を掛けます。cell ごとに逆元を取る形より、逆元の回数が cell の数から 1 回になります。

階乗は [Factorial](../../../base/core/nt/factorial.md) で作ります。`rows` だけを渡す形は、呼び出しごとに $\sum \text{rows}$ までの表を組み直します。たくさんの形を続けて処理するときは、その分が呼び出しごとに乗ります。表を持ち回すには、`Factorial` を渡す多重定義を使います。`f.fact(n)` が `ensure` で必要な分だけ表を延ばすので、先に $\max \sum \text{rows}$ まで延ばしておけば、以降の呼び出しでは表を作りません。2 つの多重定義は同じ手順で、階乗の取り方だけが違います。

procon-judge の self-comb-hook-length-formula (形の列をまとめて測る) で、手書きの表と書き比べます。
