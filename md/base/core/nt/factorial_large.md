---
title: 大きい n の階乗 (素数 mod)
documentation_of: ../../neo/base/core/nt/factorial_large.hpp
---

素数 $p$ を法とする $n!$ を、$n$ が大きくても求められます。$0 \le n < p$ の範囲で使います。

```cpp
template <class Z, class Conv = convolve_internal::Auto> class FactorialLarge {
 public:
  explicit FactorialLarge(int log_block = 15);  // B = 2^log_block
  unsigned block_size() const;                   // B
  Z block_factorial(unsigned k) const;           // (k B)!。0 <= k <= p / B
  Z fact(unsigned n) const;
};
```

`Z` は `ZMod` で、法 $p$ は素数です。$B = 2^{\text{log\_block}}$ とすると、$2B < p$ が条件です。畳み込みの核は使う側で include します (`neo/base/core/convolve/ntt.hpp` など)。[Factorial](factorial.md) は $n!$ までの表を $O(n)$ で作り、すべての問いを $O(1)$ で返しますが、$n$ が $p$ の半分ほどもあると表を作れません。`FactorialLarge` は $B$ ごとの階乗 $(kB)!$ だけを表に持ち、端数は 1 問ごとに $B/2$ 回以下の掛け算で作ります。

前計算は $O(B \log B + (p/B) \log p)$ ほどで、表は $p / B + 1$ 項です。1 つの問いは $O(B)$ で、$B/2$ 回以下の掛け算と、割り算を使うときの逆元 1 回です。

問いが少ないときは `log_block = 15`、問いが 10 万本あるときは `log_block = 11` にすると、前計算と問いの掛け算の合計が小さくなります。`block_factorial(k)` は `(k B)!` をそのまま返すので、問いが多いときは、この表と [poly_product](../poly/poly_product.md) や [multipoint_eval](../poly/multipoint.md) を組み合わせて、1 問の掛け算を減らす形にも書けます。procon-judge の yosupo-factorial ($T \le 5$) と yosupo-many-factorials ($T \le 10^5$) で、このクラスを使う提出を比べています。

## 中身

$B = 2^{\text{log\_block}}$ ごとに区切り、$(kB)!$ を表に持ちます。表は次のように作ります。

1. $(jB + 1)(jB + 2) \cdots (jB + B)$ を $j$ の次数 $B - 1$ の多項式とみなし、$j = 0, \ldots, B - 1$ の値から倍々に延ばします。各段では `sample_points_shift` で、次数 $2^i - 1$ の値から $j = 0, \ldots, 2^{i+1} - 1$ の値を求めます。
2. 表が $B$ 項より長いときは、残りを `sample_points_shift` 1 回で作ります。
3. $(jB + 1) \cdots (jB + B)$ の値を前置積で積み、$(kB)!$ の列にします。

問い $n = kB + r$ は、$r \le B/2$ なら $(kB)! \times (n - r + 1) \cdots n$ で作ります。$r > B/2$ なら $((k + 1)B)!$ から $n + 1, \ldots, (k + 1)B$ の積を割ります。最後の区画で $(k + 1)B > p$ となるときは割れないので、Wilson の定理 $(p - 1)! = -1$ から $n + 1, \ldots, p - 1$ の積を割ります。
