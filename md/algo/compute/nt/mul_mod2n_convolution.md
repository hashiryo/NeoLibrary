---
title: Z/2^n Z の乗法モノイドの上の畳み込み
documentation_of: ../../neo/algo/compute/nt/mul_mod2n_convolution.hpp
---

$$c_k = \sum_{i j \equiv k \pmod{2^n}} a_i b_j \qquad (0 \le k < 2^n)$$

を求めます。添字の積は $2^n$ の剰余で取ります。

```cpp
template <class K> std::vector<K> mul_mod2n_convolution(int n, const std::vector<K>& a, const std::vector<K>& b);
```

`a`, `b` は長さ $2^n$ の配列です。$K$ は `ZMod` (法は定数でも実行時でもよい) で、法は素数、$2^{n-2}$ が法 $-\ 1$ を割ることが要ります ($n \le 2$ では要りません)。時間は $O(n 2^n)$、領域は $O(2^n)$ です。

## 中身

添字 $i$ を $2^s u$ ($u$ は奇数) の段 $s$ に分けます。

- 奇数の側は mod $2^{n-s}$ で $\pm u$ ($u \equiv 1 \bmod 4$) に折れて、$u = 5^k$ が位数 $2^{n-s-2}$ の巡回群になります。段 $s$ は (符号, 5 の離散対数) の 2 次元の配列になり、段どうしの積はこの 2 次元の巡回群の上の畳み込みになります。
- 段 $i_1$ と $i_2$ の積は段 $\min(n, i_1 + i_2)$ に落ちます。段 $i_1$ の変換の先頭 $2^{n-2-i}$ 語は「mod $2^{n-i}$ に折った入力の変換」になっているので (DIF のビット反転の並び)、変換は段ごとに 1 回で済みます。
- 段 $s \le n-2$ の変換の長さは $2^{n-2-s}$、段 $n-1$ ($2^{n-1}$) と段 $n$ ($0$) は長さ 1 で、変換しません。

変換の根は法 $p$ の原始根から作ります (`primitive_root.hpp`。$2^{n-2} \mid p - 1$ が要ります)。
