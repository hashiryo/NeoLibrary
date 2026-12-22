---
title: 1/i の表
documentation_of: ../../neo/base/core/nt/inverse_table.hpp
---

$1/i$ ($1 \le i < n$) をまとめて求めます。

```cpp
template <class K> std::vector<K> inverse_table(int n);
```

`inverse_table<K>(n)` は長さ $n$ の配列を返し、`iv[i]` が $1/i$、`iv[0]` が 0 です。`K` は体で、1 から $n - 1$ までが逆元を持つことが要ります (`ZMod` なら法は $n$ 以上の素数)。

逆元を 1 つずつ取ると 1 個に数十 ns かかり、$n = 5 \times 10^5$ で 20 ms を超えます。表は掛け算だけで作り、手元の Apple M2 Max で 2 ms ほどです。前からの積を並べ、全体の積の逆元 1 つから後ろ向きに戻します。1 本の列で回すと前の積の計算を待つので、$i \bmod 8$ ごとの 8 本の列に分けて並行に進めます。

階乗も要るときは [Factorial](factorial.md) を使います。
