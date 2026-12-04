---
title: q 二項係数 (素数の法)
documentation_of: ../../neo/algo/compute/nt/q_binomial.hpp
---

q 二項係数 $\binom{n}{k}_q$ を素数 $m$ で割ったあまりを求めます。$q$ と $m$ を固定して前計算し、1 問 $O(1)$ で答えます。

```cpp
template <class Z> class QBinomial {
 explicit QBinomial(int max_n, Z q);  // Z = ZMod<m>。0 <= q < m、0 <= n <= max_n < m
 Z operator()(int n, int k);          // C(n, k)_q。k > n は 0
};
```

$\binom{n}{k}_q = \prod_{i=1}^{k} \frac{q^{n-k+i} - 1}{q^i - 1}$ で、$k > n$ なら 0 です。$q^i - 1 = 0$ になる $i$ があると割れないので、$q$ の位数 $d$ ($q^d = 1$ となる最小の $d$) を $\mathit{max\_n}$ まで探し、見つかれば q-Lucas の定理

$$\binom{n}{k}_q = \binom{\lfloor n/d \rfloor}{\lfloor k/d \rfloor} \cdot \binom{n \bmod d}{k \bmod d}_q \pmod m$$

で大きいほうを普通の二項係数に折ります。q-Lucas の定理は $q$ が原始 $d$ 乗根のときだけ成り立ちますが、$d$ を位数に取ればその条件は満たされます。小さいほうは $d$ までの $(q^i - 1)$ の積とその逆元の表で引きます。$d$ が $\mathit{max\_n}$ より大きければ、割る因子がどれも 0 にならないので、その表でそのまま引けます。$q = 1$ は普通の二項係数、$q = 0$ は $\binom{n}{k}_0 = 1$ ($0 \le k \le n$) です。

前計算は $O(\mathit{max\_n} + \log m)$ で、$q^i$ と $q^i - 1$ の積の表、その逆元の表 ($d$ まで)、$d$ で折ったあとの普通の階乗の表を持ちます。記憶は $O(\mathit{max\_n})$ です。`Factorial` と同じく、$q^i - 1$ の積は $Z$ の逆元で割るので、$Z$ の法は素数である必要があります。

procon-judge の yosupo-q-binomial-coefficient-prime-mod ($T \le 10^6$、$n < \min(m, 10^7)$、$m$ は素数で $q$ と $m$ は全ケースで固定) の提出が使っています。
