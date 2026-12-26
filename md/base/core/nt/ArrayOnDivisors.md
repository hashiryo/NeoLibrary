---
title: 約数の上の配列
documentation_of: ../../neo/base/core/nt/ArrayOnDivisors.hpp
---

$N$ の約数で添字を引く配列です。約数を 1 つの並びに持ち、素因数ごとのゼータ変換とメビウス変換を、約数の個数 × 素因数の個数の時間で行います。

```cpp
template <class Int, class T> struct ArrayOnDivisors {
 explicit ArrayOnDivisors(Int N);                          // N を素因数分解して作る
 ArrayOnDivisors(Int N, const Factors& factors);           // 分解済みの Factors を受ける
 template <class Uint>
 ArrayOnDivisors(Int N, const Factors& factors, const std::vector<Uint>& divisors);
 T& operator[](Int d);                                     // 約数 d の値
 const T& operator[](Int d) const;
 int size() const;                                         // 約数の個数
 void divisor_zeta();  void divisor_mobius();              // 下の 4 つ
 void multiple_zeta(); void multiple_mobius();
 template <class F> void divisor_zeta(const F& add);        // 演算を渡す版
 template <class F> void divisor_mobius(const F& sub);
 template <class F> void multiple_zeta(const F& add);
 template <class F> void multiple_mobius(const F& sub);
 template <class F> void set_multiplicative(const F& f);   // f(p, e) = p^e での値
 void set_totient();
 void set_mobius();
};
```

4 つの変換は、配列の値を次のように置き換えます。

- `divisor_zeta()`: $g(n) = \sum_{m \mid n} f(m)$
- `divisor_mobius()`: $f(n) = \sum_{m \mid n} h(m)$ となる $h$ ($\sum$ の逆)
- `multiple_zeta()`: $g(n) = \sum_{n \mid m} f(m)$
- `multiple_mobius()`: $f(n) = \sum_{n \mid m} h(m)$ となる $h$

演算を渡す版は、`T` に `+=` と `-=` が無いとき用です。`add(a, b)` が `a += b`、`sub(a, b)` が `a -= b` の働きをする関数を渡すと、引数なしの版と同じ変換になります。

`set_multiplicative(f)` は、乗法的関数 $f$ の素数べきでの値 `f(p, e)` を全約数に配ります (`a[1] = 1` から始めます)。`set_totient()` は $\varphi(d)$、`set_mobius()` は $\mu(d)$ を並べます。

`a[d]` は、$d$ が $N$ の約数でなければ assert で止まります。範囲 for は `(約数, 値)` の組を、約数を素因数の積み上げの順 (1 が先頭、$N$ が最後) に回します。並びの順は `enumerate_divisors` の順と同じで、$p^e$ まで並べたあと、次の素因数について $p$ 倍、$p^2$ 倍、…を後ろに足していきます。

```cpp
// N の約数 d ごとの φ(d) を並べる
ArrayOnDivisors<long long, long long> phi(N);
phi.set_totient();

// f(d) = d として、g(d) = sum_{e | d} e (= σ(d)) を作る
ArrayOnDivisors<int, long long> f(N);
for(auto& [d, v]: f) v= d;
f.divisor_zeta();
```

## 前提と計算量

$N \ge 1$ で、$N$ は `Int` に収まる型で渡します。約数の個数は、`Int` が 4 byte なら 32767 個、8 byte なら $2^{31}$ 個まで使えます (64 bit の数でも約数は 10 万個ほどなので、実際には当たりません)。`T` は `+=` と `-=` (演算を渡す版と `set_multiplicative` では `*`) を持つ型です。

作るのは素因数分解 (`Factors`) と約数の列挙の分です。変換と `set_multiplicative`、`set_totient`、`set_mobius` は $O(\text{約数の個数} \times \text{素因数の個数})$、`a[d]` は約数をハッシュのバケットに分けて引くので平均して定数時間です。作業の配列は、約数の個数の 4〜6 倍の要素数になります (`os` が 2〜4 倍、`id` と `dat` が 1 倍ずつ)。

今の Library の `number_theory/ArrayOnDivisors.hpp` と同じ口で、素因数は neo の `Factors` から受けます。演算を渡す版の `divisor_mobius` と `multiple_zeta` は、今の Library では引数なしの版と結果が違う (回す向きが揃っていない) ので、neo では引数なしの版と同じ向きに直しています。
