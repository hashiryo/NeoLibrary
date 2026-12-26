---
title: 疎な形式的冪級数
documentation_of: ../../neo/base/core/poly/sparse_fps.hpp
---

0 でない項が $K$ 個の形式的冪級数について、逆元、割り算、log、exp、冪、平方根の先頭 $n$ 項を $O(nK)$ で求めます。

```cpp
namespace sparse_fps {
template <class K> std::vector<K> inv(const std::vector<K>& f, int n);
template <class K> std::vector<K> div(const std::vector<K>& f, const std::vector<K>& g, int n);
template <class K> std::vector<K> log(const std::vector<K>& f, int n);
template <class K> std::vector<K> exp(const std::vector<K>& f, int n);
template <class K> std::vector<K> pow(const std::vector<K>& f, long long k, int n);
template <class K> std::vector<K> sqrt(const std::vector<K>& f, int n);
template <class K> std::vector<K> pow_mul_pow(const std::vector<K>& f, long long k, const std::vector<K>& g, long long l, int n);
template <class K> std::vector<K> pow_of_div(const std::vector<K>& f, const std::vector<K>& g, long long k, int n);
template <class K> std::vector<K> exp_of_div(const std::vector<K>& f, const std::vector<K>& g, int n);
// 0 でない項の列 (次数の昇順) で受ける版
template <class K> std::vector<K> inv(const std::vector<std::pair<int, K>>& f, int n);
template <class K> std::vector<K> div(const std::vector<K>& f, const std::vector<std::pair<int, K>>& g, int n);
template <class K> std::vector<K> log(const std::vector<std::pair<int, K>>& f, int n);
template <class K> std::vector<K> exp(const std::vector<std::pair<int, K>>& f, int n);
template <class K> std::vector<K> pow(const std::vector<std::pair<int, K>>& f, long long k, int n);
template <class K> std::vector<K> sqrt(const std::vector<std::pair<int, K>>& f, int n);
template <class K> std::vector<K> pow_mul_pow(const std::vector<std::pair<int, K>>& f, long long k, const std::vector<std::pair<int, K>>& g, long long l, int n);
template <class K> std::vector<K> pow_of_div(const std::vector<std::pair<int, K>>& f, const std::vector<std::pair<int, K>>& g, long long k, int n);
template <class K> std::vector<K> exp_of_div(const std::vector<std::pair<int, K>>& f, const std::vector<std::pair<int, K>>& g, int n);
}
```

冪級数は密な `vector` でも、0 でない項の列 `std::vector<std::pair<int, K>>` でも受けられ、長さ $n$ の `vector` で答えを返します。どれも今の Library の `sfps` の関数に合わせた名前です。ただし今の Library は最後の添字 $N$ を受けて長さ $N + 1$ を返すのに対し、こちらは長さ $n$ を受けます。名前空間も、同じ翻訳単位で今の Library とぶつからないように `sparse_fps` にしました。

項の列で受ける版は、長さ $n$ の密な `vector` を作らず、項を 1 つずつ読みます。疎な入力では、密な `vector` の確保と、そこから 0 でない項を拾い直す $n$ 回の走査が丸ごと省けます。項の列は次の前提で読みます。

- 次数は 0 以上の昇順で、同じ次数の項は 1 つまでです。
- 値が 0 の項は無視するので、含んでもかまいません。
- $n$ 以上の次数の項は無視します。密な `vector` で受ける版が長さ $n$ の `vector` しか読まないのと同じ扱いです。
- $n \ge 0$ を前提にします。

`div` だけは、割られる側の `f` を密な `vector` で受けます。`f` は密でよく、疎なのは割る側の `g` だけという形だからです。

- `inv(f, n)` は $1/f$ で、$f(0) \ne 0$ を求めます。
- `div(f, g, n)` は $f/g$ を返します。$f$ は密でかまわず、$g$ が疎で $g(0) \ne 0$ であることを求めます。
- `log(f, n)` には $f(0) = 1$ の $f$ を、`exp(f, n)` には $f(0) = 0$ の $f$ を渡します。
- `pow(f, k, n)` は $f^k$ で、$0^0 = 1$ とします。$k$ が負なら、$f(0) \ne 0$ を求めます。
- `sqrt(f, n)` は $g^2 = f$ となる $g$ を 1 つ返し、無ければ空を返します。`K` は `ZMod` だけです。
- `pow_mul_pow(f, k, g, l, n)` は $f^k g^l$ を返します。
- `pow_of_div(f, g, k, n)` は $(f/g)^k$ を返します。
- `exp_of_div(f, g, n)` は $\exp(f/g)$ を返します。$g$ の最も低い次数より、$f$ の最も低い次数が大きいことを求めます。

`K` は体です。`log`、`exp`、冪、平方根、`exp_of_div` は $1/i$ ($i < n$) を使うので、`ZMod` なら法は $n$ より大きい素数であることが要ります。

## 中身

逆元と割り算は $h_i = f_i/g_0 - \sum_k (g_k/g_0) h_{i-k}$ を前から回します。log は $h_i = i (\log f)_i$ が $h_i = i f_i - \sum_{k \ge 1} f_k h_{i-k}$ を満たすので、$h$ を求めてから $1/i$ を掛けます。exp は $i g_i = \sum_k k f_k g_{i-k}$ です。冪、冪どうしの積、$\exp(f/g)$ は、どれも多項式 $w$ ($w(0) = 1$) と $z$ を使って $w F' = z F$、$F(0) = 1$ と書けます。$w$ の $e$ 次の係数を $c_e$、$z$ の $e - 1$ 次の係数を $z_{e-1}$ とすると、$F_i = (\sum_e (z_{e-1} + e c_e) F_{i-e})/i - \sum_e c_e F_{i-e}$ を前から回せます。

- $f^k$ は、$f = a x^d u$ ($u(0) = 1$) と分けて、$w = u$、$z = k u'$ とします。$u^k$ の係数は $k$ の多項式なので、`ZMod` なら $k$ の代わりに $k \bmod M$ を使えます。平方根は $k = 1/2$ としたものです。
- $f^k g^l$ は、$f$ と $g$ を同じように分けてから、$w = f g$、$z = k f' g + l f g'$ とします。
- $\exp(f/g)$ は、$w = g^2$、$z = f' g - f g'$ とします。

$f^k g^l$ と $\exp(f/g)$ は、$w$ と $z$ を展開すると項が増えます。$1 + x + x^2$ と $1 - x$ のように次数の近い項どうしなら、同じ次数にまとまるのであまり増えません。展開した項の数が $f$ と $g$ の項の数の和を大きく超えるときは、展開しない 2 段の漸化式 (今の Library と同じ式) に替えます。

`ZMod` は値を $M$ 未満の u32 で持ち、項の積を u64 に 15 個までためてから剰余を取ります ($15 M^2 < 2^{64}$)。$i$ が項の次数を越えるたびに使う項が 1 つ増えるので、区間ごとに項の数をテンプレートの引数にします。16 項以上は、実行時の数のループで 14 個か 15 個ごとに剰余を取ります。いちばん次数の低い項の次数が 1 のときは、そこが前の値を待つ鎖になります。前の値はレジスタに持ち、その掛け算は Shoup の方法か 1 回の Barrett にします。前の値は $2M$ か $4M$ 未満のまま次に渡し、$M$ 未満に落とす引き算を鎖から外します。和は次数の差の大きい項から足します。2 つ前や 3 つ前の値を使う項を最後に足すと、そこを通る鎖も短くなるためです。$1/i$ の表は 8 本の鎖でまとめて求めます。$i \equiv b \pmod 8$ の数の累積積をレーン $b$ が受け持ち、AVX2 の Montgomery の積で前向きに置いてから、レーンごとの総積の逆元から後ろ向きに戻します。答えは返す `vector` の置き場に直接書き、$1/i$ の表は Linux では huge page に置きます。

書き比べの問題は procon-judge の yosupo の inv/exp/log/pow/sqrt-of-formal-power-series-sparse ($n \le 10^6$、$K \le 10$) です。そこで書き比べた sp1 を、法を定数にしない形で写しました。密な `vector` で受ける版は提出 `lib-neo.hpp` が、項の列で受ける版は提出 `lib-neo-terms.hpp` が使っています。x64-gcc (run 49781918918、Xeon 6975P-C) の最大は次のとおりです。

| 問題 | 項の列の口 | 密な口 | 写し元の sp1 | 今の Library |
| --- | ---: | ---: | ---: | ---: |
| inv | 8.1 ms | 10.7 ms | 5.5 ms | 29.1 ms |
| exp | 20.0 ms | 22.7 ms | 9.6 ms | 64.6 ms |
| log | 12.5 ms | 15.9 ms | 9.3 ms | 37.2 ms |
| pow | 15.8 ms | 20.0 ms | 18.9 ms | 58.3 ms |
| sqrt | 16.4 ms | 18.2 ms | 21.6 ms | 74.3 ms |

密な口の提出は、入力の項から長さ $n$ の `vector<ZMod>` を作り、答えを u32 の列に直してハーネスへ返します。項の列の口は、この詰め直しと、0 でない項の拾い直しを省きます。sp1 は長さ $n$ の u32 の列を 1 本だけ使います。密な口と sp1 の差の大半は、この 4 MB の配列 2〜3 本ぶんです (CI のランナーで 4 KB のページに初めて触る手間が 1 本 2 ms ほど)。項の列の口にしても、答えを u32 の列に写す分は残ります。
