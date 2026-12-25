---
title: 商の列挙と floor(N/i) の配列
documentation_of: ../../neo/base/core/nt/quotient.hpp
---

$\lfloor N/i \rfloor$ が同じになる $i$ の区間を列挙する関数と、その区間を 1 つずつ関数に渡す関数、相異なる $\lfloor N/i \rfloor$ の値だけを 1 つずつ関数に渡す関数、$F(n) = \sum_{i=1}^n f(i)$ を $n \in S = \{\lfloor N/x \rfloor \mid 1 \le x \le N\}$ の所だけ持つ配列です。

```cpp
std::vector<std::tuple<unsigned long long, unsigned long long, unsigned long long>>
enumerate_quotients(unsigned long long N);
// (q, l, r): i in (l, r] のとき floor(N/i) = q

std::vector<std::tuple<unsigned long long, unsigned long long, unsigned long long, unsigned long long>>
enumerate_quotients(unsigned long long X, unsigned long long Y);
// (qx, qy, l, r): d in (l, r] のとき floor(X/d) = qx、floor(Y/d) = qy

template <class F> void for_each_quotient(unsigned long long N, F f);
// f(q, l, r) を q の昇順で呼ぶ

template <class F> void for_each_quotient(unsigned long long X, unsigned long long Y, F f);
// f(qx, qy, l, r) を q の昇順 (d の降順) で呼ぶ

template <class F> void for_each_quotient_value(unsigned long long N, F f);
// f(q) を q の昇順で呼ぶ (相異なる商の値だけ。区間の端は渡さない)

template <class F> void for_each_quotient_value(unsigned long long N, unsigned long long first, unsigned long long last, F f);
// 昇順の添字 [first, last) の商の値だけを f に渡す

template <class T> struct CumSumQuotient {
 explicit CumSumQuotient(unsigned long long N);
 T& operator[](unsigned long long n);  // n in S
 T operator()(unsigned long long n) const;
 void add(unsigned long long i, T v);  // f(i) <- f(i) + v
 T sum(unsigned long long n) const;    // F(n)
 T sum() const;                        // F(N)
 // +=、-=、単項 -、スカラー倍、2 つの + と -
};
```

`for_each_quotient` は、`enumerate_quotients` が返すのと同じ区間を同じ順で、vector に積まずに $f$ へ 1 つずつ渡します。1 つの $N$ の版は `f(q, l, r)`、2 つの $N$ の版は `f(qx, qy, l, r)` を呼びます。$f$ の戻り値は見ません (途中で止める口はありません)。問いごとに何度も区間を回す問題では、1 回の呼び出しごとの 2√N 個の tuple の確保がなくなる分だけ速くなります (手元の試しでは、$N = 10^7$ の 2000 問で vector が 156 ms、区間を 1 つずつ渡す形が 124 ms)。また、$2^{53}$ 以上では区間の数が $2\sqrt N$ 個 ($2^{53}$ で 1.9 億個、24 byte の tuple で 4.5 GB) になり vector に載らないので、その範囲を扱うときはこちらを使います。区切り方と割り算の道は `enumerate_quotients` と同じです。

`for_each_quotient_value` は、相異なる商の値だけを $q$ の昇順で $f$ へ 1 つずつ渡します。区間の端は渡しません。値は $1$ から $\lfloor\sqrt N\rfloor$ までと、$\lfloor N/d\rfloor$ ($1 \le d \le \lfloor N/(\lfloor\sqrt N\rfloor + 1)\rfloor$) からなります。添字の数は $\mathrm{size}() = \lfloor\sqrt N\rfloor + \lfloor N/(\lfloor\sqrt N\rfloor + 1)\rfloor$ で、添字 $r$ の値は、$r < \lfloor\sqrt N\rfloor$ なら $r + 1$、そうでなければ $\lfloor N / (\mathrm{size}() - r) \rfloor$ です。小さい方の値は割り算をせずに $1$ から順に渡し、大きい方は $d$ を下げながら 1 回ずつ割り算をして渡します。$N < 2^{53}$ の割り算は double で取り、32 個まとめて $f$ を呼びます。$2^{53}$ 以上では整数の割り算で取ります。$N$ は $2^{64} - 1$ まで受けます。2 つ目の形 (`first` と `last` を渡す版) は、添字 `first` から `last` の手前までの分だけを同じ順で渡します。$last$ は $\mathrm{size}()$ 以下にします。$N = 0$ では何も渡しません。区間の端が要らないときは、`for_each_quotient` の半分ほどの割り算で済み、値を入れる配列も作らずに済みます。

`enumerate_quotients(N)` は区間を $q$ の昇順で返します。$N = 10$ なら `(1, 5, 10)`、`(2, 3, 5)`、`(3, 2, 3)`、`(5, 1, 2)`、`(10, 0, 1)` の 5 つです。区間の数は $\lfloor 2\sqrt{N} \rfloor$ ほどで、計算量は $O(\sqrt{N})$ です。$1 \le N < 2^{63}$ を受け、$0$ では空を返します。$N = 2^{63}$ では区間の数が $2^{32}$ を超えてメモリが足りないので、vector を返すこの形では小さい $N$ で使います。

`enumerate_quotients(X, Y)` は $\lfloor X/d \rfloor$ と $\lfloor Y/d \rfloor$ がどちらも変わらない $d$ の区間を返します。tuple は $(\lfloor X/d \rfloor, \lfloor Y/d \rfloor, l, r)$ です。$d \in (l, r]$ が $1$ から $\min(X, Y)$ までを隙間なく覆います。$X = 0$ か $Y = 0$ では空です。区間の数は $O(\sqrt X + \sqrt Y)$ です。こちらは $q$ の昇順 ($d$ の降順) で返します。1 つの $N$ の版と向きがそろっているので、2 つの版を同じループの形で使えます。

1 つの $N$ の版は、区間 1 つあたり割り算 1 回で区切ります。小さい $q$ の側は $q$ を 1 から上げて $\lfloor N/q \rfloor$ で区切り、残りの 1 個ずつの区間は $l$ を $\lfloor\sqrt N\rfloor$ から下げて $\lfloor N/l \rfloor$ で区切ります。$N < 2^{53}$ では、割り算を double で取ります。丸めの誤差が $1/(q+1)$ より小さいので floor は正しく出ます。$2^{53} \le N < 2^{63}$ では、同じ区切りを整数の割り算で取ります ($N < 2^{53}$ の速さを落とさないため、道を分けています)。2 つの $N$ の版も同じで、$d$ が大きい側は、両方の商が変わらない区間の下端を、$X$ と $Y$ がどちらも $2^{53}$ 未満なら double、そうでなければ整数の割り算で出します。$d \le \lfloor\sqrt{\min(X, Y)}\rfloor$ の側は、どちらの商も毎回変わるので 1 個ずつの区間になります。

前の版は $l$ を 1 から進めて $q = \lfloor N/l \rfloor$、$r = \lfloor N/q \rfloor$ で飛ばし、最後に逆順にする形で、区間 1 つあたり整数の割り算が 2 回でした。CI の同じ CPU モデルで 2 つの版を並べると、x64-gcc (Intel Xeon 6975P-C) の合計が 525 ms に対し前の版が 691 ms、x64-clang が 515 対 681 ms、arm (Neoverse-N2) が 735 対 841 ms (gcc)、735 対 829 ms (clang) です。手元の M2 Max は回ごとのぶれが大きく (合計が 2100 ms から 2700 ms の幅)、CI の値で比べています。前の版は procon-judge の `_shared/nt/quotient_two_div.hpp` と `lib-neo-two-div.cpp` に残しています。

前の版には return のコピーの不具合もありました。`return std::reverse(ret.begin(), ret.end()), ret;` は return の式が id-expression でないので暗黙の move が効かず、$N = 10^{12}$ で 48 MB を余計に確保していました (CI の x64 で 95 MB、今の Library は 52 MB)。今の形は逆順にしないので、この書き方自体がありません。

`CumSumQuotient` は $n \le K = \lfloor\sqrt N\rfloor$ を `X[n]`、$n > K$ を `X[K + N/n]` に置きます。`add(i, v)` は $F(n)$ を $n \ge i$ の所へ足します。今の Library の `add` は $i > K + N/i$ のときに何もしないため、$i$ が $N/j$ の形の大きい値だと $F(N)$ が変わらない不具合がありました。ここでは `X[K + j]` ($j \le N/i$) と `X[i..K]` の両方を足す形にして、どの $i$ でも正しく動きます。`sum()` も $N = 1$ で `X[K + 1]` が $F(N)$ と違う位置になるので、$N$ の位置を引きます。

$N = 10^{12}$ で 1999999 個の区間が出ます。`add` は $O(\sqrt N)$、$n$ を引くのは $O(1)$、2 つの配列の加減算は $O(\sqrt N)$ です。

procon-judge の `yosupo-enumerate-quotients` ($N = 10^{12}$) の手元の Apple M2 Max で、新しい実装は最大 275 ms から 348 ms、今の Library は 368 ms でした (回によるぶれ)。`CumSumQuotient` は `self-nt-cum-sum-quotient` で、$N \le 200$ の素朴な累積和と、2 つの配列の加減算を突き合わせています。
