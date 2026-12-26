---
title: k 乗根 mod p
documentation_of: ../../neo/algo/compute/nt/kth_root_mod.hpp
---

素数 $p$ を法として、$X^k \equiv y$ となる $X$ を 1 つ求めます。

```cpp
long long kth_root_mod(unsigned long long k, unsigned long long y, unsigned long long p);
```

$0 \le X < p$ の $X$ を 1 つ返し、無ければ -1 を返します。$0^0 = 1$ とします。$2 \le p < 2^{63}$ の素数 `p` を受け、範囲の外は assert で止めます。$p$ が素数であることは確かめません。`y` は $p$ 以上でもかまいません ($p$ で割った余りに直します)。

$k = 2$ なら [sqrt_mod](../../../base/core/nt/sqrt_mod.md) を使ってください。手元で測ると、$p = 998244353$ で 6〜7 倍、$10^9 + 7$ や $2^{62}$ に近い素数で 2〜2.5 倍速いです。

$m = p - 1$、$g = \gcd(k, m)$ とすると、解があるのは $y^{m/g} = 1$ のときです。$k = gu$ として $v = u^{-1} \bmod (m/g)$ とすると、$y^v$ の任意の $g$ 乗根が答えになります。$g$ の素因数 $r$ ごとに、群を $r$ の Sylow 部分群とそれ以外に分けて $r^e$ 乗根を取ります。Sylow 部分群の中は Pohlig-Hellman で $r$ 進の桁ごとに離散対数を求め、桁は位数 $r$ の元の離散対数を baby-step giant-step で引きます ($r \le 64$ なら表を順に見ます)。

剰余の掛け算は Montgomery で、$p < 2^{30}$ なら 32 bit、それより大きければ 64 bit の道を通ります。手間は $\log p$ 回ほどの累乗と、$r^2 \mid p - 1$ となる素因数 $r$ についての $\sqrt{r}$ 回ほどの掛け算です。$p \le 10^9$ の 5000 問は、procon-judge の yosupo-kth-root-mod の x64 の CI のランナーで 2〜5 ms ほどでした。今の Library の mod_kth_root の 2.4 倍ほどの速さです。

## 今の Library との対応

今の Library の `mod_kth_root(a, k, p)` と同じ計算です。引数の並びと型が違います。Library は k 乗根を取る数 `a` が先で `k` が次、こちらは `k` が先で `y` が次です。写すときは `mod_kth_root(a, k, p)` を `kth_root_mod(k, a, p)` に読み替えてください。

型も違います。Library は `a` と `p` を `long long` で受け、`a >= 0` と `p` の素数性を assert します。こちらは 3 つとも `unsigned long long` で、assert は `p` の範囲だけです。

`mod_kth_root` という別名は置いていません。同じ計算に引数の並びの違う 2 つの名前を置くと、移すときにどちらの順で渡すかを見落とし、止まらずに違う答えを返す呼び方になるためです。
