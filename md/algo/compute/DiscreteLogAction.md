---
title: モノイド作用の離散対数
documentation_of: ../../neo/algo/compute/DiscreteLogAction.hpp
---

モノイド $X$ が集合 $S$ に左から作用するとき、$x^n s = t$ かつ $0 \le n < N$ を満たす最小の $n$ を返します。無ければ $-1$ を返します。$X$ に逆元があることは仮定しません。

```cpp
template <class Act, class Op, class Hash> struct DiscreteLogAction;
explicit DiscreteLogAction(Act act, Op op, Hash hash, long long lim = 1ll << 50);
long long operator()(const X& x, S s, const S& t, long long N = -1) const;
```

`act` は作用 $X \times S \to S$、`op` は $X$ の合成 $X \times X \to X$、`hash` は $S$ から整数への写像です。等しい値には等しいハッシュが返るようにしてください。違う値にはなるべく違うハッシュが返るように、値の全部の成分を混ぜて作ります。同じハッシュの値が多いと、照合のたびにその全部と比べるので、比較の回数が全体で $O(N)$ 回まで増えます。`X` と `S` は `act` の引数と戻り値の型から取るので、`Mint` のところへ `int` を渡す呼び方も `{a, b}` もそのまま通ります。

`dlog(x, s, t)` は既定の上限 `lim` まで探し、4 番目の引数 `N` を渡すと上限が `N` になります。`s == t` なら 0 を返します。$N \le 64$ のときは表を作らずに総当たりします。

作用の呼び出しは $O(\sqrt{N})$ 回、合成は $O(\log N)$ 回、ハッシュは $O(\sqrt{N})$ 回で、メモリは $O(\sqrt{N})$ です。$m$ を $\sqrt{N}$ 以下の最大の 2 の冪として、$T = \{x^i t \mid 1 \le i \le m\}$ をハッシュ表に入れ、$s$ に $x^m$ を作用させて $x^{km} s \in T$ となる最小の $k$ を探します。解があればそのブロックを全探索すると最小の解が得られます。ハッシュの衝突で全探索が空振りすることがあるので、2 回空振りしたら解なしとします。

```cpp
auto act= [](Aff f, Mint x) { return f.a * x + f.b; };
auto op= [](Aff f, Aff g) { return Aff{f.a * g.a, f.a * g.b + f.b}; };
auto hash= [](Mint x) { return x.val(); };
DiscreteLogAction dlog(act, op, hash, 1000000000);
long long n= dlog(x, s, t);     // 0 <= n < 1000000000
long long n2= dlog(x, s, t, N);  // 0 <= n2 < N
```

## 使いどころ

$X$ がアフィン写像・行列・置換のように、群の離散対数へ落とすのに場合分けが要る形で使います。法の掛け算 (スカラー) は専用の Pohlig–Hellman の方が速く、procon-judge の yosupo discrete-logarithm-mod の CI (run 46134560624、Xeon 6975P-C の x64-gcc) では、この一般版が 1024.3 ms、専用版が 17.4 ms でした。専用の解法がある問題でも、上限 $N$ を実際の探索範囲にすると、この一般版だけで通る場面があります (20/20 AC)。

行列 ($2 \times 2$)、置換、3 色つきアフィンのように状態を伴う形は、専用の解法が無いのでこの口を使います。yuki 950、yuki 3170、yuki 261、ABC 270 G、pakencamp 2022 day1 N、Monoxer の FF?DLP を、この口だけで解いた提出が procon-judge にあります。
