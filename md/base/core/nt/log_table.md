---
title: 離散対数の表の作り方 (Farey の表と log の表)
documentation_of: ../../neo/base/core/nt/log_table.hpp
---

素数 $p$ ($< 2^{30}$) と原始根 $g$ を固定したときの、Farey の表と log の表の作り方です。maspy の 1 問 $O(1)$ の方法の前計算で、`DiscreteLogTable` (`neo/algo/compute/nt/`) と `FareyPow` (`farey_mod.hpp`) が共有します。`base/` から `algo/` は読めないので、`algo/` 側の `DiscreteLogTable` も、この `base/` 側の本体を読む形にしています。提出から直接呼ぶことは想定していません。

```cpp
namespace log_table_internal {
constexpr unsigned NB = 1000000;  // Farey の区画の数
unsigned log_limit(unsigned p);   // log の表の上限 L = max(32768, p / 1000 + 1)

struct Mont;       // R = 2^32 の Montgomery (値は [0, 2p) のまま持つ)
struct Bsgs;       // 位数 n の元の離散対数を引く baby-step giant-step

struct FareyTable {  // x / p を NB 個に区切った区画ごとの分数 (分子 << 16 | 分母)
  void build(unsigned p, unsigned* frac, unsigned lim, bool check_fill);  // NB 個の区画を埋める
  unsigned at(unsigned x) const;                          // 区画を 1 回引く
};

void build_log(unsigned p, unsigned g, unsigned lim, const Mont& M, const FareyTable& ft, unsigned* dl);
}
```

$p$ が素数であることと $g$ が原始根であることは確かめません。$p$ が素数でないと、2 段目の歩みも Pohlig-Hellman の baby-step giant-step も終わりません ($p = 2$ と、log の表を全部持てる小さい $p$ は、呼ぶ側が別に扱います)。

## Farey の表

$a \equiv num / den \pmod p$ で $|num| \le L$、$den < 2^{16}$ となる分数を、$a / p$ を NB 個に区切った区画ごとに 1 つ持ちます。区画の番号は $\lfloor 2^{64} \cdot NB / p \rfloor$ を掛けた上位 64 bit で引きます (誤差は $a 2^{-64}$ 未満で、$0 < a < p$ では $a NB / p$ の小数部が $1/p$ 以上なので割り算と一致します)。

区画は Stern-Brocot の中間数で埋めます。$L$ から区画ごとに、その範囲の値の近似になる分数を再帰で置いていきます。区画 $0 \le i < f_x$ は $0/1$、$f_y \le i < NB/2$ は $1/2$ で足り、後ろ半分は $x \to p - x$ の写しです。

区画の上限 $L$ は呼ぶ側が決めます。`FareyPow` と `FareyInverse` は $L = \max(32768, p/1000 + 1)$ (`log_limit`) を渡し、`DiscreteLogTable` は自分で決めた $L = \max(1.3 \cdot 10^6, p \cdot 13/10000 + 1)$ を渡します。`DiscreteLogTable` のほうが大きいのは、小さい $L$ だと 2 段目の歩みが伸びる法があり、前計算が重くなるためです。`FareyPow` は 1 問ごとの問いが多く、表が小さいほうが問いが速いので、こちらは小さい $L$ にしています。

`frac` は NB 個以上あり、0 で埋まっている必要があります (1 回目は呼ぶ側が用意します)。埋めたあとに空きの区画が無いかを確かめ、空きがあれば $L$ を 1.5 倍して、表を 0 で埋め直してからもう一度埋めます ($L \ge p/2$ になっても埋まらなければ assert で止まります)。$2 \cdot 10^6$ から $2^{30}$ までの素数 400 本では 1 回で埋まりました。空きの確認は NB 個の走査なので、$L$ が十分大きいと分かっている `DiscreteLogTable` は `check_fill = false` で省いています。

表の場所は呼び側が持ちます。`DiscreteLogTable` は 2 MB の境界に置いた mmap の領域 (huge page) に、`FareyPow` は `std::vector` に取ります。区画の数 NB は $L$ によらないので、$L$ が伸びても取り直す必要はありません。

## log の表

$\log_g a$ ($1 \le a \le L$) を次の順に埋めます。値は法 $p - 1$ で持ちます。

- 最初の 10 個の素数は、$p - 1$ の素因数 $r$ ごとの Pohlig-Hellman で求めます。位数 $r$ の baby-step giant-step は、$z^j$ を 4 本の掛け算の鎖で作って (鍵 << 32 | $j$) を 4 個ずつの籠に置き (籠の中は分岐なしで比べる)、10 個の的を並べて引きます。$B = \sqrt{10 r / 2}$。
- $\sqrt p$ までの残りの素数 $q$ は、$q c^{-t}$ ($c = g^{WK}$、$WK$ は大きい奇数の定数) を Farey の表で分数にし、分子と分母の log が分かるまで $t$ を進めて求めます。$t$ が 4096 に達したら、その素数だけ baby-step giant-step で解きます ($g = 2$ のように歩みが伸びる法のため)。200 以下の素数の冪を掛けた smooth な数の log もここで広げます。
- $\sqrt p$ までの合成数は最小の素因数から求めます。
- $\sqrt p$ より大きい $i$ は、2 か 3 で割り切れれば $\log 2 + \log(i/2)$ か $\log 3 + \log(i/3)$ (順に読める)、そうでなければ $p = q i + r$ から $\log i = \log r + \log(-1) - \log q$ で埋めます。$i$ が 1 増えると $q = \lfloor p / i \rfloor$ は高々 1 しか減らないので、割り算なしで進めます。

`build_log` に渡す `dl` は $L + 1$ 個以上あり、0 で埋まっている必要があります ($1 \le a \le L$ に書きます)。前計算は $O(p^{2/3} \log p)$ です。

`FareyPow` の前計算 ($p = 998244353$) は、Farey の表と log の表と $g^x$ の 2 段の表を合わせて 6 ms ほどです (手元の Apple M2 Max)。同じ $p$ の `DiscreteLogTable` は、2 MB 境界の mmap に置くぶんと表の大きさが少し違いますが、中身は同じ表です。
