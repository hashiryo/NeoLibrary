---
title: ワイルドカード一致
documentation_of: ../../neo/algo/count/string/wildcard_pattern_matching.hpp
---

`*` を任意の 1 文字として、文字列 `t` を文字列 `s` の各位置にずらしたときに一致するかを求めます。

```cpp
std::vector<char> wildcard_pattern_matching(const std::string& s, const std::string& t);
```

返す配列は長さ $|s| - |t| + 1$ で、`s[i, i + |t|)` が `t` と一致する位置 $i$ が 1、一致しない位置が 0 です。`*` は `s` と `t` のどちらにあっても任意の 1 文字に一致します。`t` が空なら $|s| + 1$ 個の 1 を返し、$|t| > |s|$ なら空を返します。計算量は $O(|s| \log |s|)$ で、ほとんどの入力は文字列の長さに比例する時間で済みます。

文字は `a` から `z` と `*` だけです。大文字や数字は、小文字に直してから渡してください。ほかの文字があると `assert` で止めますが、全部の文字を調べるわけではないので、見つからないこともあります。$|t| < 1.5 \times 10^6$ なら、後で出てくる 25 の 2 乗かける $|t|$ が法 998244353 より小さく、mod で 0 かを見るだけで判定できます。

```cpp
const std::string s = "abc*b*a***a";
const std::string t = "*b*a";
const std::vector<char> match = wildcard_pattern_matching(s, t);
// match[0] = 1  (abc*b*a***a の先頭 4 文字 "abc*" が "*b*a" に一致する)
// match[1] = 0
```

## 中身

3 つの道を順に試します。どの道でも答えは正確で、乱数やハッシュは使いません。

1. 開始位置の数と `t` の長さの積が 32,768 以下なら、1 つずつ直接比べます。
2. 開始位置をまとめて持ち、一致しない位置を消していきます (絞り込み)。
3. 絞り込みの手間がかさむときは、[NTT](../../../base/core/convolve/ntt.md) で全部の位置を決めます。

### 絞り込み

開始位置を 256 個ずつビットで持ちます。`t` の $j$ 文字目が `c` のとき、開始位置 $i$ が残れるのは `s[i + j]` が `c` か `*` のときだけです。`s` の各文字が `c` か `*` かの印をビットで並べておくと、$j$ だけずらして積を取るだけで、256 個の開始位置を一度に調べられます。文字がばらついていれば、10 文字ほど見たところで 256 個とも消えます。

`t` の文字を全部見る必要はありません。よく出る文字を `x` とすると、食い違う文字の組は、少なくとも片方が `x` でない文字です。そこで、`t` の `x` でない文字と、`s` の `x` でない文字だけを見ます。`s` の文字の側からは、`t` を逆順にした印を使って同じように消します。`x` がほとんどを占める入力でも、見る文字は少しで済みます。

手間は次のように抑えます。

- 見る文字は、`t` の全体に散らばる順に選びます。64 個見るごとに、残った位置を数えます。
- 残りが少なければ、その位置を 32 文字ずつ直接比べます。本当に一致する位置は、ここで決まります。
- 1 ブロックあたりの手間の平均が $2(|s| + |t|)$ をブロックの数で割った値を超えそうなら、早めに打ち切って NTT の道に移ります。

### NTT

法 998244353 で

$$F(i) = \sum_j p_j q_{i+j} (s_{i+j} - t_j)^2$$

を 3 本の相関で求め、$F(i) = 0$ かで一致を判定します。$p_j$ は `t[j]` が `*` でない印、$q_k$ は `s[k]` が `*` でない印で、文字は 1 から 26 の値です。展開すると $F(i) = \sum q s^2 p - 2 \sum q s p t + \sum q p t^2$ になるので、S 側の 3 列 (q s^2、q s、q) と T 側の 3 列 (p、2 p t、p t^2) の相関を取って足し引きします。印が 0 の項は 0 になるので、`*` の位置の差は $F$ に寄与しません。

3 本の相関の和が $F$ なので、6 本の列を [NTT](../../../base/core/convolve/ntt.md) (法 998244353) で変換し、積の和を取ってから 1 回だけ逆変換します (相関を 1 本ずつ取ると変換が 9 回、まとめると 7 回)。`t` が 60 文字より短いときは、[middle_product](../../../base/core/convolve/convolve.md) で 1 本ずつ素朴に掛けます。

## 核の選び方

関数の本体は [wildcard_pattern_matching_impl.hpp](wildcard_pattern_matching_impl.md) にあり、このヘッダは既定の核 (AVX2 の [ntt.hpp](../../../base/core/convolve/ntt.md)) を読んでから本体を読みます。スカラーの核で回すときは、このヘッダの代わりに [wildcard_pattern_matching_scalar.hpp](wildcard_pattern_matching_scalar.md) を読みます。

このヘッダは、wildcard_pattern_matching.hpp より先に [ntt_scalar.hpp](../../../base/core/convolve/ntt_scalar.md) を読んでいると ntt.hpp を読まず、関数はスカラーの核で回ります。どちらの核も読んでいないときは、ntt.hpp を読んで AVX2 の核で回ります。

Codeforces に貼るソースは wildcard_pattern_matching_scalar.hpp で作ります。1 ファイルに展開した大きさは [ntt.md](../../../base/core/convolve/ntt.md) の「Codeforces の 64 KiB に収める」の表にあります。

式は procon-judge の yosupo-wildcard-pattern-matching ($|s| \le 2^{19}$) の提出から移しました。

## 測った値

procon-judge の yosupo-wildcard-pattern-matching の、同じ束の x64-gcc (Xeon Platinum 8370C) では、計算だけの時間が、2026-12-26 までの実装 (短い `t` のほかはいつも NTT) の最大 16.5 ms・合計 226 ms から、最大 2.3 ms・合計 13.6 ms になりました。スカラーの入口も最大 2.6 ms・合計 13.8 ms です。

手元 (M2) で、前の実装と計算だけの時間を同じプログラムで比べた値は次のとおりです。

| 入力 | 前 | 今 |
| --- | ---: | ---: |
| yosupo の random (英小文字と `*` が半々、5 件) | 2.6〜33 ms | 0.03〜0.30 ms |
| yosupo の random_ab (99% が `*`、5 件) | 3.3〜29 ms | 0.25〜4.5 ms |
| yosupo の alternating (`b` と `*` が交互、5 件) | 3.3〜29 ms | 0.08〜0.78 ms |
| 周期 40 と 1000 の文字列 ($|s| = 2^{19}$) | 20 と 29 ms | 21 と 30 ms |

最後の行は絞り込みで決まらない入力で、打ち切るまでの手間が 5% ほど余分にかかります。
