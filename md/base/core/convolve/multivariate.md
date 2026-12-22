---
title: 多変数の畳み込み
documentation_of: ../../neo/base/core/convolve/multivariate.hpp
---

切り詰めの形 (各次元で $\mathrm{dim}_i$ 以上の次数を落とす) と、巡回の形 (mod $x_i^{n_i} - 1$ で折り返す) の 2 つがあります。

## 切り詰めの形 (truncated)

`dim` で各次元の大きさを受け取り、$n = \prod_i \mathrm{dim}_i$ 個の配列 2 本の、各次元で $\mathrm{dim}_i$ 以上の次数を落とした積を求めます。

```cpp
template <class Ntt, class K> std::vector<K> multivariate_convolve(const std::vector<int>& dim, const std::vector<K>& f, const std::vector<K>& g);
```

入力の形で 3 つの方式を選びます。変換は単独の NTT の核 (`dft` と `idft` を持つ型) をテンプレート引数 `Ntt` で受けて使うので、核を差し替えられます (`Ntt` でも `NttScalar` でも同じ値になることを確かめてあります)。このヘッダは核を読まないので、核は使う側が include します。係数の型は法がコンパイル時に決まった `ZMod` だけです (`ZMod<0>` は使えません)。

## 方式の選び分け

1. ranked を使える形 (すべての次元が 2 か 3、2 が 3 個以上、$\sum_i (\mathrm{dim}_i - 1) < 24$) なら ranked。
2. split の費用の見積もりが graded の見積もりより小さければ split。
3. それ以外は graded。

費用の見積もりは写し (Library Checker の提出 409673) の定数で、split は変換の本数と点ごとの積の本数を、graded は grade の法と変換の長さを見ます。split は変換の行を外の位置の数だけそろえて持つので、$q \cdot 2^{\mathrm{lg}} \le 2^{22}$ のときだけ選びます。

## ranked

各変数を $\mathrm{dim}_i$ 点で評価します。2 の変数は $\{0, 1\}$、3 の変数は $\{0, 1, -1\}$ です。係数の総次数 $r$ を rank の軸に持ち、評価した値は rank $r$ に置きます。次数が $\mathrm{dim}_i$ 以上に膨らんだ組は、総次数が読む rank より上に落ちるので読まれません。

2 の変数 3 つをベクトルの 8 レーンに対応させ、残りの変数はブロック (rank の配列が L2 に載る大きさ) と上 (点ごとに回す) に分けます。2 の変数だけのときは、段と点ごとの積の rank の範囲を $[d(u), d(u) + \mathrm{planes} + 2]$ に絞ります ($d(u)$ はベクトルのブロックの桁の和、$\mathrm{planes}$ は上の変数の rank の幅 + 1)。3 の変数があると 3 点の変換が点 2 の行を点 1 に混ぜるので、rank の全範囲を回します。

AVX2 の実装 (SIMDe を含む `NEO_SIMD`) が使えて、スカラーの核 ([ntt_scalar.hpp](ntt_scalar.md)) を先に読んでいないときだけ組みます。スカラーの核を先に読んだときは、ranked の形も graded のクラス形で回します (値は同じです)。NTT を使わず、同じ `neo_ntt_avx2_internal` のベクトルの加減と Montgomery の積で回します。

## split

変数を外と内に分け、外の変数を学校式で回し、内の変数を grade ごとの変換 (長さ $2^{\mathrm{lg}} \ge 2 N_{\mathrm{in}} - 1$) で積みます。grade の数は内の変数の数で決まります。

- 入力の位置から、並べ替え先の行の位置と grade ($\chi \bmod m$) を引く表を先に作り、grade ごとの並べ替えで割り算をしません。
- 行どうしの点ごとの積は、Montgomery の掛け算で足し込みます。AVX2 の小道具 (`ntt_avx2_tools.hpp`) を読めるときは `vmul` で 8 レーンを直接書き、読まないとき (スカラーの核を先に読んだとき) は u128 を使わない繰り返しにして、GCC ではこの関数だけ O3 で組みます。積に残る $2^{-32}$ は、戻すときの重みに $2^{32}$ を掛けて消します。
- procon-judge の CI では、表と Montgomery の繰り返しの形で、いちばん重いケースが x64-clang で 43.9 ms から 24.8 ms になりました (Xeon 6973P)。GCC は繰り返しを並べ替えの多い組み方にして効かなかったので、小道具で直接書く形にしました。

## graded

<!-- textlint-disable ja-technical-writing/max-comma -->
grade の法 $m$ は、変数の数以上で最小の $\{1, 2, 4, 7, 8, 14, 16, 17, 28, 32\}$ のうち法 $P$ の $P - 1$ を割るものです。そのような $m$ が無い形はクラス形に回します。$m$ は変数の数以上なので、桁上がりした組は grade の和で消えます。
<!-- textlint-enable ja-technical-writing/max-comma -->

- fused: grade $s$ ごとに $f$ と $g$ を $w^{s \chi}$ で重みづけし、1 回の畳み込み (`Ntt::convolve_range`、葉で積をまとめる) の先頭 $n$ 項を $w^{-s \chi} / m$ で足します。grade ($\chi \bmod m$) は先に表にし、$s = 0$ では重みづけを飛ばします。
- クラス形: ランクの変数 $\chi_i = \sum_j \lfloor i / (\mathrm{dim}_0 \cdots \mathrm{dim}_{j-1}) \rfloor \bmod k$ を使います。桁上がりは $\chi$ が $k$ だけ進むことに吸収されるので、$\chi_i + \chi_j \equiv \chi_{i+j} \pmod k$ が成り立ちます。クラスごとに長さ $2n$ 以上の変換をして、$(i, j)$ の組をクラス $i + j \bmod k$ に足せば truncated の積が戻ります。

既定は fused です。x86 でも arm (SIMDe) でも同じ道を通します。同じ束の x64-gcc では fused がクラス形の 2.6 倍速く、arm-gcc では fused が 1.47 倍遅くなりますが、経路は処理系で分けない決まりにしています。

## 計算量

| 方式 | 変換の本数 | 長さ | 点ごとの積 | 向く形 |
| --- | --- | --- | --- | --- |
| ranked | 0 (小さい点での評価と rank の積) | なし | 位置あたり $R^2$ 程度 ($R < 24$) | 次元が 3 以下、2 が 3 個以上、$R < 24$ |
| split | grade あたり $3q$ 本 | $2^{\mathrm{lg}}$ (lg $\le 15$) | $q$ 行あたり pairs 本 | 内が小さい、$q$ が小さい |
| graded (fused) | $3m$ 本 | $2^{\lceil \log_2 (2n - 1) \rceil}$ | $m$ 回の畳み込みの葉でまとめる | $k$ が小さい |
| graded (クラス形) | $2k$ (順) $+ k$ (逆) | $2n$ 以上の 2 冪 | $k^2$ 本 | 上のどれにも当てはまらない形 |

## 巡回の形 (mod $x_i^{n_i} - 1$)

```cpp
template <class Conv, class K>
std::vector<K> multivariate_convolve_cyclic(const std::vector<int>& ns, const std::vector<K>& roots,
                                             const std::vector<K>& f, const std::vector<K>& g);
```

各次元を $n_i$ で折り返した積 (mod $x_i^{n_i} - 1$) を求めます。$f, g$ は $\prod_i n_i$ 個の配列で、$i = i_0 + i_1 n_0 + i_2 n_0 n_1 + \cdots$ の位置が $(x_0^{i_0}, x_1^{i_1}, \dots)$ の係数です。`roots[i]` は $n_i$ の原始根 ($n_i$ 乗して初めて 1 になる元) で、呼ぶ側が渡します。

各軸の線を、根の等比数列の点 $1, r, \dots, r^{n_i - 1}$ で評価し (`multipoint_eval_geometric` の chirp-z)、点ごとに積を取って、逆の根で戻して $\prod_i n_i$ で割ります。線の長さが 16 以下なら 1 点ずつ Horner で評価します。

truncated の形と違い、係数の型は法が実行時の `ZMod<0>` でもかまいません。そのときは核に `Crt` を渡します。法が素数で、すべての $n_i$ が法 $-\ 1$ を割るときだけ根が作れます。

## 核の選び方

このヘッダは核を読まないので、使う側が [ntt.hpp](ntt.md) か [ntt_scalar.hpp](ntt_scalar.md) を先に読み、核の型を `multivariate_convolve` に渡します。スカラーの核を先に読むと、ranked の形も graded のクラス形で回り、同じ値になります。

提出用に 1 ファイルへ展開した大きさは [ntt.md](ntt.md) の「Codeforces の 64 KiB に収める」の表にあり、スカラーの核なら 64 KiB に入ります。
