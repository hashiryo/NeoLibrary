---
title: 巡回の多変数の畳み込み
documentation_of: ../../neo/base/core/convolve/multivariate_cyclic.hpp
---

各変数を $x_k^{n_k} = 1$ で折り返した、多変数の多項式の積を求めます。各次数で切り詰める形は [multivariate.hpp](multivariate.md) にあります。

```cpp
template <class Conv, class K>
std::vector<K> multivariate_convolve_cyclic(const std::vector<int>& ns, const std::vector<K>& roots, std::vector<K> f, std::vector<K> g);
```

$f, g$ は $\prod_k n_k$ 個の配列で、$i = i_0 + i_1 n_0 + i_2 n_0 n_1 + \cdots$ の位置が $(x_0^{i_0}, x_1^{i_1}, \dots)$ の係数です。`roots[k]` は 1 の原始 $n_k$ 乗根 ($n_k$ 乗して初めて 1 になる元) で、呼ぶ側が渡します。`ns` が空なら定数どうしの積です。

`K` は体です。法が素数の `ZMod` なら、すべての $n_k$ が法 $-\ 1$ を割るときに根が作れます。法が実行時に決まる `ZMod<0>` でもかまいません。そのときは核 `Conv` に [Crt](crt.md) を渡します (省くと `K` の既定の核)。

## 中身

軸を長さで分けて扱います。

- **長さ 16 以下の軸：** 定義どおりの DFT を取ります。1 つの値が $n_k$ 項の内積で、`ZMod` なら 8 本の線を同時に、途中で剰余を取らずに足します。刻みが 8 未満の軸は、配列を並べ替えて刻みを広げてから回します。
- **それより長い軸：** 互いに素な長さのものを、中国剰余定理で 1 本の巡回にまとめます。長さ $a$ と $b$ の巡回は、互いに素なら長さ $ab$ の巡回 1 本と同じだからです。DFT を取った軸の点ごとに、核の線形の畳み込みを折り返して掛けます。長い軸では、変換して戻すより、そのまま 1 回畳み込むほうが変換の本数が少なくなります。
- **まとめられなかった長い軸：** 根の等比数列の点で評価します (`multipoint_eval_geometric` の chirp-z)。

最後に逆数の根で評価して戻し、評価した軸の長さの積で割ります。

procon-judge の yosupo-multivariate-convolution-cyclic ($\prod_k n_k \le 2^{18}$) で測っています。手元 (M2) では、どの軸も評価して戻す前の形に対して、軸が 1〜2 本の形で 3.7〜6 倍、短い軸ばかりの形で 5〜7 倍速くなりました。
