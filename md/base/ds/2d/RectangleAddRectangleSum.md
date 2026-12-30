---
title: 長方形の加算と長方形の和 (オフライン)
documentation_of: ../../neo/base/ds/2d/RectangleAddRectangleSum.hpp
---

長方形 `[l, r) × [d, u)` への重みの加算を全部受けたあと、長方形 `[l, r) × [d, u)` の和を答えます。加算と問いを積んでから、`solve` で問いをまとめて解きます。**問いは、積んだ順によらず全部の加算を見ます** (問いのあとに積んだ加算も入ります)。

```cpp
template <class T = int, class W = ZMod<998244353>> class RectangleAddRectangleSum;
void add(T l, T d, T r, T u, W w);  // 長方形 [l, r) × [d, u) に w を足す
int sum(T l, T d, T r, T u);        // 和の問いを積み、問いの番号 (0 始まり) を返す
std::vector<W> solve() const;       // 問いの番号の順に、和を返す
```

座標の型 `T` は 64 bit までの整数です。重みの型 `W` は、座標を `W(n)` で作れて `+` `-` `*` のできる型です (`ZMod` など)。法つきの和を出す問題は `W = ZMod<998244353>` にします。中身が空の長方形 (幅か高さが 0) の加算は捨てます。問いの長方形は `l <= r` かつ `d <= u` を前提にします (逆順の長方形を渡すと 0 ではなく、符号の反転した重なりの幅と高さが返ります)。計算量は、加算が $N$ 個、問いが $Q$ 個で $O((N + Q) \log (N + Q))$ です。

## 中身

長方形の加算の、左下 (X, Y) からの和への寄与は

```
w (max(0, X - l) - max(0, X - r)) (max(0, Y - d) - max(0, Y - u))
```

で、展開すると符号つきの角 4 つの `s (X - a) (Y - b)` の和になります。角と符号は次のとおりです。

```
(l, d): +w   (r, d): -w   (l, u): -w   (r, u): +w
```

x = a で角を有効にしながら問いの角を x の昇順に掃き、

```
S(X, Y) = X Y Σ s - X Σ s b - Y Σ s a + Σ s a b
```

を b の順位の Fenwick で読みます。4 つの係数は 1 つの節に並べて持ちます。`ZMod` なら節が 16 byte なので、1 回の読み書きで触るキャッシュラインが 4 本から 1 本に減ります。問いの和は `S(r, u) - S(l, u) - S(r, d) + S(l, d)` です。

b の順位では、間に問いの無いものを同じ順位にまとめます。係数の和は b の値そのものを使っているので、まとめても答えは変わりません。長方形の上下の端が同じ順位になったら、2 つの角をまとめて 1 回で足します。並べ替えは基数ソートで、これから読む節は先読みします。

`W` が $2^{31}$ 以下の法の剰余 (`ZMod` など) なら、4 つの係数を 0 以上法未満の 32 bit の整数にして、1 命令で足します。ほかの型は `W` の演算をそのまま使います。

節の並べ方と先読みは、reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Static_Rectangle_Add_Rectangle_Sum.cpp` (CC0-1.0) によります。

## 測った値

手元 (M2) で、2026-12-26 までの実装 (4 つの係数を別の配列に持つ形) と、計算だけの時間を同じプログラムで比べました。

| 加算と問いの数 | 重み | 前 | 今 |
| --- | --- | ---: | ---: |
| 20 万と 20 万 | `ZMod` | 616 ms | 77 ms |
| 20 万と 20 万 | `unsigned long long` | 820 ms | 101 ms |
| 50 万と 50 万 | `ZMod` | 2595 ms | 302 ms |
| 20 万と 1,000 | `ZMod` | 286 ms | 27 ms |
| 1,000 と 20 万 | `ZMod` | 166 ms | 32 ms |

CI の x64-gcc (EPYC 9V74) では、yosupo-static-rectangle-add-rectangle-sum の最大が 416 ms から 81 ms になりました。

## 使い分け

オンラインの長方形の加算と点の取得は [RectangleAddPointGet](RectangleAddPointGet.md) か [OfflineRectangleAddPointGet](OfflineRectangleAddPointGet.md) です。点の集合への矩形の作用と矩形の和 (作用が affine で、点を後から足す形を含む) は [KdTree](../kd/KdTree.md) で解きます。

procon-judge の yosupo-static-rectangle-add-rectangle-sum の `lib-neo` で、重みを mod 998244353 の `ZMod` にして測っています。
