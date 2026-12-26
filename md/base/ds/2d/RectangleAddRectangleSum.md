---
title: 長方形の加算と長方形の和 (オフライン)
documentation_of: ../../neo/base/ds/2d/RectangleAddRectangleSum.hpp
---

長方形 `[l, r) × [d, u)` への重みの加算を全部受けたあと、長方形 `[l, r) × [d, u)` の和を答えます。加算と問いを積んでから、`solve` で問いをまとめて解きます (問いは順不同)。

```cpp
template <class T = int, class W = ZMod<998244353>> class RectangleAddRectangleSum;
void add(T l, T d, T r, T u, W w);  // 長方形 [l, r) × [d, u) に w を足す
int sum(T l, T d, T r, T u);        // 和の問いを積み、問いの番号 (0 始まり) を返す
std::vector<W> solve() const;       // 問いの番号の順に、和を返す
```

重みの型 `W` は、座標を `W(n)` で作れて `+` `-` `*` のできる型です (`ZMod` など)。法つきの和を出す問題は `W = ZMod<998244353>` にします。中身が空の長方形 (幅か高さが 0) の加算は捨てます。問いの長方形は `l <= r` かつ `d <= u` を前提にします (逆順の長方形を渡すと 0 ではなく、符号の反転した重なりの幅と高さが返ります)。計算量は、加算が $N$ 個、問いが $Q$ 個で $O((N + Q) \log (N + Q))$ です。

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

を b を圧縮した Fenwick で読みます。4 つの係数は別の配列で持ち、1 回の更新と読み出しで添字の計算を共有します。問いの和は `S(r, u) - S(l, u) - S(r, d) + S(l, d)` です。

## 使い分け

オンラインの長方形の加算と点の取得は [RectangleAddPointGet](RectangleAddPointGet.md) か [OfflineRectangleAddPointGet](OfflineRectangleAddPointGet.md) です。点の集合への矩形の作用と矩形の和 (作用が affine で、点を後から足す形を含む) は [KdLazy](../kd/KdLazy.md) で解きます。

procon-judge の yosupo-static-rectangle-add-rectangle-sum の `lib-neo` で、重みを mod 998244353 の `ZMod` にして測っています。
