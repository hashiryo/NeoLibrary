---
title: 長方形の加算と点の取得 (オフライン)
documentation_of: ../../neo/base/ds/2d/OfflineRectangleAddPointGet.hpp
---

長方形 `[l, r) × [d, u)` への加算と、点 `(x, y)` の値の取得が時間順に並んだ列を、全部受け取ってからまとめて解きます。加算は呼んだ順に有効になり、取得はそれまでに加算した長方形だけを見ます。

```cpp
template <class T = int, class W = long long> class OfflineRectangleAddPointGet;
void add(T l, T d, T r, T u, W w);  // 長方形 [l, r) × [d, u) に w を足す
int get(T x, T y);                  // その時点の点 (x, y) を問い、問いの番号 (0 始まり) を返す
std::vector<W> solve() const;       // 問いの番号の順に答えを返す
```

座標の型 `T` は、符号つきの整数と 64 bit の整数を受ける。重みの型 `W` は + と - のある型 (可換群) です。中身が空の長方形 (幅か高さが 0) は捨てます。計算量は、長方形が $N$ 個、問いが $Q$ 個で $O((N + Q) \log (N + Q))$ です。

## 中身

加算する長方形を、初期のものも含めて 1 本の列に時間順で並べ、問いには「その時点で加算済みの長方形の数」を時刻として持たせます。時刻 `[0, t)` を 2 の冪の幅の区間 `[end - width, end)` に分け、$end$ を 1 から順に、区間の x と y の辺を 2 進カウンタの繰り上がりのように併合します。すると、$end$ で終わる区間の辺が座標の順に並びます。

問いのある区間では、y の辺に順位を振って Fenwick を 1 本用意し、x の辺を x の順に載せ、問いを x で走査して y の和を読みます。x が問いの点以下の辺だけを処理するので、右端の辺で長方形が外れます。問いは残りの時刻の区間へ順に送られ、1 つの問いが見る区間は $O(\log N)$ 個です。

座標は、32 bit に収まるなら符号をずらして unsigned の鍵にし、問いの列の並べ直しに基数ソートを使います。64 bit の座標が 32 bit に収まらないときは、比較のソートに落とします。

出どころは Library Checker の提出 393933 (https://judge.yosupo.jp/submission/393933) の方法です。

## 使い分け

全部の操作を先に渡せないなら、オンラインの [RectangleAddPointGet](RectangleAddPointGet.md) を使います。先に渡せるならこちらが速いです。procon-judge の yosupo-rectangle-add-point-get の `lib-neo-offline` で測っています。
