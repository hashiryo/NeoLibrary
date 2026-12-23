---
title: 整数の鍵で並べる (radix_sort)
documentation_of: ../../neo/base/core/util/radix_sort.hpp
---

構造体や組の列を、整数の鍵の昇順に並べ替えます。辺を重みで並べる、点を座標で並べる、といった場面で `std::sort` の代わりに使えます。

```cpp
template <class T, class F> void radix_sort(std::vector<T>& a, F key);
```

```cpp
struct Edge { int u, v, w; };
std::vector<Edge> es;
radix_sort(es, [](const Edge& e) { return e.w; });   // 重みの昇順
radix_sort(es, [](const Edge& e) { return -e.w; });  // 重みの降順

std::vector<std::pair<int, int>> a;
radix_sort(a, [](const auto& p) { return p.second; });
radix_sort(a, [](const auto& p) { return p.first; });  // 安定なので、first、second の辞書順になる
```

- 鍵は 64 bit までの整数で、符号つきでもかまいません。
- 安定です。鍵が等しい要素は、元の順のまま並びます。
- 要素ごと動かします。大きい要素は、鍵と番号の組を並べるか、[argsort](./argsort.md) で添字の列を作ってください。
- 作業用に、列と同じ大きさの配列を使います。`T` は既定のコンストラクタと移動を持つ型です。

値だけの列を並べるときは [sort](./sort.md) を使ってください。こちらは AVX2 を使わず、提出するコードに足す量も 1.3 KB ほどで済みます。

## 仕組み

鍵から最小値を引き、差の幅を 11 bit 以下の桁に等分して、下の桁から順に振り分けます (LSD の基数ソート)。差が $2^{22}$ 未満なら 2 回、$2^{33}$ 未満なら 3 回で済みます。256 個未満の列は `std::stable_sort` で並べます。

手元 (M2) で、`int` 3 つの辺を重みで並べた時間です (2026-12-23)。

| 辺の数 | 重みの範囲 | `radix_sort` | `std::sort` |
| ---: | --- | ---: | ---: |
| 1,000 | 10^9 未満 | 0.013 ms | 0.016 ms |
| 100,000 | 10^9 未満 | 0.71 ms | 7.0 ms |
| 1,000,000 | 10^6 未満 | 4.9 ms | 99 ms |
| 1,000,000 | 10^9 未満 | 8.0 ms | 104 ms |

## 計算量

鍵の差の幅を $w$ bit として、$O(n \lceil w / 11 \rceil)$ です。
