---
title: 長方形の和集合の面積
documentation_of: ../../neo/algo/compute/geo/union_of_rectangles_area.hpp
---

軸平行な長方形 `[l, r) × [d, u)` の和集合の面積を返します。

```cpp
template <class K> long long union_of_rectangles_area(const std::vector<std::array<K, 4>>& rects);
```

`rects[i]` は `{l, d, r, u}` で、長方形 `[l, r) × [d, u)` を表します。空の長方形は捨てます。座標は整数の型 `K` で受け、戻り値は `long long` です。計算量は $O(N \log N)$ です。

## 中身

x で走査する走査線です。y を座標圧縮して、区間 `[ys[i], ys[i + 1])` が何枚の長方形に覆われているかを木で持ちます。節は、その節の区間を丸ごと覆う長方形の枚数 `cnt` と、覆われた長さ `len` を持ちます。`cnt > 0` なら `len` は区間の全体の長さで、そうでなければ子の `len` の和です。

x が同じ事象 (長方形の始まりと終わり) をまとめて処理してから、覆われた長さに次の x までの幅を掛けて足します。

procon-judge の yosupo-area-of-union-of-rectangles の `lib-neo` で測っています。
