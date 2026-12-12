---
title: 区間 chmin・chmax・加算と区間の歴史最大のモノイド (monoid::AddChminChmaxHistory)
documentation_of: ../../neo/base/core/algebra/monoid/AddChminChmaxHistory.hpp
---

区間加算、区間 chmin、区間 chmax と、区間の和、最大、最小、区間の歴史最大のモノイド `monoid::AddChminChmaxHistory<V>` (Segment Tree Beats) の定義だけを置いています。`V` は 64 bit 以下の符号付き整数です。値は `{sum, max, min, history_max}` で、`sum` は long long、ほかは `V` です。作用は `{lb, ub, add}` で、$x \mapsto \min(\max(x, lb), ub) + add$ です。可換の印 (`commute`) を名乗ります。

`history_max` は、値を書き換える操作のたびに各位置の値を max で重ねたもので、はじめの値も含みます。

作用は `add(x)`、`chmin(x)`、`chmax(x)` で作り、1 回の `apply` にそのどれか 1 つを渡します。作用の履歴は作用の列の順に依るので、`mp` と `cp` は置いていません。2 つ以上の操作を 1 つの作用に合成して渡すと履歴の意味が変わるためです。

速い木は [segtree/ChminChmaxAddHistory](../../../ds/range/segtree/ChminChmaxAddHistory.md) にあります。いまの `SegmentTree` はこの構造体をまだ受けません (受けさせるには `SegmentTree.hpp` に前方宣言と `has_fast_tree` の登録が要ります)。速い木は `ChminChmaxAddHistoryTree<V>` という名前で直接使ってください。
