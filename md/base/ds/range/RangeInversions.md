---
title: 区間の転倒数
documentation_of: ../../neo/base/ds/range/RangeInversions.hpp
---

静的な列について、区間 `[l, r)` の転倒数 (i < j かつ a[i] > a[j] の組の数) を答えます。同じ値どうしは転倒に数えません。列は作ったあと変えられません。

クエリを先に全部読めるときは、[range_inversions](../../../algo/count/sequence/range_inversions.md) のほうがずっと速く、記憶も少なくて済みます。手元 (M2) の $N = Q = 10^5$ では、構築も含めて 52 ms と 528 ms です。

```cpp
template <class T> class RangeInversions;
RangeInversions() = default;                  // 空。query は呼べない
explicit RangeInversions(const std::vector<T>& a);
long long query(int l, int r) const;          // a[l, r) の転倒数。0 <= l <= r <= N
```

`T` は `<` で比べられる型なら何でもよく (`int`、`long long`、負の値を含む列、`std::string` など)、作るときに座標圧縮します。区間は $0 \le l \le r \le N$ で使います。空の区間を渡すと 0 を返します。

```cpp
std::vector<int> a = {3, 1, 2};
RangeInversions inv(a);  // クラステンプレートの実引数推論で T = int
inv.query(0, 3);  // 2 (3 > 1、3 > 2)
inv.query(0, 2);  // 1 (3 > 1)
inv.query(1, 3);  // 0 (1 < 2)
inv.query(1, 1);  // 0 (空の区間)

std::vector<long long> b = {-5, 10, -5, 4};
RangeInversions inv2(b);
inv2.query(0, 4);  // 2 (10 > -5、10 > 4)。-5 と 4、同じ -5 どうしは転倒でない
```

## 計算量と記憶

幅 $B$ は $\sqrt{N}$ の前後 (32 の倍数に切り上げ、$N = 10^5$ で 320) です。構築は $O(m(V + N) + NB)$、1 回の `query` は $O(B)$ です ($m$ はブロックの数、$V$ は値の種類数)。記憶は $m$ 行の $V$ 列の表 (32 bit) と、ブロックごとに $(L+1)L$ 個の 16 bit の表で、$V = N$ のとき $O(N\sqrt{N})$ です。$N = 10^5$ で値が全部違う列のとき、190 MB ほどになります。

書き比べでは、幅を 160 に詰めた形は 281 MB で 8 % 速く、ブロックの中の累積の表を捨てて端数を値の順にマージして数える形は 72 MB で 2.6 倍遅かったです。この型は、記憶と速さの釣り合いがよい幅 320 の形にしています。

## 中身

平方分割で、列を幅 $B$ のブロックに分け、次の 4 つの表を構築で作ります。

- `P[b][v]`: 先頭からブロック $b$ の手前まで (`[0, bB)`) で、値 (座標圧縮した順位) が $v$ 以下の要素の個数。
- `ans[bi][bj]`: ブロック $bi$ から $bj$ まで (両端とも入る) の転倒数。
- `pc[b][o][x]`: ブロック $b$ の先頭から $o$ 個のうち、ブロックの中で小さい方から $x$ 番目までの値の要素の個数 (16 bit)。ブロックの中で値を詰めて数えた累積です。
- `pref[b][o]`, `suff[b][o]`: ブロック $b$ の先頭から $o$ 個の転倒数と、$o$ 個からブロックの終わりまでの転倒数。

クエリは、区間を左の端数 LP (ブロックの接尾辞)、まるごとのブロック M、右の端数 RP (ブロックの接頭辞) に分けて足します。LP は接尾辞、RP は接頭辞なので、inv(LP) と inv(RP) は `suff` と `pref` で $O(1)$ です。inv(M) は `ans`。LP と M の間、M と RP の間は `P` の差で、LP と RP の間は `P` と `pc` で、どれも端数の要素 1 つあたり $O(1)$ で数えます。クエリは $O(B)$ です。

同じ値どうしを転倒に数えないよう、`pc` の境目は要素ごとの順位ではなく「値が a[i] 以下の個数」で取ります。要素ごとの順位をそのまま境目にすると、同じ値どうしが転倒に数えられます。

構築は、`P` をブロックごとのヒストグラムの累積で、`pc` をブロックの中で値の順に並べた累積で、`pref` と `suff` をブロックの中の Fenwick 木で、`ans` を隣のブロックとの間の `P` の差で作ります。

`P`、`pc`、`ans` は 1 MB 以上になるので `alloc_internal::Alloc` で 2 MB 境界に寄せ (Linux では huge page を頼み)、確保のときの 0 埋めを省く `AllocNoInit` に置きます。`P` の行、`ans` の上三角、`pc` の行 1 以降はすべて書くので、0 にするのは `pc` の各ブロックの 1 行目だけです。libstdc++ の `vector::resize` は、`std::allocator` 以外の確保器では `construct` を通すので 0 で埋めません (libstdc++ 15 の `bits/stl_uninitialized.h` の `__uninitialized_default_n_a`)。

この形は、procon-judge の yosupo-static-range-inversions-query-online ($N, Q \le 10^5$) の `blocks.hpp` と同じです。書き比べの束 (run 47420672079、x64-gcc、Xeon 6975P-C) では、幅 160 に詰めた `blocks_fine.hpp` が 536.7 ms (281 MB) で 1 位、幅 320 の `blocks.hpp` が 584.3 ms (190 MB) で 2 位でした。この型を呼ぶ `lib-neo.hpp` は、別の束 (run 47426716306、x64-gcc、AMD EPYC 9V45) で 646.2 ms の 2 位で、同じ束の `blocks.hpp` (754.2 ms) より 16.7 % 速いです。オンラインの写しは Library Checker の速い提出に見当たらなかった (どれも先のクエリを読む Mo や右端の掃きでした) ため、書き比べの記録は algo-notes の notes/non-monoid-range-queries.md にあります。
