---
title: 次数列 (Erdős–Gallai と Havel–Hakimi)
documentation_of: ../../neo/algo/decide/graph/degree_sequence.hpp
---

非負整数の列が単純無向グラフの次数列になるかを Erdős–Gallai の定理で判定し、なるときの辺の列を Havel–Hakimi の方法で 1 つ構成します。

```cpp
template <class T> bool is_graphical(std::vector<T> deg);
template <class T> std::optional<std::vector<std::array<int, 2>>> havel_hakimi(std::vector<T> deg);
```

`is_graphical` は判定だけを行い、`havel_hakimi` は辺の列 (端点の対の並び) を返します。次数列になれないときは `std::nullopt` です。どちらも `deg` を値で受け取るので、呼ぶ側の列は変わりません。頂点は 0 から n - 1 の番号で、返す辺の向きは決めていません。空の列は、頂点も辺も無いグラフの次数列とみなします。

```cpp
std::vector<int> deg = {4, 3, 2, 2, 1};
bool ok = is_graphical(deg);                  // true
auto es = havel_hakimi(deg);                  // 辺が 6 本
std::vector<int> bad = {5, 5, 5, 5, 5, 1};
bool ng = is_graphical(bad);                  // false
auto none = havel_hakimi(bad);                // std::nullopt
```

`T` は 32 bit 以下の整数型で、和が 64 bit に収まること。0 以上 n - 1 以外の値が入っていれば、どちらも「なれない」として扱います。

`is_graphical` は O(n log n)、`havel_hakimi` は O(n log n + m) です (m は返す辺の数)。返す辺を並べる分の記憶が必要で、次数の和が 2m になります。

## 中身

判定は Erdős–Gallai の定理をそのまま使います。d を降順に並べて $P_k = d_1 + \cdots + d_k$ とすると、和が偶数で、すべての $k$ ($1 \le k \le n$) について

$$P_k \le k(k - 1) + \sum_{i > k} \min(d_i, k)$$

が成り立つことと、次数列になることが同値です。d が降順なので、$d_i \ge k$ となる i は先頭の連続した区間になります。その長さを k を上げながら二本指で動かすと、$\sum_{i > k} \min(d_i, k)$ は接頭和から O(1) で出ます。並べ替えの O(n log n) が主です。

構成は Havel–Hakimi の方法です。残っている次数がいちばん大きい頂点を取り、次数の大きい順にその次数の分だけ他の頂点と結び、取り除く、を繰り返します。次数は 0 から n - 1 の整数なので、次数ごとの札 (bucket) に頂点を入れ、大きい次数から見ます。1 回結ぶたびに相手の次数が 1 減って 1 つ下の札へ移るので、作業は結んだ辺の数に比例します。頂点の番号は入力のまま動かさないので、返す辺は入力の頂点の番号で書かれています。

procon-judge の self-degree-sequence (N <= 2*10^5、次数の和 <= 8*10^5、辺の列は checker が確かめる) は、この 2 つを使う提出が手元 (Apple M2 Max) の 22 ケースで AC でした。algo 時間の合計は 21.2 ms で、次数の多重集合を std::set で持つ手書きの参照実装 (177.1 ms) の 0.12 倍です。乱択と、n <= 6 で全部のグラフを列挙する愚直解との突き合わせは ASan と UBSan の下でも一致しました。
