---
title: オンラインの動的連結性
documentation_of: ../../neo/base/ds/tree/OnlineDynamicConnectivity.hpp
---

辺の追加と削除、連結性、連結成分の積をオンラインで答える動的連結性です。段ごとに Euler Tour Tree を持ち、森の辺と非木辺を段に振り分けます (Holm–de Lichtenberg–Thorup)。今の Library の `OnlineDynamicConnectivity` と `EulerTourTree` の核を写しました。

```cpp
template <class M = void, std::size_t NODE_SIZE = 4'000'000> class OnlineDynamicConnectivity {
public:
 explicit OnlineDynamicConnectivity(int n);
 void link(int x, int y);                  // 辺を張る (単純グラフ)
 void cut(int x, int y);                   // 生きている辺を消す
 bool connected(int x, int y);
 int size(int x);                          // x の連結成分の頂点数
 const T& get(int x); void set(int x, T val);
 T prod(int x);                            // x の連結成分の積
 void apply(int x, E e);                   // 連結成分への作用
};
```

`M` はモノイド (`using T`、`static T ti()`、`static T op(T, T)`) か作用 (`using T`、`using E`、`mp`、`cp`) を持つ型です。`M= void` のときは連結性と辺の切り貼りだけを使えます。段の ETT は型ごとに 1 つの置き場 (`NODE_SIZE` 個) を共有するので、同時に 2 つ以上の `OnlineDynamicConnectivity` を作らないでください。頂点数と操作数から `NODE_SIZE` を見積もります。

単純グラフが前提で、同じ 2 頂点の組の生きた辺は 1 本まで、自己ループは渡さないでください (入力で保証されている問題にだけ使います)。前提を外れたときの動きは次のとおりで、呼ぶ側が数える辺の本数とずれることがあります。

- `link(x, x)` は連結性に効かない非木辺として入り、2 回目からは捨てられます。`cut(x, x)` の 1 回で消えます。
- 同じ組をもう一度 `link` したときは、木の辺がある組では非木辺が 1 本加わり、非木辺の控えがある組では捨てられます。
- `cut(x, y)` は非木辺の控えから先に消し、控えが無ければ木の辺を消して代わりの辺を探します。無い組の `cut(x, y)` は何もしません。

クエリを先に読めるなら、`OfflineDynamicForest` の方がずっと速いです。このクラスは、クエリを順に処理する必要があるとき (前の答えで次の入力を決める、インタラクティブなど) に使います。

## 中身

各段の ETT は、辺の両端、部分木の頂点数、高い段の辺、非木辺の印を 64 bit の flag に詰めます。辺を消したときは、段を上から下へ下がりながら、小さい側の成分の辺を列挙します。同じ段でつながっている非木辺は 1 段上へ移し、切れている非木辺を見つけたら、それを段 0 からその段までの木の辺にして、代替辺にします。

`M= void` のときは節の値を持たないので、`NODE_SIZE` 個の節が 24 byte になります。

今の Library の提出 (`mylib/data_structure/OnlineDynamicConnectivity.hpp`) と同じ作りですが、段の非木辺は頂点ごとの双方向リストと本数で持ち、辺の表は開番地法の表にしています (unordered_map / unordered_set を使いません)。Library Checker の dynamic_graph_vertex_add_component_sum の CI の値 (x64-gcc、最大と合計) は、このクラスの提出が 3411 ms と 6280 ms、メモリ 319 MB、オフラインの `OfflineDynamicForest` が 71 ms と 569 ms、メモリ 46 MB でした。オフラインの方が 40 倍以上速いので、クエリを先読みできるならそちらを使ってください。

入力を前の答えで復号する強制オンラインの LOJ 122 (頂点 5000 以下、操作 5 × 10^5 以下) では、CI の 4 環境の最大が 2.8 秒から 3.7 秒、メモリ 208 MB でした (`NODE_SIZE` は 8 × 10^6)。LinkCutTree の全域森と、非木辺に振った乱数の xor で代わりの辺の有無を調べる別の実装は、同じ束で 3.4 倍から 4.4 倍速く、メモリは 32 MB でした (正しさは確率 $1 - 2^{-64}$ で、最悪計算量の保証はありません)。記録は algo-notes の notes/dynamic-tree.md にあります。

NeoLibrary には、速い代わりの型 `RandomizedOnlineDynamicConnectivity` (`neo/base/ds/tree/`) があります。loj-122 の CI (4 環境) では、この型を使う提出がこのクラスより 4.7 倍から 6.3 倍速く、メモリは 37 MB でした。上に書いた手書きの実装 (3.4 倍から 4.4 倍) よりさらに速く、正しさは確率 $1 - 2^{-64}$ ほどで、最悪計算量の保証はありません。
