---
title: 辺を足しながら保つ橋ブロック木
documentation_of: ../../neo/base/ds/graph/IncrementalBridgeBlockTree.hpp
---

辺を 1 本ずつ足しながら、二辺連結成分 (2ECC) を 1 点に縮めた橋ブロック木を保ちます。道の上のブロックの値の集約と、道の上の橋の本数を答えます。

```cpp
template <class M = void>
class IncrementalBridgeBlockTree {
 public:
  explicit IncrementalBridgeBlockTree(int n);  // 頂点 0 から n - 1 で、辺は無い
  int size() const;
  void add_edge(int u, int v);                  // 辺を 1 本足す (自己ループと多重辺もよい)
  int leader(int v);                            // 2ECC の代表。同じ成分なら同じ値
  int block_size(int v);                        // v の 2ECC の元の頂点数
  bool two_edge_connected(int u, int v);        // 同じ 2ECC か
  bool connected(int u, int v);                 // 同じ連結成分か
  int bridge_count() const;                     // 全体の橋の本数
  int bridges_on_path(int u, int v);            // u-v の道の上の橋の本数

  // M != void のとき
  T prod(int u, int v);                         // u-v の道の上のブロック値の積
  T get_block(int v);                           // v のブロックの値
  void set_block(int v, T x);                   // v のブロックの値の代入

  // Group<M> のとき
  void add_vertex(int v, T d);                  // 頂点 v の値を d だけ動かす
  void set_vertex(int v, T x);                  // 頂点 v の値を x にする
};
```

`M` は可換なモノイドです (`using T`、`static T ti()`、`static T op(T, T)`、`using commute= void`)。縮約は道の頂点を 1 つにまとめる操作で、まとめる順に決まりがないので、可換でないモノイドは受けません。`M = void` のときは値を持たず、`prod`、`get_block`、`set_block`、`add_vertex`、`set_vertex` は使えません。`add_vertex` と `set_vertex` は群 (`static T inv(T)`) のときだけ使えます。

`prod` と `bridges_on_path` は、u と v が同じ木にあることを前提にします。別の木にあるときの値は決まりません。`add_edge` は自己ループと多重辺を受け、自己ループは何もせず、多重辺は 2 頂点の道を畳んで 1 つの 2ECC にします。

## 使い方

辺を足したとき、両端が別の木なら 2 本の木を結び、同じ木なら u-v の道が閉路になるので、その道の頂点を 1 つの 2ECC に縮めます。道の上の橋の本数は、縮約したあとの道の節の数から 1 を引いたものです。

```cpp
IncrementalBridgeBlockTree<> st(4);
st.add_edge(0, 1);
st.add_edge(1, 2);
st.add_edge(2, 0);  // 0-1-2 が 1 つの 2ECC になる
st.two_edge_connected(0, 2);  // true
st.block_size(0);             // 3
st.bridge_count();            // 0
st.add_edge(2, 3);            // 2-3 の辺だけが橋になる
st.bridge_count();            // 1
st.bridges_on_path(0, 3);     // 1
```

辺の削除は受けません。削除がある問題は、全操作を読んでから逆順に処理し、削除を `add_edge` に読み替えます。位置 i に来たときの構造が、操作 i の直後のグラフと同じになります。

```cpp
// ops は {種類, u, v}。種類 0 が削除、1 がクエリ。削除される辺を deleted に印しておく。
IncrementalBridgeBlockTree<> st(n);
for (int i = 0; i < m; ++i)
  if (!deleted[i]) st.add_edge(edges[i][0], edges[i][1]);

std::vector<int> ans;
for (int i = q - 1; i >= 0; --i) {
  if (ops[i][0] == 0) st.add_edge(ops[i][1], ops[i][2]);  // 削除を追加に読み替える
  else ans.push_back(st.bridges_on_path(ops[i][1], ops[i][2]));
}
std::reverse(ans.begin(), ans.end());
```

`M` が可換群 (`monoid::Additive<PlusTimes<long long>>` のように `inv` を持つもの) のときは、頂点の値を持つブロックの値を作れます。`monoid::Sum<long long>` は `inv` を持たないので、`add_vertex` と `set_vertex` には使えません (積と代入だけの `prod`、`get_block`、`set_block` には使えます)。

```cpp
IncrementalBridgeBlockTree<monoid::Additive<PlusTimes<long long>>> st(n);
for (int v = 0; v < n; ++v) st.set_vertex(v, a[v]);
st.add_edge(u, v);
long long s = st.prod(x, y);  // x-y の道の上のブロックの値の和
st.add_vertex(v, d);          // 頂点 v の値を d だけ動かす
```

## IncrementalBridgeConnectivity との使い分け

2ECC の代表と大きさ、二辺連結判定、連結判定だけが要るなら `IncrementalBridgeConnectivity` を使ってください。配列は int 4 本で、splay のメモリと定数が乗りません。道の上のブロックの値の集約、道の上の橋の本数、全体の橋の本数が要るならこのヘッダです。`leader`、`two_edge_connected`、`connected` は同じ名前と意味にしてあり、ブロックの大きさは `IncrementalBridgeConnectivity` の `size(v)` に対して `block_size(v)` です。

## 中身

節は配列に置き、1 始まりの頂点番号に 1 を足した位置に持ちます。0 番は番兵です。親は符号つきの int で、正が splay の親、負が道の親、0 がなしです。この持ち方と splay の核 (`rotate`、`splay`、`access`、`evert`、根をたどる所) は `LinkCutTree` から写しました。変えたのは、次の 3 点です。

- `access` が道の親を読む所で、2ECC の union-find の `find` を通す。縮約した節は木から外れて代表に読み替えられるので、古い節を指す道の親は `find` で代表に直す必要があります。
- 節に union-find の親 (`dsu`)、ブロックの元の頂点数 (`bsize`)、splay の部分木の節の数 (`cnt`) を足した。`cnt` は回転のときに親から写し、親だけ求め直す `LinkCutTree` の形に合わせています。
- 縮約する所を足した。同じ木の 2 頂点を結ぶ辺を足したときは、u を根にしてから v を access し、根に残る道の節を 1 つずつたどって `dsu` を代表へ向け、`bsize` と値と橋の本数を畳みます。反転の旗は、可換な集約では節の集合が変わらないので、たどる前に降ろしません。

`add_edge` はならし $O(\log n)$ です。縮約のたどりは、縮んだ節が以後は代表に読み替えられて現れないので、全体で $O(n)$ に収まります。`prod`、`bridges_on_path`、`get_block`、`set_block` もならし $O(\log n)$ です。メモリは頂点あたり、値を持たない版で 28 byte、`long long` のモノイドで 48 byte ほどです。
