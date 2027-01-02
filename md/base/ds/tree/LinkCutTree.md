---
title: 道の積と切り貼り (Link-Cut Tree)
documentation_of: ../../neo/base/ds/tree/LinkCutTree.hpp
---

`LinkCutTree` は、森の辺を切り貼りしながら、道の積と道への作用を答える Link-Cut Tree です。道の積は u から v への順で、可換でないモノイドでもよいです。辺 (v, p) について p を親とした v の部分木の積を答える `SubtreeLinkCutTree` と、部分木への作用も扱う `SubtreeAddLinkCutTree` も同じヘッダにあります。

```cpp
template <class M = void> class LinkCutTree {
public:
 explicit LinkCutTree(int n);
 LinkCutTree(int n, const Edges& edges, const std::vector<T>& a);  // 森の辺の列と値から O(N) で組む
 int size() const;
 T get(int v);                              // 1 点の値
 void set(int v, T x);                      // 1 点の代入
 void mul(int v, const T& d);               // 1 点の値を op で動かす
 void init_value(int v, T x);               // 初期値 (splay しない)
 void init_parent(int v, int p);            // 初期木の親を張る (splay しない)
 void evert(int v);                         // v を根にする
 void link(int u, int v), cut(int u, int v);
 bool connected(int u, int v);
 int root(int v), parent(int v), lca(int u, int v);
 T prod(int u, int v);                      // u から v への道の積 (両端を含む)
 void apply(int u, int v, const E& e);      // 道への作用
};

template <class M> class SubtreeLinkCutTree {
public:
 explicit SubtreeLinkCutTree(int n);
 SubtreeLinkCutTree(int n, const Edges& edges, const std::vector<T>& a);  // 森の辺の列と値から O(N) で組む
 T get(int v); void set(int v, T x); void add(int v, T d);
 void evert(int v); void link(int u, int v), cut(int u, int v);
 bool connected(int u, int v);
 int root(int v), parent(int v), lca(int u, int v);
 T prod_tree(int v);                        // v の木の全体の積
 T prod_subtree(int v, int p);              // p を親とした v の部分木の積
};

template <class M> class SubtreeAddLinkCutTree {
public:
 explicit SubtreeAddLinkCutTree(int n);
 SubtreeAddLinkCutTree(int n, const Edges& edges, const std::vector<T>& a);  // 森の辺の列と値から O(N) で組む
 void set(int v, T x);
 T get(int v);
 void evert(int v);
 void link(int u, int v);
 void cut(int u, int v);
 bool connected(int u, int v);
 int root(int v);
 int parent(int v);
 int lca(int u, int v);  // 別の木なら -1
 T prod_tree(int v);
 T prod_subtree(int v, int p);
 void apply_subtree(int v, int p, const E& e);
};
```

`M` は SegmentTree と同じモノイドです (`using T`、`static T ti()`、`static T op(T, T)`)。`using commute= void` があれば可換として扱い、逆向きの積を持ちません。作用は `using E`、`mp(T&, E)` か `mp(T&, E, int)`、`cp(E&, E)` で受けます。`int` は積に入っている頂点の数です。作用はモノイドの `op` に分配する必要があります。和のモノイドに「各頂点に足す」作用を載せるには、[monoid::AddSum](../../core/algebra/monoid/AddSum.md) のように、頂点の数を受ける `mp` にしてください。

`M = void` のときは値を持たない森で、`link`、`cut`、`connected`、`evert`、`root`、`parent`、`lca`、`init_parent` だけを使えます。値の関数 (`get`、`set`、`mul`、`prod`、`apply`) はありません。辺の列から組むときは `LinkCutTree<> lct(n, edges)` と書きます。

`SubtreeLinkCutTree` は可換群 (`commute` と `static T inv(T)`) を受けます。部分木は子の順が決まらないので、可換でない `op` では使えません。`prod_subtree(v, p)` は v と p が辺で結ばれていることを前提にします。

`SubtreeAddLinkCutTree` は可換群 (`using T`、`ti()`、`op(T, T)`、`using commute`、`inv(T)`) を受け、作用は長さを受ける `mp(T&, E, int)` と `cp(E&, E)`、それに作用の逆元 `inve(E)` を持ちます。作用の合成 `cp` が可換であるときは、構造に `using cp_commute` の印を書きます。印は `cp(a, b)` と `cp(b, a)` が同じになることの宣言で、[concepts](../../core/algebra/concepts.md) の `CpCommutative` がこの印を見ます。部分木への作用を使わないなら、節が小さい `SubtreeLinkCutTree` のほうが 1.8 倍ほど速いです。逆元の無いモノイド (最小値など) の部分木の積には [EulerTourTree](EulerTourTree.md) を使います。

## 使い方

初めの森の辺が分かっているときは、辺の列と頂点の値の列を渡すと O(N) で組めます。すべての辺を仮想辺として張るので、`link` を N-1 回呼ぶより速いです。辺の列は、要素を 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../core/graph/EdgeRange.md))。親の列が手元にあるなら、`init_value` で値を置き、`init_parent` で親を張っても同じです。

```cpp
LinkCutTree<monoid::Sum<long long>> lct(n, edges, a);
...
lct.cut(u, v), lct.link(w, x);
lct.mul(p, x);
long long s = lct.prod(u, v);
```

`prod` の u と v は同じ木にあることが前提です。`lca` は今の根から見た lca で (別の木なら −1)、`root` と `parent` も今の根に依存します。`evert` で根を変えられます。辺の列から組んだ直後の根は決めていないので、根を使うなら先に `evert` してください。`prod(u, v)` と `apply(u, v, e)` は中で `evert(u)` するので、呼んだあとの根は `u` になります。`link(u, v)` のあとの根は、v の木の根です。`cut` は、親の側の木の根を変えず、子の側の木の根を、切った辺の端にします。`prod_subtree` と `connected` は根を変えません。

## 中身

節は配列に置き、親を符号つきの int で持ちます。正は splay の親、負は道の親、0 はなしです。頂点の番号は 1 始まりで、0 番を番兵にします。splay は下から回転し、回転の直前に祖父母・親・自分の 3 節だけ push します。

節は、要る枚だけを持つ 1 個の構造体にまとめて 32 byte にしています (`using commute` のモノイドで作用が無いとき)。逆向きの和と作用の遅延を空のメンバとして同じ型で 3 個並べると、同じ型の部分オブジェクトは同じ番地を持てないので、節が 40 byte に膨らみます。非可換のモノイドでは逆向きの和が入って 40 byte です。splay の部分木の頂点の数は、作用が頂点の数を受けるときだけ持ちます。

反転は旗だけ立て、子の入れ替えは push で行います。回転では、x の部分木の区間が p の前の部分木と同じになるので、x の集約を p から写してから p だけ求め直します。元の区間の集約を回転ごとに 2 回計算しない分だけ速いです。祖父母がある段では、2 段の回転をまとめて行います。1 段ずつ 2 回回すと書くことになる、途中の形の集約と番号が要らなくなります。Library Checker の動的木の問題の合計の時間は、x64-gcc で、道の加算と和が 0.70 倍、部分木の和が 0.77 倍、1 次関数の合成が 0.92 倍になりました。集約は 0 番の節を `ti()` の番兵として、子の有無で分けずに `op` で畳みます。`access` は、道を x の左部分木に積み、各段で x を 1 回回して最後の splay を省く形です (Library Checker の dynamic_tree_vertex_add_path_sum の首位 chaihf の 270626 と同じ)。道の積は `evert(u)`、`access(v)` のあとの左の部分木の和と `v` の値の `op` です。作用があるときは、遅延を配るために `access` の最後で `v` の和を求め直します。

`cut(u, v)` は、辺が仮想辺のときと道の上にあるときで道を分けます。仮想辺のときは、深い側の端が自分の道の根で、その道の親が浅い側の端になっているだけなので、道の親を消すだけで 2 つの木に分かれます (回転も集約の計算も要りません)。道の上で隣り合っているときは、両端を splay すると深い側が浅い側の子になるので、そこで切り離し、道の親は浅い側に残します (Library Checker の首位 near1111 の 419210 と同じ)。ほかの問題の cut は `evert(u)`、`access(v)` の 2 回の access で切っていましたが、この形は splay 2 回で済みます。

`SubtreeLinkCutTree` の節は、頂点の値と仮想の子の部分木の和を合わせた `own` と、splay の部分木の和 `sum` を持ちます。`access` で右の子を仮想へ移すとき `own` に足し、仮想の子を道へ入れるとき `own` から引きます。頂点の値だけを読むのは `get` と `set` だけなので、値は別の配列に置き、`T` が 8 byte なら節を 32 byte に収めます。

`prod_subtree(v, p)` は、`access(p)` のあと v を splay します。v が p の子なら、v は p の仮想の子になっていて、v の `sum` が答えです。v が p の親なら、p が道の下端なので、全体の `sum` から p の `own` を引きます。根を v に付け替えて `access` し直すより、`access` が 1 回と反転の分だけ速くなります。`cut` も同じ分け方です。`LinkCutTree` の `cut` のような `access` を省く近道は使えません。部分木の和を浅い側の端の `own` から引くと、その端から根までの節の `sum` も直すことになるためです。

`SubtreeAddLinkCutTree` は、`cp_commute` の印を付けた構造を、回転のときに遅延を子へ押さない形で回します。節は道の和 `val`、仮想の子の和 `vir`、補助木の全体の和 `sum`、全体に一様に掛かる遅延 `add` を持ちます。`vir` は `add` を掛ける前の値で持つので、仮想の子を道へ移すときも、道の子を仮想へ移すときも、遅延を掛け直す必要がありません。回転では、回す節 `x` が親 `p` と自分の遅延を合わせて引き受け、`p` は `x` の遅延の逆元を持つことで、`p` の側の値に `x` の遅延が掛からないようにします。access は道の親を splay したあと、`x` を 1 回回すだけで済ませます。回転でできる遅延の逆元が、その逆元を作った相手より下に来ることがあるので、この形は `cp` が可換であることを前提にします。

印を付けない構造は、道の遅延 `lz` と仮想の子への遅延 `vir_lz` の 2 本を持ち、回転のたびに遅延を子へ押す形で回します。仮想の子の値は、自分に掛かった `vir_lz` を含まない形で持つので、仮想へ移すときは `-vir_lz` を当て、仮想から取るときは `+vir_lz` を当ててから `vir` から引きます。こちらは `cp` が可換でない作用も扱えます (アフィンの作用 `v -> a v + b` など)。印を付けてよいのは、`cp` が可換な作用だけです。印を付けずに可換な作用を渡しても答えは合いますが、回転のたびに遅延を押す分だけ遅くなります。同じケースの手元の時間は、印を付けた形が印を付けない形の 0.61〜0.79 倍でした。

どちらの形でも、`get(v)` は根までの未適用の遅延 (仮想の親に残ったものを含む) をすべて当てた値を返します。すべての操作は O(log N) です。

部分木の問いと作用は、辺 (v, p) を切った v の側を扱います。`access(p)` のあと v を splay し、v が p の子なら v の補助木の全体を、v が p の親なら全体から p の側を除いたものを使います。根を付け替えないので、`prod_subtree`、`apply_subtree`、`connected` は木の根を変えません。`cut` は、親の側の木の根を変えず、子の側の木の根を、切った辺の端にします。辺の列から組んだ直後の根は決めていないので、根を使うなら先に `evert` してください。辺 (v, p) が存在することを前提にした 2 引数の形です。`prod_subtree(v, p)` と `apply_subtree(v, p, e)` は、その辺を親子として見たときの v の側の部分木を扱います。

procon-judge の提出 (`problems/_shared/dyntree/lct.hpp` と同じ実装) の値です。run 46111903657 の x64-gcc で、入出力込みの最大と合計です。この回は cut の近道までで、節の縮小と反転の遅延はそのあとに変えました。

| 問題 | 提出 | CPU | 最大 | 合計 | Library Checker の首位 |
| --- | --- | --- | --- | --- | --- |
| dynamic-tree-vertex-add-path-sum | `lct` | Xeon 6975P-C | 211 ms | 926 ms | 174 ms |
| dynamic-tree-vertex-set-path-composite | `lct` | Xeon 6975P-C | 262 ms | 1176 ms | 141 ms |

部分木の和 (dynamic-tree-vertex-add-subtree-sum) は、Xeon 6975P-C の x64-gcc で最大 184 ms、合計 1196 ms です。節が 40 byte で根を付け替えていた前の版は 223 ms と 2022 ms でした。オフラインでよいなら、[OfflineDynamicForest](OfflineDynamicForest.md) (期限付きの最大全域森) の方が速いです。記録は algo-notes の notes/dynamic-tree.md にあります。
