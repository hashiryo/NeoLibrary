---
title: オンラインの動的連結性
documentation_of: ../../neo/base/ds/tree/OnlineDynamicConnectivity.hpp
---

辺の追加と削除、連結性、連結成分の頂点の数と値の積を、来た順に答えます。1 回の操作は償却 $O(\log^2 N)$ です。

```cpp
template <class M = void> class OnlineDynamicConnectivity;
explicit OnlineDynamicConnectivity(int n = 0);
int size() const;                // 頂点の数 n
int component_count() const;     // 連結成分の数
int link(int u, int v);          // 辺 (u, v) を足し、辺の番号 (link した順に 0 から) を返す。平行辺と自己ループもよい
void cut(int id);                // 辺の番号 id の辺を消す。生きている辺を指すこと
void cut(int u, int v);          // 生きている辺 (u, v) のうち、最後に link したものを消す。無ければ何もしない
int find_edge(int u, int v);     // 生きている辺 (u, v) のうち、最後に link したものの番号。無ければ -1
bool is_tree_edge(int id) const; // 辺の番号 id の辺がいま全域森の辺か。生きている辺を指すこと
bool connected(int u, int v);
int size(int v);                 // v の連結成分の頂点の数
const T& get(int v);             // 頂点 v の値 (M を持つとき。f[v] でもよい)
void set(int v, const T& x);     // 頂点 v の値を x にする (M を持つとき)
T prod(int v);                   // v の連結成分の値の積 (M がモノイドのとき)
void apply(int v, const E& e);   // v の連結成分の値に e を当てる (M が作用を持つとき)
```

`M` は、可換なモノイド (`using T`、`static T ti()`、`static T op(T, T)`) か、作用 (`using T`、`using E`、`mp`、`cp`) を持つ型です。両方を持ってもかまいません。作用の `mp` は、頂点の数を受ける形でも受けない形でもかまいません (`bool` を返す Beats の形は受けません)。値を渡さないときの初期値は `ti()` です。`M = void` のときは、連結性と辺の切り貼りだけを使えます。頂点は $2^{21} - 1$ 個までです。

同じ 2 頂点の間に何本でも辺を張れます。`cut(u, v)` は最後に張った 1 本だけを消すので、消す辺を選びたいときは `link` が返した番号で消してください。自己ループは番号を振るだけで、連結性にも積にも効きません。

```cpp
OnlineDynamicConnectivity<> f(4);
int a = f.link(0, 1);  // 0
int b = f.link(1, 2);  // 1
int c = f.link(2, 0);  // 2
f.cut(a);
f.connected(0, 1);     // true。2 を通ってつながっている
f.cut(1, 2);
f.connected(0, 1);     // false
f.size(0);             // 2
f.component_count();   // 3
```

クエリを先に全部読めるなら、[OfflineDynamicForest](OfflineDynamicForest.md) のほうがずっと速く動きます。この型は、前の答えで次の入力が決まるときや、対話式の問題で使います。辺を足すだけなら [UnionFind](../set/UnionFind.md) で足ります。

## 中身

Holm、de Lichtenberg、Thorup の段つきの全域森です。辺ごとに段を振り、段 $k$ の森には、段が $k$ 以上の木の辺を置きます。段 $k$ の森の木は $\lfloor N / 2^k \rfloor$ 頂点以下に保たれるので、段は $\log_2 N$ までしか上がりません。木の辺を切ったら、その辺の段から順に下がりながら、次の手順で代わりの辺を探します。

1. 段 $k$ の森で、切った片側の乱数の xor を見る。段ごとに、非木辺の両端の頂点へ辺ごとの 64 bit の乱数を xor で置いてあるので、両端が同じ側にある辺は打ち消えて、切った所を渡る段 $k$ の非木辺の乱数だけが残る。0 なら、この段には代わりの辺が無いので、次の段へ下がる。
2. 渡る辺が 1 本だけなら、xor はその辺の乱数そのものになる。乱数は辺の番号から 1 対 1 に作ってあるので、番号に戻して、その辺で継ぐ。
3. 2 本以上あるときは、小さい側の木の非木辺を 256 手まで読み、反対側へ出る辺が見つかれば、それで継ぐ。
4. 見つからなければ、小さい側の段 $k$ の木の辺を全部 1 段上げ、非木辺を 1 本ずつ調べる。反対側へ出ない辺は 1 段上げ、出る辺が見つかったら、それで継ぐ。

辺の段は下がらないので、手順 4 の手間は、辺 1 本あたり $\log_2 N$ 回までに収まります。手順 1 から 3 は決まった手数で終わります。

森は、木を Euler tour の列にして、splay 木で持ちます。部分木の頂点の数、印の数、乱数の xor は引き算で戻せるので、回転のときは差で直し、兄弟の節を読みません。`M = void` のとき、節は 32 byte です。上げる木の辺が多いときは、1 本ずつつながずに、上の段の木を列からまとめて組み直します。

## 正しさと計算量

- `link` と `cut` は償却 $O(\log^2 N)$、`connected`、`size(v)`、`get`、`set`、`prod`、`apply` は償却 $O(\log N)$ です。
- 記憶は、辺を足した回数を $m$ として $O(m + N \log N)$ です。段 1 から上は、使う段だけを作ります。
- 渡る辺が 2 本以上あるのに、その乱数の xor が偶然 0 か別の辺の乱数になると、答えを誤ります。確率は、木の辺を切るたびに $2^{-64}$ の (生きている辺の数) 倍ほどで、乱数の種は作るたびに変わります。

## 測った値

x64-gcc での、一番重いケースの時間です。直す前の版と今の Library (`mylib/data_structure/OnlineDynamicConnectivity.hpp`) は、同じ型の CPU で測った中の一番速い値を並べました。

| 問題 | CPU | この版 | 直す前 | 今の Library |
| --- | --- | --- | --- | --- |
| yosupo-dynamic-graph-vertex-add-component-sum | EPYC 9V45 | 284 ms | 2128 ms | 2450 ms |
| aoj-2893 | EPYC 9V45 | 172 ms | 2115 ms | 2718 ms |
| aoj-2235 | EPYC 9V74 | 11 ms | 116 ms | 141 ms |

同じ回に、全域森を Link-Cut Tree で持って代わりの辺を乱数の xor で判定する以前の版は、yosupo の問題が 428 ms でした。代わりの辺が遠くにある入力を集めた self-online-dc-worst では、この版が 5.9 ms、以前の版が 1212 ms です。以前の版は、この版より速い問題が無かったのでライブラリから外し、procon-judge に比較用の写し (old-neo-xor) を残しています。

直す前の版は、1 つの頂点に非木辺が集まると、1 回の操作に次数に比例する時間が掛かっていました。
