---
title: 根を問いごとに変える静的な top tree
documentation_of: ../../neo/base/engine/tree/StaticTopTreeReroot.hpp
---

[静的な top tree](StaticTopTree.md) の、根を問いごとに選ぶ版です。木の形と値の書き換えは同じで、`root_at(v)` が「v を根にした木全体の DP」を $O(\log N)$ で作ります。各節が両向きの要約を持ち、更新は `update(v)` です。

```cpp
template <class Path, class Point, class RootedPath, class RootedPoint, class VF, class CF, class RF, class EF, class AF,
          class RVF, class AVF, class CRF, class RRF, class EARF>
class StaticTopTreeReroot;

auto stt = make_static_top_tree_reroot<Path, Point, RootedPath, RootedPoint>(
    n, edges, root,
    vertex, compress, rake, add_edge, add_vertex,            // StaticTopTree と同じ 5 つ。両向きを埋める
    rooted_vertex, add_vertex_rooted, compress_rooted, rake_rooted, add_edge_rooted, tip);
RootedPath all = stt.root_at(v);
void update(int v);
```

木は [静的な top tree](StaticTopTree.md) と同じく、辺の列か骨格 [Tree](../../ds/tree/Tree.md) で渡します。森は受けず、コンストラクタの `assert` で止まります。Tree を渡す形の根は骨格の根 (位置 0) です。辺の列で渡したときの骨格は、値の配列を確保する前に手放します。節の配列は、根を固定した版と同じく節の数を先に数えて 1 回で確保します (式は [静的な top tree](StaticTopTree.md) の中身に書いています)。

## 外向きの要約

StaticTopTree の 5 つの関数は、上から入る分 (up) と下から入る分 (down) の両方を埋めるように書きます。道のクラスタの 1 次関数の合成は、向きで順序が変わるので 2 組持ちます (上から順の合成と下から順の合成)。和の係数も 2 組です。点クラスタの和はどちらの向きでも同じ関数です。

## 内向きの要約

残りの 5 つは、根がクラスタの内側にあるときの要約 (内向きの要約) を作る関数です。内向きの要約は、外向きの境界の 1 次関数と、内側の和を持ちます。道は境界が 2 つ (上端の親と下端) あるので `RootedPath` は 4 つの係数と和、点は 1 つなので `RootedPoint` は 2 つの係数と和です。

| 関数 | 中身 |
| --- | --- |
| `rooted_vertex(light, v) -> RootedPath` | 頂点 v の頂点クラスタを、v を根にして見た要約 |
| `add_vertex_rooted(p, v) -> RootedPath` | 内側が根のとき、軽い子の点 p に頂点 v を足す |
| `compress_rooted(acc, sib, acc_is_up) -> RootedPath` | acc が根を含む子のとき、兄弟 sib を足す。acc が上か下かを第 3 引数で受ける |
| `rake_rooted(acc, sib) -> RootedPoint` | 点クラスタ acc に兄弟 sib を足す |
| `add_edge_rooted(acc, v) -> RootedPoint` | 軽い子 v の道クラスタ acc を、親から見た点にする |

`root_at(v)` は、v の頂点クラスタから親をたどり、compress では兄弟の外向きの要約 (acc が上なら兄弟の up、下なら down) を、rake では兄弟の点の和を、add_vertex では頂点の値を足します。どの節でも外向きの要約を読むだけなので、木を書き換えずに $O(\log N)$ で終わります。

Library Checker の point_set_tree_path_composite_sum では、道のクラスタに 8 つの値を持たせます。

- 上から順の合成を $(a_u, b_u)$ とし、下から順の合成を $(a_d, b_d)$ とする。
- 上端の親から入る 1 次関数は $(p, q)$ です。そのとき、下端の位置は $(p\,a_u, p\,b_u + q)$ になります。
- 和の係数は、上から入る分が $(sp_u, sq_u)$ で、下から入る分が $(sp_d, sq_d)$ です。

内向きの要約は 3 つの値を持ちます。上端の親の位置の 1 次関数 $(at, bt)$ と、下端の位置の 1 次関数 $(ab, bb)$ と、内側の和です。`compress_rooted` は、acc が上なら兄弟の up の係数で下端の位置を進め、acc が下なら兄弟の down の係数で上端の親の位置を進めます。この問題の提出は、根を問いごとに変える版で 26 ケースを手元で AC にしました。

## ファイルを分けている理由

根を固定した版だけを使う提出が、この版の変更で測り直されないように、別のヘッダにしています。このヘッダは [StaticTopTree.hpp](StaticTopTree.md) を読みます。逆向きの依存はないので、StaticTopTree.hpp を変えたときは、この版を使う提出も測り直しになります。

## 全方位木 DP との違い

[Rerooting](Rerooting.md) は、木を 1 回だけ読んで全頂点を根にしたときの値をまとめて求めます。値の書き換えは扱いません。この版は形の決まった木を持ち、書き換えのたびに、どの根についても $O(\log N)$ で取り直せます。
