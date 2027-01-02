---
title: 静的な top tree
documentation_of: ../../neo/base/engine/tree/StaticTopTree.hpp
---

根を固定した木の、形が変わらないあいだ何度も頂点や辺の値を書き換えて木全体の DP を聞くための道具です。木を HLD の重い道と軽い辺で分解し、重い道を compress、同じ頂点にぶら下がる軽い子の部分木を rake でまとめて、深さ $O(\log N)$ の二分木に組み直します。各節はクラスタ (木の連結な一部分) の要約を持ち、頂点の値や辺の値を書き換えたあと `update(v)` で根までの節を作り直すと、木全体の DP が $O(\log N)$ で取り直せます。関数の受け方は [全方位木 DP](Rerooting.md) と同じくコンストラクタに渡します。根を問いごとに選ぶ版 `StaticTopTreeReroot` も同じヘッダにあります。

```cpp
template <class Path, class Point, class VF, class CF, class RF, class EF, class AF>
class StaticTopTree;

// 型は Path と Point を明示し、関数の型は引数から決める
auto stt = make_static_top_tree<Path, Point>(n, edges, root, vertex, compress, rake, add_edge, add_vertex, tip);
auto stt = make_static_top_tree<Path, Point>(t, vertex, compress, rake, add_edge, add_vertex, tip);  // 骨格 Tree から
void update(int v);          // v の頂点クラスタから根までを作り直す
const Path& root() const;    // 木全体の道のクラスタ
std::size_t size() const;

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

木は辺の列か骨格 [Tree](../../ds/tree/Tree.md) で渡します。辺の列は [EdgeRange](../../core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` などです。木は $N - 1$ 本の辺を持つ 1 本の木に限ります。森は受けず、コンストラクタの `assert` で止まります (森は [Rerooting](Rerooting.md) の側です)。

- 辺の列を渡す形は、(n, edges, root) を受け、根を `root` にします。中で骨格を組んで同じ組み立てを使い、値の配列を確保する前に骨格を手放すので、構築のメモリの山は Tree を渡すときと同じです。
- Tree を渡す形は、根を骨格の根 (位置 0) にします。別の根にしたいときは、その根で骨格を作り直してください。親、行きがけ順、部分木の大きさ、重い子、子の列は骨格から借ります。

渡す関数は次の 5 つと、`rake` の単位元 `tip` です。

| 関数 | 中身 |
| --- | --- |
| `vertex(v) -> Path` | 子を持たない頂点 v だけの道のクラスタ |
| `add_vertex(p, v) -> Path` | 軽い子の点クラスタ p と頂点 v の道のクラスタ。v が子を持てば必ず呼ばれ、軽い子が無いときの p は `tip` |
| `compress(up, down) -> Path` | 上下に連なる 2 つの道のクラスタ (up が根の側) |
| `rake(l, r) -> Point` | 同じ頂点にぶら下がる 2 つの点クラスタ。可換なことにします |
| `add_edge(p, v) -> Point` | 軽い子 v の道のクラスタ p を、親から見た点クラスタにする。辺 v の関数は p に入れておきます |

`vertex` が呼ばれるのは子を持たない頂点だけなので、葉だけ値の形が違う問題 (ABC351 G の $f(v) = A_v$) は、ここに葉の値を書けます。子を持つ頂点は `add_vertex` で、軽い子が無くても呼ばれます。

## 例: ABC351 G (Hash on Tree)

$f(v) = A_v + \prod_{c \in C(v)} f(c)$ (葉は $f(v) = A_v$) を、重い道に沿った 1 次関数の合成にします。

```cpp
struct Path { Z a, b; };   // 上端の値 = a x + b。x は道の下端の重い子から入る値
using Point = Z;           // 軽い子の f の積

auto vertex = [&](int v) { return Path{Z(0), A[v]}; };           // 葉は下の値を使わない
auto add_vertex = [&](const Point& p, int v) { return Path{p, A[v]}; };
auto compress = [](const Path& up, const Path& down) { return Path{up.a * down.a, up.a * down.b + up.b}; };
auto rake = [](const Point& l, const Point& r) { return l * r; };
auto add_edge = [](const Path& p, int) { return p.a + p.b; };     // 道の下端は x = 1 で評す
auto stt = make_static_top_tree<Path, Point>(n, edges, 0, vertex, compress, rake, add_edge, add_vertex, Point(1));

A[v] = x, stt.update(v);
Z ans = stt.root().a + stt.root().b;
```

道の下端は、重い子が無いときの空の積 $x = 1$ で評すと、その道の上端の $f$ になります。軽い子は `add_edge` で $x = 1$ を入れた値 (その部分木の $f$) にしてから `rake` で積にします。1 問 $O((N + Q) \log N)$ です。

## ほかの問題の載せ方

Library Checker の point_set_tree_path_composite_sum_fixed_root では、道のクラスタの要約を 4 つの値 $(a, b, sp, sq)$ で持ちます。

- 上端の親から入る 1 次関数を $(p, q)$ とすると、下端の 1 次関数は $(a p, b p + q)$ になる。
- クラスタの内側の和は $p\,sp + q\,sq$ になる。
- 頂点クラスタは親への辺を自分の値に含める。軽い子の点クラスタは和の係数だけを持つ。
- 木全体の和は、根のクラスタの $sp$ になる。

## 中身

1. 骨格 `Tree` から親、行きがけ順の位置、部分木の大きさ、重い子、子の列を借り、根は骨格の根にする。辺の列を渡したときは、中で `Tree` を組んでから同じ組み立てに入り、クラスタの木を組み終えたら値の配列を確保する前に `Tree` を手放す。
2. 節の配列は、節の数 $2N - 1 + L - M$ を先に数えて 1 回で確保する ($L$ は軽い子の数、$M$ は軽い子を持つ頂点の数)。数えた数と実際に作った節の数が一致することを、構築の最後の `assert` で確かめる。
3. 位置の逆順に回り、頂点ごとに軽い子の道のクラスタを `add_edge` で点にして `rake` でまとめ、`add_vertex` で頂点を足す (`vertex` は葉だけ)。道の上端では、その道の頂点クラスタを `compress` でまとめる。
4. どちらのまとめも、部分木の大きさを重みにした平衡二分木にする (累積の重みが半分を超える所で 2 つに分ける)。クラスタの二分木の深さは $O(\log N)$ になる。
5. `update(v)` は v の頂点クラスタから親をたどって根まで、節の種類に応じて子から作り直す。

節の数の式は、頂点ごとの `vertex` か `add_vertex` が $N$ 個、軽い子ごとの `add_edge` が $L$ 個、重い道の `compress` が $N - 1 - L$ 個、`rake` が $L - M$ 個になることから出ます。先に数えずに `std::vector` を倍々で伸ばすと、伸ばす途中の写しが構築のメモリの山になります。

構築も update も再帰で深くしません。道の形の $N = 5 \times 10^5$ で構築と 10 万回の update を通し、クラスタの木の深さは 20 でした。

## 形を公開する口

自分で DP のループを書きたいときのために、クラスタの二分木も公開しています。

```cpp
enum class NodeType { vertex, add_vertex, compress, rake, add_edge };
int node_count() const;
int root_node() const;
NodeType node_type(int k) const;
int left(int k) const;    // 子。無ければ -1
int right(int k) const;
int parent(int k) const;  // 根は -1
int node_vertex(int k) const;   // vertex / add_vertex は頂点、add_edge は軽い子の頂点、ほかは -1
int vertex_node(int v) const;   // 頂点 v の頂点クラスタ
const Path& path_value(int k) const;
const Point& point_value(int k) const;
const Point& tip() const;
```

節は子より先に作られるので、番号の小さい順に `path_value` と `point_value` を読むと下から初期化できます。

## 根を問いごとに変える版 (StaticTopTreeReroot)

根を問いごとに選ぶ版です。木の形と値の書き換えは `StaticTopTree` と同じで、`root_at(v)` が「v を根にした木全体の DP」を $O(\log N)$ で作ります。各節が両向きの要約を持ち、更新は `update(v)` です。木の受け方は `StaticTopTree` と同じく辺の列か骨格 [Tree](../../ds/tree/Tree.md) で渡します。森は受けず、コンストラクタの `assert` で止まります。Tree を渡す形の根は骨格の根 (位置 0) です。辺の列で渡したときの骨格は、値の配列を確保する前に手放します。節の配列は、根を固定した版と同じく節の数を先に数えて 1 回で確保します (式は上の「中身」に書いています)。

### 外向きの要約

`StaticTopTree` の 5 つの関数は、上から入る分 (up) と下から入る分 (down) の両方を埋めるように書きます。道のクラスタの 1 次関数の合成は、向きで順序が変わるので 2 組持ちます (上から順の合成と下から順の合成)。和の係数も 2 組です。点クラスタの和はどちらの向きでも同じ関数です。

### 内向きの要約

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

### 全方位木 DP との違い

[Rerooting](Rerooting.md) は、木を 1 回だけ読んで全頂点を根にしたときの値をまとめて求めます。値の書き換えは扱いません。この版は形の決まった木を持ち、書き換えのたびに、どの根についても $O(\log N)$ で取り直せます。

## 全方位木 DP と自己調整 top tree との違い

- [Rerooting](Rerooting.md) は、木を 1 回だけ読んで全頂点を根にしたときの値をまとめて求めます。値の書き換えは扱いません。StaticTopTree は形の決まった木を持ち、書き換えのたびに木全体の DP を $O(\log N)$ で取り直します。
- [TopTree](../../ds/tree/TopTree.md) は辺の切り貼りもできる自己調整の top tree です。形が変わらないなら、こちら (静的) のほうが構築が速く、1 回の更新も軽くなります。yosupo/point-set-tree-path-composite-sum では、自己調整の TopTree を使った提出より静的な top tree の写しが手元で 2〜4 倍速かったので、根が問いごとに変わる版 (StaticTopTreeReroot) を用意しました。
