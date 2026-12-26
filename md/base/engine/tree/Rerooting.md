---
title: 全方位木 DP
documentation_of: ../../neo/base/engine/tree/Rerooting.hpp
---

木 (森でもよい) の頂点 v ごとに、v を根にしたときの v の値を $O(N)$ で求めます。関数の受け方は今の Library の Rerooting と同じで、木は辺の列で渡します。辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。

```cpp
template <class T> class Rerooting;
template <EdgeRange Es, class U, class PE, class OP, class PV>
Rerooting(int n, const Es& edges, const PE& put_edge, const OP& op, const U& ui, const PV& put_vertex);
template <EdgeRange Es, class U, class PE, class OP, class PV>
Rerooting(const Tree& tree, const Es& edges, const PE& put_edge, const OP& op, const U& ui, const PV& put_vertex);
const T& operator[](int v) const;           // v を根にしたときの v の値
const T* begin() const;                     // 頂点の順
const T* end() const;
const T& operator()(int root, int v) const;  // root を根にしたときの v の部分木の値
std::size_t size() const;
```

骨格 [Tree](../../ds/tree/Tree.md) をほかの道具と共有するときは、`Tree` を受ける 2 つ目のコンストラクタを使います。辺の列は、`Tree` を作ったのと同じ森の辺を同じ並び順で渡します (辺の番号は `edges` の添字です)。このコンストラクタは `Tree` から親と子の CSR を借りるので、隣接の CSR を組みません。`Tree` を HLD や LCA と共有すれば、木を 1 回作るだけで済みます。`Tree` を使わないときは 1 つ目のコンストラクタでかまいません (どちらも同じ答えを返します)。兄弟が隣り合う BFS の順に並べ直す段は、`Tree` を受けるコンストラクタでも自分で持ちます (`Tree` の `children` は位置の順で重い子が先であり、BFS ではありません)。

渡す関数は次の 3 つと、`op` の単位元 `ui` です。`op` は可換で結合的なものに限ります。`T` と `U` は既定のコンストラクタで作れる型にします。

| 関数 | 中身 |
| --- | --- |
| `put_edge(v, e, x) -> U` | 辺 e の向こうの部分木の値 x (型 T) を、v から見た寄与にする |
| `op(l, r) -> U` | 寄与をまとめる |
| `put_vertex(v, s) -> T` | v に集まった寄与 s から v の値を作る |

```cpp
// 頂点ごとの、木の中で最も遠い頂点までの辺の数
std::vector<std::array<int, 2>> edges(n - 1);
auto put_edge= [&](int, int, int d) { return d + 1; };
auto op= [](int l, int r) { return std::max(l, r); };
auto put_vertex= [](int, int d) { return d; };
Rerooting<int> dp(n, edges, put_edge, op, 0, put_vertex);
for(int x: dp) std::cout << x << '\n';
```

`dp(root, v)` は root と v が同じ木の頂点のときに使います。root が v の隣か内部の根なら $O(1)$ です。それ以外は、初めて呼んだときに $O(N)$ の前処理をし、そのあとは v の次数を d として $O(\log d)$ です。

## 中身

1 つ目のコンストラクタは隣接の CSR を組み、2 つ目のコンストラクタは `Tree` から親と子の CSR を借ります。2 つ目は辺の列を 1 回走り、子の頂点に親への辺の番号を置く配列を作ります。どちらも、根を全部先に置いて BFS した順に頂点を並べ直します。こうすると、どの頂点の子も隣り合う位置に並びます。

1. 下からの段は、位置の逆順に回ります。子の寄与を `put_edge` で作って `op` でまとめ、`put_vertex` で部分木の値を作ります。
2. 上からの段は、位置の順に回ります。頂点ごとに、親の側の寄与と、子の寄与の後ろからの積と前からの積を合わせて、子から見た親の側の値を作ります。

値の型が中で配列を持つときに備えて、子の寄与と後ろからの積は、使い終わった所から手放します。残るのは、`dp[v]` と、`dp(root, v)` のための 2 つの値の、頂点あたり 3 つです。

どちらの段も、配列を位置の順に読み書きします。`dp(root, v)` は、root が v の親か内部の根なら下からの段の値を、root が v の子ならその子から見た親の側の値を返します。それ以外は、内部の根で見た行きがけ順の番号を作っておき、root を含む v の子を兄弟の中から二分探索で探します。

procon-judge の yosupo-tree-path-composite-sum ($N \le 2 \times 10^5$、木を作るところから測る) で、作り方を 3 通り書き比べました。

| 作り方 | 最大 (Xeon 6975P-C、x64-gcc) |
| --- | --- |
| 隣接の CSR を組んで BFS する (この形) | 20.12 ms |
| 葉から剥がした順で回り、親の積を途中まで持つ | 22.68 ms |
| 葉から剥がして親を決め、子の CSR で BFS する | 25.63 ms |
| 今の Library の Rerooting | 67.04 ms |
| 和が引き算できることを使う、この問題に特化した形 | 17.88 ms |

記録は algo-notes の notes/tree-queries.md にあります。
