---
title: 補助木
documentation_of: ../../neo/base/ds/tree/AuxiliaryTree.hpp
---

骨格 [Tree](Tree.md) と $O(1)$ の [LCA](LCA.md) を受け、頂点の集合を渡すたびに、その集合と、集合の 2 頂点ずつの LCA を足した木 (補助木、virtual tree) を返します。集合の頂点だけを見る DP を、木全体ではなく補助木の上で回せます。補助木の頂点は入力の集合の大きさ $k$ に対して $2k - 1$ 個以下で、集合の頂点はすべて残り、集合に無い頂点は LCA として足したものだけです。

```cpp
explicit AuxiliaryTree(const Tree& t, const LCA& lca);  // t は lca を組んだ木
AuxiliaryTree::Result build(std::span<const int> vs);            // 順不同。重複してよい。O(k log k)
AuxiliaryTree::Result build_presorted(std::span<const int> vs);  // 骨格の位置の昇順。重複してよい。O(k)
```

`Result` のメンバは次の 3 つです。

| メンバ | 中身 |
| --- | --- |
| `vertices` | 補助木の頂点を骨格の位置の順に並べたもの。骨格の位置は行きがけ順なので、これは補助木の行きがけ順と同じ |
| `parent` | `vertices[i]` の補助木での親の添字。補助木の根は −1 |
| `terminal` | `vertices[i]` が入力の何番目の頂点か。LCA で足した頂点は −1 |

`vertices` は骨格の位置の順なので、添字の大きい方から回れば子が親より先に来ます。補助木の辺 u → v は骨格の道なので、辺の長さは `t.depth(v) - t.depth(u)` で引けます。

```cpp
AuxiliaryTree at(t, lca);
auto r = at.build_presorted(vertices_in_position_order);
// 位置の大きい方から DP する (子が先)
for (int i = int(r.size()) - 1; i >= 0; --i) {
  // r.vertices[i] と r.parent[i] を使う。r.terminal[i] >= 0 なら入力の頂点
}
```

入力の頂点は骨格の 1 つの木の頂点であること (別の木の頂点を混ぜると `assert` で止まります)。$k = 0$ なら空、$k = 1$ ならその頂点 1 個 (親は −1) を返します。`build_presorted` は、位置が昇順に並んでいることを `assert` で確かめます。

作業の配列は呼び出しをまたいで使い回します。返す範囲は、このオブジェクトが生きていて、次に `build` か `build_presorted` を呼ぶまで有効です。再帰しません。

## 使い方の例

procon-judge の atcoder-abc340-g (Leaf Color) は、色ごとに補助木を作って DP します。色 c の頂点の集合 $S_c$ の補助木を組み、各頂点 v で「v を上端にして、葉がすべて色 c の連結な頂点集合」を数えます。

```cpp
// 色 c の頂点を骨格の位置の順に集めておく (位置の順に色へ配ると O(N) で作れる)
auto r = at.build_presorted(colored_vertices[c]);
std::vector<unsigned> g(r.size(), 1), s(r.size(), 0);
for (int i = int(r.size()) - 1; i >= 0; --i) {
  const bool marked = color[r.vertices[i]] == c;
  // g[i] は子の枝の選び方の積、s[i] は「ちょうど 1 本の枝を取る」選び方の和
  // 上端が i の集合は、i が色 c なら g[i] - 1、そうでなければ g[i] - 1 - s[i] (枝 1 本では上端も葉になる)
  if (r.parent[i] >= 0) { /* g, s を親へ配る */ }
}
```

## 中身

`build` は、入力の頂点とその添字を 1 語に詰めて位置で整列し、同じ頂点を落とし、隣り合う終端の LCA を取って位置で整列し、2 つの列を位置の順に併合してから、祖先のスタックで親を決めます。2 頂点ずつの LCA は隣り合う終端の LCA にすべて現れるので、これで集合は LCA で閉じます。スタックには、位置の順に見たときにまだ閉じていない祖先だけが残るので、スタックの上 (最初に祖先でなくなった所まで落としたあとの上) が補助木の親になります。

`build_presorted` は、整列済みなら LCA を 1 つずつ取りながらスタックで組み立てられることを使って $O(k)$ で組みます。集合が LCA で閉じていれば (LCA を足さなければ)、作った順がそのまま骨格の位置の順になるので、そのまま返します。LCA を足したときは、同じ親の子は作った順がそのまま位置の順になるので、作った順に 1 回なぞって「最後の子」と「前の兄弟」の逆向きのつながりを作り、行きがけ順に回して出力を位置の順に直します。骨格の位置の順の集合は、位置の順に頂点を色へ配れば $O(N)$ で作れるので、色ごとに補助木を組む形ではこちらが使えます。

## 確かめたこと

- `build` の出力を、集合の頂点のすべての組の LCA を足した素朴な木 (procon-judge の `problems/_shared/tree/` の `BruteTree` で親と深さを出し、tin の順にスタックで組む) と比べました。形 7 種と付け直し、$n = 1$ から 80、集合の大きさ 0、1、2、全頂点、乱択、同じ頂点の重複、根を含む・含まないで、27 万 2216 組が一致しました。`build_presorted` は `build` と同じ頂点・同じ親を返します。ASan と UBSan を付けた回も通っています。
- procon-judge の atcoder-abc340-g ($N \le 2 \times 10^5$、24 ケース) に、この型で解く提出 (`lib-neo.cpp`) と、補助木を手書きした提出 (`hand.cpp`) を置きました。手元 (Apple M2 Max、Apple clang、`pj run --env local`、1 本ずつ) の 24 ケースはどちらも AC で、最大と合計 (ms) は次のとおりです。

| 提出 | 最大 | 合計 | メモリ MB |
| --- | ---: | ---: | ---: |
| lib-neo.cpp (この型、`build_presorted`、色へ位置の順に配る。3 回の交互の最小) | 70 | 965 | 29.5 |
| hand.cpp (手書きの補助木、二分探索の LCA、色ごとに整列) | 196 | 1988 | 40.3 |

手元の差には、補助木の組み方のほか、LCA の形 (O(1) と二分探索) と、色への配り方 (位置の順に配る 1 回と、色ごとの整列) も入っています。CI の x64-gcc の値は、procon-judge の順位表で見ます。
