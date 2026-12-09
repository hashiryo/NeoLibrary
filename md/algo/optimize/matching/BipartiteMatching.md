---
title: 二部マッチング
documentation_of: ../../neo/algo/optimize/matching/BipartiteMatching.hpp
---

二部グラフの最大マッチングを求めます。最小点被覆、最大独立集合、最小辺被覆、Dulmage-Mendelsohn 分解も取り出せます。

```cpp
class BipartiteMatching;
template <EdgeRange Es>
BipartiteMatching(int l, int r, const Es& edges);
template <EdgeRange Es>
BipartiteMatching(const std::vector<int>& color, const Es& edges);
int size() const;
int mate(int v) const;
std::vector<int> matching() const;
std::vector<int> min_vertex_cover(std::vector<int> order = {});
std::vector<int> max_independent_set(std::vector<int> order = {});
std::vector<int> min_edge_cover() const;
std::pair<int, std::vector<int>> dulmage_mendelsohn();
int edge_kind(int i);
int vertex_kind(int v);
void make_lexicographic();
```

入口が 2 つあります。`BipartiteMatching(l, r, edges)` は、左の頂点 l 個と右の頂点 r 個と、辺 (左 a、右 b) の列を受けます。頂点は、左 a を a、右 b を l + b の番号で扱います。`BipartiteMatching(color, edges)` は、一般のグラフの辺の列と、2 色の塗り分け (`bipartite_coloring` で求める) を受けます。頂点は元の番号のまま扱い、色 0 の頂点を左、色 1 の頂点を右とします。辺の列はどちらの入口でも、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。色の列は `int` の列なので、辺の列とは取り違えません。辺はどちらの入口でも、渡した列の添字で扱います。多重辺があってもかまいません。

マッチングは構築の中で求めます。`size()` は最大マッチングの辺の数、`mate(v)` は頂点 v の相手 (いなければ -1) です。`matching()` は、最大マッチングに使う辺の番号を昇順に返します。

`make_lexicographic()` は、左の頂点 0, 1, ..., l - 1 の相手の列 (`mate`) が辞書順で最小になる最大マッチングに組み直します。左の頂点がすべて相手のいる最大マッチングがあるとき (完全マッチングがあるときなど) は、その中の辞書順最小になります。相手のいない左の頂点があるときは、その頂点は相手のいないままにします。手間は $O(l m)$ です。呼ぶと、Dulmage-Mendelsohn 分解などの覚えは捨てます。

`min_vertex_cover(order)` と `max_independent_set(order)` の `order` は頂点の順列で、前の頂点ほど被覆 (独立集合) に入れます。order の順で辞書順最小の解になり、返す頂点も order の順に並びます。省くと番号の順にします。`min_edge_cover()` は、最小辺被覆に使う辺の番号を昇順に返します。辺の無い頂点があれば空を返します。

`dulmage_mendelsohn()` は、ブロックの数 K と、頂点ごとのブロックの番号を返します。番号はトポロジカル順で、左 a と右 b を結ぶ辺があれば、a の番号は b の番号以下です。ブロック 0 は空いた右の頂点から交互路で届く頂点を集めたもので、その中の右の頂点はどれも空けられます。ブロック K - 1 は空いた左の頂点から届く頂点で、その中の左の頂点はどれも空けられます。この 2 つは空のこともあります。1 から K - 2 は残りの頂点の強連結成分で、どれも左と右の頂点の数が等しくなります。

`edge_kind(i)` は、辺 i がどの最大マッチングにも入らないなら 0、入るものと入らないものがあるなら 1、どの最大マッチングにも入るなら 2 を返します。`vertex_kind(v)` は、頂点 v がどの最大マッチングでも空いているなら 0 (辺が無い)、空くものと空かないものがあるなら 1、どの最大マッチングでも相手がいるなら 2 を返します。Dulmage-Mendelsohn 分解は、被覆、独立集合、分類のどれかを初めて聞かれたときに求めるので、マッチングだけを使うときには費用がかかりません。

## 中身

初期のマッチングは Karp-Sipser で作ります。空いている隣が 1 つだけになった頂点を先に組ませ、そういう頂点が無くなったら残りから 1 組を選ぶことを繰り返します。組ませるたびに、相手の頂点の隣をなめて空いている隣の数を減らします。空いている隣が 1 つだけで決まった頂点の側は、なめても数が減らないので省きます。そのあと push-relabel (double push) で仕上げます。右の頂点に、空いている右の頂点までの距離の下界を持たせ、空いている左の頂点を FIFO で取り出して、下界が最小の隣と組ませます。(L + R) / 2 回組ませるごとに、空いている右の頂点からの逆向きの BFS で、下界を正確な距離に直します。

渡された辺の列は写しません。持つのは左右の隣接の CSR と、左の CSR の並びに置いた辺の番号で、辺 1 本あたり 12 byte です。辺の番号から両端を引く `min_edge_cover()` と `edge_kind(i)` は、初めて呼んだときに辺の列を組み直します (辺 1 本あたり 8 byte 増えます)。2 MB 以上の配列は、Linux では 2 MB の区画 (huge page) で渡すよう OS に頼みます。OS は普段 4 KB の区画でメモリを渡し、プログラムが区画を初めて使うときに、そのつど割り込んで用意します。辺が数百万本あると、その手間が無視できません。

procon-judge の yosupo-bipartitematching ($L, R \le 10^5$、$M \le 2 \times 10^5$) で書き比べました。EPYC 9V74 の x64-gcc で、最も遅いケースが 44.6 ms でした。同じ回に、今の Library の bipartite_matching は 283 ms でした。

辺の多い易しい入力では、今の Library より少し遅くなります。cf-1630-f (左右 10 万頂点、辺 155 万本、最小パス被覆) では 42 ms で、今の Library は 36 ms でした (同じ CPU)。今の Library は左の CSR だけを組んで、貪欲と増加路の BFS で解きます。こちらは push-relabel のために右の CSR も組み、Karp-Sipser で辺を一通りなめる分が残ります。記録は algo-notes の notes/network-flow.md にあります。
