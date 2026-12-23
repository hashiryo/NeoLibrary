---
title: 三角形の列挙
documentation_of: ../../neo/algo/count/graph/triangles.hpp
---

単純無向グラフの三角形を 1 つずつ渡します。

```cpp
template <EdgeRange Es, class F>
void for_each_triangle(int n, const Es& es, const F& f);
```

頂点は 0 から n - 1 の番号で、`es` は辺 (u, v) の列です。要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../../../base/core/graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。多重辺と自己ループは無い前提です。三角形 (3 頂点の組) ごとに f をちょうど 1 回呼びます。f に渡すのは入力の頂点の番号です。呼ぶ順は、内部で頂点を (次数, 番号) の順位に並べたときの順位で決まります。まず順位が最大の頂点 c の昇順に回り、c へ入る辺の相手 a の昇順、a から出る辺の相手 b の昇順に呼びます。どの三角形も、呼ばれるときは a < b < c の順位になっています。値や重みは持ちません。和などは f の中で足します。

## 中身

行き先の多い頂点 (出次数が 4 · ceil(n / 64) を超える頂点) だけ、行き先を bitset で持ちます。c の回では、まず c へ入る辺の相手 a を印の配列に置きます。重い a の走査の手間が bitset の下ごしらえに見合えば、c へ入る辺の bitset も作ります。a と c の共通の行き先は、a の bitset と c へ入る辺の bitset の AND の popcount で大きさを見てから、bit を拾うか、短い方の列 (c へ入る辺か a から出る辺) を走査して membership を引くかを選びます。まばらなグラフでは印の配列の走査だけになります。前処理 (次数の順位、CSR、bitset) も 1 回の呼び出しの中で行います。頂点は次数で数え上げソートし、辺の列は大きい方の端点でまとめてから配り直して作るので、比較で並べ替える手間はありません。

手間は最悪で O(N + M · ceil(N / 64) + M√M) です。M · ceil(N / 64) は重い頂点の bitset の AND の分です。M√M は短い方の列の走査の分で、次数の順に並べているので Σ min(次数) が M√M で抑えられます。

列挙の中身は、procon-judge の yosupo-enumerate-triangles ($N, M \le 10^5$) で書き比べた bitset_hybrid の提出を写したものです。提出は前処理を構築 (計測区間の外) で済ませますが、この関数は前処理も 1 回の呼び出しに入ります。f は三角形の数だけ呼ばれるので、ヘッダは呼ぶ側のループに展開させます (always_inline)。
