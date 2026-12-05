---
title: 木の距離区間の加算 (点の値)
documentation_of: ../../neo/base/ds/tree/ContourAdd.hpp
---

重心分解で、「p からの距離が l 以上 r 未満の頂点に x を足す」と「頂点 u の値を出す」を $O(\log^2 N)$ で答えます。クエリを先に全部受け取らず、1 つずつ順に処理するオンラインの形です。

```cpp
template <class A> class ContourAdd;
template <EdgeRange Es> ContourAdd(int n, const Es& es);        // 辺の並びから。値はすべて ti()
template <EdgeRange Es> ContourAdd(int n, const Es& es, const std::vector<T>& init);  // init[u] が頂点 u の初めの値
explicit ContourAdd(const Tree& t);                    // 骨格 Tree から。値はすべて ti()
ContourAdd(const Tree& t, const std::vector<T>& init); // 骨格 Tree と、頂点ごとの初めの値から
int size() const;
void add(int v, int l, int r, T x);  // v からの距離が l 以上 r 未満の頂点に x を足す
T get(int u) const;                  // 頂点 u の値
```

```cpp
using I64 = monoid::Additive<PlusTimes<long long>>;
ContourAdd<I64> ca(n, edges, a);
ca.add(0, 2, 7, 5);   // 頂点 0 から距離 2 以上 7 未満の頂点に 5 を足す
long long v = ca.get(3);
```

値は可換群の struct A で受けます。`using T`、`static T ti()`、`static T op(T a, T b)`、`static T inv(T a)` と、可換であることを示す `using commute = void` を持たせます ([monoid](../../core/algebra/monoid.md) の `Additive` と [PlusTimes](../../core/algebra/PlusTimes.md) を通せば、`long long` や `ZMod<P>` をそのまま渡せます)。`op` の順を入れ替えてよいことを、可換の印で確かめています。

辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。森でも受けます (辺の数は n - 木の数)。重心分解は木ごとに回すので、足した値が届くのは v と同じ木の頂点だけになります。

骨格 [Tree](Tree.md) を受ける構築子では、隣接を組まず、骨格の親と子を借ります (Tree は作ったあとに捨ててよいです)。森でも同じように木ごとに回します。

## 中身

重心 c ごとに、次の 2 種類の列を持ちます。列に要るのは区間加算と 1 点取得だけなので、差分の Fenwick 木で持ちます。

- 重心の列 … c の成分の頂点を、c からの距離で束ねた列
- 子成分の列 … c を取り除いてできる子成分ごとに、その頂点を c からの距離で束ねた列

加算は p の重心祖先 c を順に回ります。d を dist(p, c) とします。重心の列の l - d 以上 r - d 未満の距離に x を足し、p を含む子成分の列の同じ範囲に -x を足します。取得は p の重心祖先 c を回り、両方の列の添字 dist(p, c) を足します。子成分の列には -x が入っているので、符号はそのままでよいです。足した x が残るのは、重心木で p と u の LCA が c のところだけで、そこでは実際の道が c を通るので $dist(p, u) = dist(p, c) + dist(c, u)$ になります。c より上では u が p と同じ子成分に入るので、$+x$ と $-x$ が同じ距離で打ち消し合います。

記録は、1 段ぶんの (Fenwick 木の先頭, 長さ, 距離) を頂点ごとの固定幅の配列に直接詰めます。列の番号から長さと先頭を引く表を 2 本経由すると、段ごとの従属した読み込みが 4 回になりますが、直接詰めると 1 回で済みます。記録と Fenwick 木はそれぞれ 1 MB 以上なら 2 MB 境界に置き、Linux では huge page を頼んで触る前に用意させます ([alloc](../../core/util/alloc.md) の `AllocPopulate` で、`MADV_POPULATE_WRITE`)。記録には頂点ごとの枠のうち使わない所があり、触った所だけでは 2 MB のまとまりに畳めないためです。Fenwick 木は、まず普通の列に組んでから、使う大きさちょうどで確保し直して写します。reserve の枠を抱えたままだと、使わない所まで用意することになります。構築は $O(N \log N)$、加算と取得は $O(\log^2 N)$、メモリは $O(N \log N)$ です。

重心分解の部分は、近傍の出し方 (辺の列から組んだ CSR と、骨格の親と子の 2 通り) と、成分ごとに回って重心と距離を出す `CentroidWalk` にまとめてあります。中身は `ContourSum` の同じ名前のものと同じで、あとで `CentroidDecomposition` という別の部品に切り出す予定です。切り出すときは、`CentroidWalk` の visit (重心と、処理した成分の頂点・距離) を受ける口にします。

procon-judge の yosupo-vertex-get-range-contour-add-on-tree ($N, Q \le 2 \times 10^5$) で、この形を提出 (`ca_pack`) として参照解と比べました。x64-gcc (Xeon 6975P-C) の algo の最大と合計 (ms) です (run 47165121106)。

| 提出 | 最大 | 合計 |
| --- | ---: | ---: |
| `ca_pack` (この型と同じ形) | 63.3 | 510.0 |
| 参照解 | 70.8 | 553.9 |
| `ca_pack` で huge page なし | 69.0 | 570.9 |
| 全クエリを先に列へ振り分けてから列ごとに流す形 (`ca_offline`。クエリを先に受け取る前提) | 41.3 | 382.8 |

オンラインの形は、記録を詰めても参照解とほぼ同じ速さです。全クエリを先に受け取る形はもっと速いですが、クエリをまたいでまとめて処理する口はライブラリに置いていません。記録は algo-notes の notes/tree-contour.md にあります。
