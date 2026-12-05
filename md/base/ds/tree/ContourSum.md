---
title: 木の距離区間の和 (点加算)
documentation_of: ../../neo/base/ds/tree/ContourSum.hpp
---

重心分解で、頂点の値の点加算と「p からの距離が l 以上 r 未満の頂点の値の和」を $O(\log^2 N)$ で答えます。

```cpp
template <class A> class ContourSum;
template <EdgeRange Es> ContourSum(int n, const Es& es);        // 辺の並びから。値はすべて ti()
template <EdgeRange Es> ContourSum(int n, const Es& es, const std::vector<T>& init);  // init[i] が頂点 i の初めの値
explicit ContourSum(const Tree& t);                    // 骨格 Tree から。値はすべて ti()
ContourSum(const Tree& t, const std::vector<T>& init); // 骨格 Tree と、頂点ごとの初めの値から
int size() const;
void add(int v, T x);              // 頂点 v の値に x を足す
T sum(int v, int l, int r) const;  // v からの距離が l 以上 r 未満の頂点の値の和
```

```cpp
using I64 = monoid::Additive<PlusTimes<long long>>;
ContourSum<I64> cs(n, edges, a);
cs.add(3, 5);
long long s = cs.sum(0, 2, 7);  // 頂点 0 から距離 2 以上 7 未満の頂点の値の和
```

値は可換群の struct A で受けます。`using T`、`static T ti()`、`static T op(T a, T b)`、`static T inv(T a)` と、可換であることを示す `using commute = void` を持たせます ([monoid](../../core/algebra/monoid.md) の `Additive` と [PlusTimes](../../core/algebra/PlusTimes.md) を通せば、`long long` や `ZMod<P>` をそのまま渡せます)。`op` の順を入れ替えてよいことを、可換の印で確かめています。

辺の列は、要素を構造化束縛で 2 つの端点に分けられる並びなら何でも渡せます ([EdgeRange](../graph/EdgeRange.md) で、`vector<Edge>`、`vector<std::array<int, 2>>`、`vector<std::pair<int, int>>` など)。森でも受けます (辺の数は n - 木の数)。重心分解は木ごとに回すので、v と同じ木の頂点だけが和に入ります。

骨格 [Tree](Tree.md) を受ける構築子では、隣接を組まず、骨格の親と子を借ります (Tree は作ったあとに捨ててよいです)。森でも同じように木ごとに回します。

## 中身

重心分解をして、p の重心木の祖先 $A_0, \ldots, A_k = p$ について、次の 2 種類の列を足し引きします。

- $f_i$ … 成分 $A_i$ の頂点を、$A_i$ からの距離で束ねた列
- $g_i$ … 成分 $A_i$ の頂点を、親の重心 $A_{i-1}$ からの距離で束ねた列 ($i \ge 1$)

和は、各段の $f_i$ の距離区間の和から $g_{i+1}$ の同じ区間の和を引いたものの総和です。$g_{i+1}$ は「$A_i$ から見て p 側の枝」を $A_i$ からの距離で並べた列なので、引くと枝の中だけが落ちます。各頂点は、その頂点を含む最も深い $A_i$ の 1 項だけが残り、そこでは $A_i$ が p とその頂点の重心木の LCA になるので、距離の式が正しくなります。

距離を圧縮した順位ではなく、そのまま Fenwick 木の添字にします。距離は 0 から成分の最大距離までしか出ないので配列が短く、区間の端は二分探索ではなく、距離を $[0, \text{最大距離} + 1]$ に切り詰めるだけで出ます。同じ距離の頂点は同じ枠に入りますが、和しか見ないので問題ありません。

頂点ごとの記録は、重心の番号、距離、g の添字を詰めた 12 byte の固定幅の配列にします。その重心の Fenwick 木の先頭と長さも記録に直接持つので、重心の番号から引く表を 1 回経由する分の演算が省けます。記録と Fenwick 木はそれぞれ 1 MB 以上なら 2 MB 境界に置き、Linux では huge page を頼んで触る前に用意させます ([alloc](../../core/util/alloc.md) の `AllocPopulate` で、`MADV_POPULATE_WRITE`)。記録には頂点ごとの枠のうち使わない所があり、触った所だけでは 2 MB のまとまりに畳めないためです。Fenwick 木は、まず普通の列に組んでから、使う大きさちょうどで確保し直して写します。reserve の枠を抱えたままだと、使わない所まで用意することになります。構築は $O(N \log N)$、加算と和は $O(\log^2 N)$、メモリは $O(N \log N)$ です。

重心分解の部分は、近傍の出し方 (辺の列から組んだ CSR と、骨格の親と子の 2 通り) と、成分ごとに回って重心と距離を出す `CentroidWalk` にまとめてあります。`ContourAdd` も同じものを持っていて、あとで `CentroidDecomposition` という別の部品に切り出す予定です。切り出すときは、`CentroidWalk` の visit (重心と、処理した成分の頂点・距離) を受ける口にします。

procon-judge の yosupo-vertex-add-range-contour-sum-on-tree ($N, Q \le 2 \times 10^5$) で、この形を提出 (`cs_dist_idx`) として参照解と比べました。x64-gcc (Xeon 6975P-C) の algo の最大と合計 (ms) です (run 47165121106)。

| 提出 | 最大 | 合計 |
| --- | ---: | ---: |
| `cs_dist_idx` (この型と同じ形) | 63.5 | 469.8 |
| 同じで huge page なし | 74.2 | 524.9 |
| 同じで記録を vector の vector に戻す | 92.7 | 650.8 |
| 参照解 | 267.8 | 2362.0 |

huge page と、記録を固定幅にすることの両方が効いています。記録は algo-notes の notes/tree-contour.md にあります。
