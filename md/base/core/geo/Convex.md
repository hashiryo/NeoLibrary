---
title: 凸多角形
documentation_of: ../../neo/base/core/geo/Convex.hpp
---

凸多角形を作り、直径・最遠点対・半平面での切断と、点の位置・方向の内積の最大・外の点からの接線の O(log n) の問い合わせを置きます。

```cpp
template <class K> struct Convex : Polygon<K> {
  Convex();
  Convex(std::vector<Point<K>> ps, bool strict = true);
  std::pair<Point<K>, Point<K>> farthest_pair() const;
  long double diameter() const;
  Convex cut(const Line<K>& l, int side = 1) const;
  Convex cut(K a, K b, K c, int side = 1) const;
  int where(const Point<K>& p) const;                    // +1: 内, 0: 周上, -1: 外
  int extreme_vertex(const Point<K>& d) const;           // d との内積が最大の頂点の番号
  std::pair<int, int> tangent(const Point<K>& p) const;  // 外の点からの接点の番号の組
};
template <class K> std::pair<Point<K>, Point<K>> farthest_pair(const std::vector<Point<K>>& ps);
```

`Convex(ps, strict)` は点の集合の凸包を作ります。`strict` が `true` なら内角 180 度の点を頂点から外し、`false` なら辺上の点も頂点として残します。頂点は反時計回りです。

面積が正のとき、頂点 0 は角 (一直線に並んだ頂点の並びの途中でない頂点) です。構築子は辞書順の最小の頂点から始まり、`cut` は頂点 0 が残ればそこから始まり、`Affine` は鏡映を含む写像でも頂点 0 の像を頂点 0 に残したまま後ろの並びだけを逆にするので、この約束は保たれます。`where` はこの約束を使います。

`farthest_pair` は最も遠い 2 頂点を回転カリパスで返し、`diameter` はその距離です。`cut(l, side)` は直線 `l` で切った凸多角形を返します。`side` が正なら左側、負なら右側との共通部分です。

## 問い合わせ

`where` は `Polygon::where` と同じく、内なら $+1$、周上なら $0$、外なら $-1$ を返します。`Convex` では、頂点 0 から見た扇形の角を二分探索する版が親の O(n) の版を隠します。頂点が 0、1、2 個のときと面積が 0 のときは親の版に回るので、そのときだけ O(n) です。空の凸多角形では $-1$ を返します。

`extreme_vertex(d)` は `d` との内積が最大の頂点の番号を返します。$f(i)=\mathrm{dot}(v_i,d)$ は円環の上で単峰な列になるので、[周期数列の極値探索](../../util/periodic_search.md) で最大を探します。同じ値の頂点が続くとき (辺が `d` と直交するときや `strict = false` で辺の上に頂点があるとき) は、反時計回りの並びで先頭の頂点を返します。`d` が零ベクトルのときはすべての値が同じなので 0 を返し、頂点が空なら $-1$ です。

中では $(\mathrm{dot}(v_i,d),\mathrm{dot}(v_i,r))$ を辞書式に比べます。$r=(d_y,-d_x)$ は `d` を時計回りに 90 度回した向きで、`d` を $r$ の側へわずかに傾けたのと同じです。相異なる頂点の値は相異なり、円環の上で狭義の単峰になるので、同じ値の並びのうち反時計回りで先頭の頂点が最大になります。

`tangent(p)` は外の点 `p` から引いた 2 本の接線の接点の番号を小さい順に返します。接線が辺に重なるとき (点が辺の延長線上にあるとき) は、重なった辺の両端のうち反時計回りの並びで先頭の頂点を選びます。`p` が内か周上のときと、頂点が 3 個未満か面積が 0 のときは $\{-1,-1\}$ を返します。2 本の接線は、`p` から見た頂点の向きの最小と最大なので、同じ周期数列の探索を外積の比較で使います。`p` から見た向きが同じ (点と一直線の) 頂点は、`p` から近いほうを小さいとします。最小の側では `p` に近い頂点、最大の側では `p` から遠い頂点が選ばれ、どちらも重なった辺の両端のうち反時計回りの並びで先頭の頂点になります。

3 つの問い合わせはどれも O(log n) です。同じ値の並びが長くても、`extreme_vertex` と `tangent` は端の頂点を O(1) で選びます。`where` (と、中で `where` を呼ぶ `tangent`) は、点が頂点 0 から見て同じ角の頂点の並び (辺が射線に重なるとき) の上にあるとき、その並びの両端の 2 頂点の距離で周の範囲を決めるので、並びの長さによらず O(log n) です。

## 使い方

```cpp
// 点の位置。Polygon::where と同じ約束。
int s = cv.where(p);  // +1: 内, 0: 周上, -1: 外

// 方向 d にいちばん遠い頂点
int k = cv.extreme_vertex(d);

// 外の点 p からの接点 (小さい順)
auto [l, r] = cv.tangent(p);
```

## 注意

- 座標が $10^9$ のとき、外積は $8\cdot 10^{18}$ に達します。整数の型は `wide_t` を通して exact に比べます。
- 浮動小数の型では、`sgn` が EPS で 0 と比べます。座標が大きいときは、境界の近くの点の判定が丸めの影響を受けます。
- 浮動小数の型では、`sgn` の EPS (絶対値 $10^{-9}$) が効くほど小さい座標や細い角で、`where` の答えが `Polygon::where` と食い違いうることがあります。
- 面積が 0 の多角形 (鏡映や、行列式が 0 の写像で潰れたもの) では、3 つの問い合わせは退化した多角形として答えます。`where` は親の O(n) の版に回り、`tangent` は $\{-1,-1\}$ です。`extreme_vertex` は内積が最大の頂点を返しますが、すべての頂点の値が同じときは `r` の側の端の頂点になります。
