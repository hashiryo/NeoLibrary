---
title: パワーダイアグラム
documentation_of: ../../neo/algo/compute/geo/power_diagram.hpp
---

点 $p_i$ と重み $w_i$ から、パワーダイアグラム (重み付きの Voronoi 図) のセルを求めます。浮動小数の入力の版は $O(N^2 \log N)$、整数の入力の版は期待 $O(N \log N)$ です。

```cpp
template <class R> std::vector<Convex<R>> power_diagram(const std::vector<Point<R>>& ps, const std::vector<R>& ws, const Convex<R>& box);
template <class K, class R> std::vector<Convex<R>> power_diagram(const std::vector<Point<K>>& ps, const std::vector<K>& ws, const Convex<R>& box);
template <class K> std::vector<std::pair<int, int>> regular_triangulation_edges(const std::vector<Point<K>>& ps, const std::vector<K>& ws);
```

1 つ目の `power_diagram` は浮動小数の入力の版で、`R` は浮動小数です。2 つ目は整数の入力の版で、`K` は符号付き整数 (`long long` 以下の幅)、`R` は浮動小数です。どちらも同じ名前で、引数の型で選ばれます。`regular_triangulation_edges` は整数の入力の版と同じ持ち上げを使い、regular triangulation の辺を整数の添字の組で返します。

点 $p_i$ のセルは、$\lvert x - p_i\rvert^2 - w_i$ (power 距離) がすべての点の中で最小になる点の集合を `box` で切った凸多角形です。

$$ V_i = \{ x : \lvert x - p_i\rvert^2 - w_i \le \lvert x - p_j\rvert^2 - w_j \ (\text{すべての } j) \} \cap \text{box} $$

返すのは入力の添字の順に並んだ `Convex<R>` の列で、セルは反時計回りです。セルが空の点 (隠れた点) には空の `Convex<R>` が入ります。`R` は浮動小数で、`long double` を勧めます。`box` は有界な凸多角形で、頂点が 3 個未満か面積が 0 のときは、すべてのセルが空で返ります。`box` の辺もセルを切る半平面として使います。整数の入力の版は、返すセルの型と退化の約束を浮動小数の版と同じにします。

重みがすべて 0 なら、power 距離は普通の距離の 2 乗なので、セルは Voronoi 図のセルになります。Voronoi 図は別の名前を作らず、同じ `power_diagram` を重み 0 で呼びます。円の重みは $w_i = r_i^2$ です。

## 双対と 1 次元

点を $(p_i, \lvert p_i\rvert^2 - w_i)$ と 3 次元に持ち上げると、セル $V_i$ は下側の凸包の面の射影で、セルが辺を共有する組が regular triangulation (重み付き Delaunay 三角形分割) の辺になります。セルが空の点は、下側の凸包の面に現れません。重みがすべて同じなら、regular triangulation は Delaunay 三角形分割です。

$x$ が 1 次元なら、$\lvert x - q_i\rvert^2 - w_i = x^2 + (-2 q_i x + q_i^2 - w_i)$ なので、最小をとるのは直線 $-2 q_i x + q_i^2 - w_i$ の最小をとる点です。これは Convex Hull Trick の下側の包絡で、1 次元のセルは下側の包絡の区間になります。2 次元のパワーダイアグラムは、平面 $f_i(x, y) = -2 p_i \cdot x + \lvert p_i\rvert^2 - w_i$ の下側の包絡に当たります。

## 壁と計算量 (浮動小数の入力の版)

点 $p_i$ の中心を引いた相対座標 $y = x - p_i$ で、$d = p_j - p_i$ とすると、$p_j$ の壁は次の半平面になります。

$$ \lvert x - p_i\rvert^2 - w_i \le \lvert x - p_j\rvert^2 - w_j \iff 2 y \cdot d \le \lvert d\rvert^2 - w_j + w_i $$

セルごとに $N - 1$ 本の壁と `box` の辺を集め、[半平面の共通部分](half_plane_intersection.md) で解きます。1 セルの半平面の数を $M$ とすると $O(M \log M)$ で、全体は $O(N^2 \log N)$ です。

## 整数の入力の版

点 $p_i$ と重み $w_i$ を $(x_i, y_i, x_i^2 + y_i^2 - w_i)$ と 3 次元に持ち上げ、[3 次元凸包](convex_hull_3d.md) の面のうち外向きの法線の z 成分が負のもの (下側の面) を使います。下側の面の辺が regular triangulation の辺で、下側の面の頂点にならない点が隠れた点です。隠れた点のセルは空にします。

各セルは、`box` の辺と、regular triangulation で隣り合う点との壁の半平面だけで切れます。平面グラフの辺は高々 $3N - 6$ 本なので、隣の数の和は $O(N)$ です。見える点ごとに、隣の点との壁と `box` の辺を集めて `half_plane_intersection` に渡します。3 次元凸包は `convex_hull_3d` の乱択の逐次添加で期待 $O(N \log N)$、セルの半平面交差の合計も $O(N \log N)$ です。作業領域は $O(N)$ です。

壁の定数 $\lvert d\rvert^2 - w_j + w_i$ は `__int128` で exact に作ってから `R` に直します。壁は浮動小数の版と同じく点 $p_i$ を引いた相対座標で作り、半平面交差に渡す点の相対座標は $2^{16}$ 倍します。

持ち上げた点がすべて同一平面か同一直線で 3 次元凸包が空になるとき (異なる持ち上げた点が 3 個以下のときも含みます) は、退化として次のように見える点と辺を決めます。xy の射影が同一直線上になければ、xy の厳密な 2 次元凸包の角が見え、その周の辺が regular triangulation の辺になります。xy の射影が同一直線上にあれば、`t` をその直線に沿って変わる座標 ($x$ が変われば $x$、そうでなければ $y$) として $(t, z)$ の厳密な下側の鎖が見え、続く点の組が辺になります。xy がすべて同じなら、いちばん低い点 (重みがいちばん大きい点) だけが見えます。

数の型の範囲は次のとおりです。座標の絶対値の上限を $B = 10^9$、重みの絶対値の上限を $W = 10^{18}$ にします。$z = x^2 + y^2 - w$ は $[-W, 2B^2 + W]$ に収まり、2 つの $z$ の差の上限は $Z = 2B^2 + 2W = 4 \times 10^{18}$ で、`long long` の最大値 $9.22 \times 10^{18}$ より小さいです。4 点の向きの判定 `orient3d` の展開の 6 項の和の上界は $24 B^2 Z$ で、$B = 10^9$、$W = 10^{18}$ では $9.6 \times 10^{37}$ になり、符号付き `__int128` の最大値 $1.70 \times 10^{38}$ より小さいです。範囲を超える入力は `assert` で止まります。座標と重みの型は符号付きの整数で、幅が `long long` 以下のものを `static_assert` で受けます。符号なしの型は断ります。

## regular triangulation の辺

`regular_triangulation_edges(ps, ws)` は、整数の入力の版と同じ持ち上げの下側の面の辺を、(小さい方の添字, 大きい方の添字) の組を辞書式に並べて返します。添字は入力の添字です。同じ持ち上げた点 (同じ点で同じ重み) は 1 つにまとめて添字のいちばん小さいものを代表にし、その点を含む辺は返しません。重みがすべて 0 なら Delaunay の辺になります。

重みがすべて 0 のとき、返す辺は [delaunay_edges](delaunay_edges.md) の辺と同じ集合になります。ただし、2 つの点の扱いと共円の対角線の選び方は違います。`delaunay_edges` は同じ座標の点の長さ 0 の辺も返しますが、こちらは返しません。4 点以上が同じ円の上にあるとき、`delaunay_edges` は共円の 4 点の対角線を 1 本選んで返すことがありますが、こちらは 4 点が同一平面になる退化として凸包の周の辺だけを返します。共円の組の周の辺は共通で、対角線の選び方だけが違います。

```cpp
std::vector<Point<long long>> ps = {{0, 0}, {10, 0}, {10, 10}, {0, 10}};
std::vector<long long> ws = {0, 0, 0, 0};
auto edges = regular_triangulation_edges(ps, ws);  // 正方形の周の 4 本の辺 (対角線は入らない)
```

## 退化の約束

- **同じ点で同じ重みの点:** 添字のいちばん小さい点だけがセルを持ち、ほかの同じ点のセルは空になります。等距離の境界の点は閉じたセルどちらにも入りますが、面積は重なりません。
- **同じ点で重みの違う点:** 重みの大きい点だけがセルを持ち、小さい点のセルは空になります。重みも同じなら添字の小さい方が持ちます。
- **面積が 0 のセル:** 点や線分に潰れるセルは空にします。`box` の面積の $10^{-12}$ 倍以下の面積のセルを空とみなします。整数の入力の版も同じ境目を使います。
- **箱の外の点:** 普通に壁を作って `box` で切ります。セルが `box` と重ならなければ空になります。
- **箱が空のとき:** `box` の頂点が 3 個未満か面積が 0 なら、すべてのセルが空で返ります。$N = 0$ なら空の列を返します。

## 精度

壁は相対座標 $y = x - p_i$ で作り、最後に $p_i$ を足して戻します。壁の定数 $\lvert d\rvert^2 - w_j + w_i$ が $p_i$ の絶対座標に寄らないので、座標が大きくても桁が落ちません。

半平面交差に渡す点は、相対座標を $2^{16}$ 倍します。`sgn` の EPS が絶対値 $10^{-9}$ なので、等距離の 3 点で 3 本の壁が 1 点に集まるとき、別の 2 本の組から求めた同じ頂点のずれ (倍精度で $10^{-15}$ ほど) を、本当の角が一直線と判定して頂点を落とすことがあります。点を $2^{16}$ 倍すると、そのずれが作る三角形の面積が $2^{32}$ 倍になって EPS より大きくなります。向きのベクトルは倍率を掛けません。向きまで倍率を掛けると、平行な壁の向きの外積に残る丸めが EPS を超えて、同じ向きの壁が 1 本にまとまらなくなります。倍率は 2 の累乗なので、座標の丸めは増えません。

返す `Convex` の頂点は絶対座標です。`Convex::area()` は原点を基準に面積を計算するので、座標を $10^8$ など大きくずらすと桁が落ちます。面積は頂点 0 を引いた座標で計算してください。

```cpp
R a2 = 0;
for (int k = 0; k < (int)cell.size(); ++k) {
  const auto &a = cell[k], &b = cell[(k + 1) % cell.size()];
  a2 += (a.x - cell[0].x) * (b.y - cell[0].y) - (a.y - cell[0].y) * (b.x - cell[0].x);
}
R area = a2 / 2;
```

座標を $10^8$ ずらした所に非常に小さいセルを作ると、`Convex` の構築子が面積の符号を丸めで誤る範囲があります。セルの面積が座標のずれの 2 乗に機械イプシロンを掛けた値より十分大きい範囲で使ってください。`long double` が 80 ビットか 128 ビットの環境では、この範囲は倍精度より 3 桁から 14 桁ほど広くなります。

```cpp
using R = long double;
std::vector<Point<R>> ps = {{0, 0}, {10, 0}, {0, 10}};
std::vector<R> ws = {0, 0, 0};
Convex<R> box(std::vector<Point<R>>{{-20, -20}, {20, -20}, {20, 20}, {-20, 20}});
auto cells = power_diagram(ps, ws, box);
```

整数の入力の版も、同じ点と重みで同じセルを返します。

```cpp
using R = long double;
std::vector<Point<long long>> ps = {{0, 0}, {10, 0}, {0, 10}};
std::vector<long long> ws = {0, 0, 0};
Convex<R> box(std::vector<Point<R>>{{-20, -20}, {20, -20}, {20, 20}, {-20, 20}});
auto cells = power_diagram(ps, ws, box);
```

整数の入力の版は、浮動小数の版と $N \le 50$ の乱択 3,000 件以上と退化のケース (同じ点、格子の等距離、隠れた点が多いもの、重みがすべて 0、座標 $\pm 10^9$) で、セルの面積が相対誤差 $10^{-9}$ 以内で一致し、隠れた点が同じであることを確かめています。重みがすべて 0 のときの `regular_triangulation_edges` の辺は、`delaunay_edges` の辺と共円の対角線を除いて一致することを確かめています。procon-judge の self-geo-power-diagram では、壁を 1 本ずつ多角形から切る参照実装と $N \le 5000$ で突き合わせ、$N = 10^5$ の大きいケースも含めた 19 ケースで通しました。
