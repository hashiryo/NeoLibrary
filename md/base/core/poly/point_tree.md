---
title: 点の部分積木
documentation_of: ../../neo/base/core/poly/point_tree.hpp
---

点 $x_0, \dots, x_{n-1}$ の部分積木です。[多点評価と補間](multipoint.md)、[Newton 基底との行き来](newton_basis.md)、[部分分数分解](partial_fraction.md)が中で使います。提出から直接使うものではありません。

```cpp
namespace point_tree_internal {
template <class Conv, class K> class PointTree {
public:
 PointTree(const std::vector<K>& x, bool ordered= false);
 std::vector<K> poly() const;                                // Π (1 - x_i t) の係数 n + 1 個
 template <bool NEWTON> void down(std::vector<K>& v) const;  // 根の列を葉まで降ろす
 template <bool NEWTON> void up(std::vector<K>& v) const;    // 葉の値を根までまとめる
};
}
```

節は点の区間で、反転した多項式 $P^* = \prod (1 - x_i t)$ を持ちます。節の列は、節の点の数だけの長さです。左の子の点が $a$ 個、右の子の点が $b$ 個のとき、次のように計算します。

| 関数 | 計算 | 根 | 葉 |
| --- | --- | --- | --- |
| `down<false>` | 左 $= (v P_R^*)$ の $b$ 次から、右 $= (v P_L^*)$ の $a$ 次から | $\operatorname{rev}(f) / P^*$ の先頭 $n$ 項 | $f(x_i)$ |
| `down<true>` | 左は同じ、右 $= v$ の先頭 $b$ 項 | $\operatorname{rev}(f) / P^*$ の先頭 $n$ 項 | $f$ の Newton 基底の係数 |
| `up<false>` | $G = G_L P_R^* + G_R P_L^*$ | $\sum_i w_i \prod_{j \ne i} (1 - x_j t)$ | $w_i$ |
| `up<true>` | $G = t^b G_L + G_R P_L^*$ | $\operatorname{rev}(f)$ | $f$ の Newton 基底の係数 |

$f$ は $n - 1$ 次以下で、$\operatorname{rev}(f) = t^{n-1} f(1/t)$ です。Newton 基底は点の順に意味があるので、`down<true>` と `up<true>` を使うときは、`ordered` を立てて木を作ります。

## 2 つの木

核が変換の口を持ち、点が 65 個以上あり、$2n$ が法の $2$ の冪部分以下 ($2n \le 2^{v_2(P-1)}$) のときは `LaneTree` で回します。そうでないときは `PlainTree` で回します。

- 点を核の `LANES` 組 (AVX2 の核なら 8 組) に分けて並べ、同じ形の木を同時に回します ([ntt_tree.md](../convolve/ntt_tree.md))。上の $\log_2$ `LANES` 段だけは、1 本ずつの並びにした木にします。
- 節の多項式は、親の長さの変換で持ちます。木を作る段では、子の変換の積から `doubling` で次の変換を作ります。`up<false>` も同じです。`down<false>` では、ブロックを変換のまま持ち、子の変換との積から `halving` で子のブロックの変換を作ります。どれも、係数に戻して変換し直すのに比べて、変換の計算が 2/3 で済みます。
- `down<true>` と `up<true>` は、片方の子で列をそのまま使うので、列を係数で持ちます。
- 組にした点が 32 個以下の節は、学校式の積だけで回します。その中の部分積は覚えず、使うたびに作り直します。キャッシュに収まる大きさなので、全部の節の分を覚えて読み直すより軽くなります。
- 木の配列は、1 本の領域から順に切り出します。段ごとに確保すると、点が $2^{17}$ 個のとき、1 MB の配列 1 本ごとに 2 MB の huge page を使い、OS が 0 で埋める量が 2 倍になります。木は中の配列を指しているので、写せません。
- 点の数が 2 の冪でないときは、点の無い葉を点 0 とみなします。$P^*$ は 1 のまま変わらないので、どの節もちょうど 2 の冪の大きさとして計算でき、点の無い部分木は飛ばせます。

それ以外のときは `PlainTree` で回します。区間を半分に分け、節の多項式を係数で持ち、範囲の積 (`convolve_range`) だけで計算します。
