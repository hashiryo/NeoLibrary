---
title: 置換群 (位数と所属の判定)
documentation_of: ../../neo/algo/compute/group/permutation_group_order.hpp
---

置換の列が生成する群の位数を求めます。ある置換が群に入るかの判定もできます。

```cpp
unsigned permutation_group_order(int n, const std::vector<std::vector<int>>& generators, unsigned mod = 998244353);  // 位数を mod で割った余り

class PermutationGroup {
  using Permutation = std::vector<int>;                          // p[i] が i の行き先
  PermutationGroup(int n, std::span<const Permutation> generators);
  int degree() const;                                            // n
  bool contains(std::span<const int> p) const;                   // p が群に入るか。O(n^2)
  std::vector<int> stabilizer_indices() const;                   // i 未満の点をすべて止める元で i を移せる先の数。位数はこの積
  std::uint32_t order_mod(std::uint32_t mod) const;              // 位数を mod (1 以上) で割った余り。O(n)
};
```

置換 p は p[i] を i の行き先とする長さ n の列で、0 以上 n 未満の値を重複なく並べたものです。生成元に恒等置換や重複があってよく、逆置換を明示しなくても構いません (有限の置換の半群は群になるので、逆元は正の冪で入ります)。生成元の列が空なら、恒等置換だけの群になります。n = 0 も受けます。

位数だけが要るときは `permutation_group_order` を使います。位数は最大で n! になるので、そのままの値が要るときは mod を分けて CRT で戻すか、`stabilizer_indices` の積を取ります。割り算をしないので、mod は素数でなくてかまいません。

```cpp
// 4 点の巡回と 1 つの互換が生成する群は、4 次の対称群
std::vector<std::vector<int>> gens = {{1, 2, 3, 0}, {1, 0, 2, 3}};
permutation_group_order(4, gens);          // 24
PermutationGroup g(4, gens);
g.contains(std::vector<int>{3, 2, 1, 0});  // true
```

## 中身

incremental Schreier-Sims です。レベル i に、i 未満の点をすべて止める元で i を移せる先 (軌道) ごとの代表元を持ちます。位数は、軌道の大きさの積です。生成元を 1 つ足すたびに、代表元と生成元の積を、現れた順に 1 回ずつ調べ、代表元の積で書けない元が出たら次のレベルの生成元に足します。構築は、生成元が G 個のとき $O(n^5 + G n^2)$ 時間と $O(n^3)$ の領域です。

定数を小さくするために、次の 3 つをしています。

- 代表元は逆だけを持ちます。割っていく計算に要るのは逆だけだからです。
- レベル i の元は i 以上の点しか動かさないので、積も i 以上の点だけを計算します。
- 調べる積は使い回しの列に作り、代表元か生成元に加えるときだけ写します。

`permutation_group_order` は、その前に対称群かどうかを生成元だけから調べます。2-サイクルがちょうど 1 つで、ほかのサイクルがすべて奇数長の生成元があれば、その奇数乗は互換です。互換の共役で頂点を結び、全点がつながれば対称群なので、n! を返します。推移的で互換を含んでも対称群とは限らないので、つながりまで見ます。これで分からなければ、上の鎖を作ります。

## 測った値

procon-judge の yosupo-permutation-group-order ($n \le 50$) の、同じ束の x64-gcc (Xeon 6975P-C) では、計算だけの時間が、2026-12-26 までの実装の最大 12.7 ms・合計 50.0 ms から、最大 5.9 ms・合計 23.4 ms になりました。

## 出典

鎖の作り方は、reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Math/Permutation_Group.cpp` (CC0-1.0) によります。参考文献は Knuth の [Efficient representation of perm groups](https://arxiv.org/abs/math/9201304) です。
