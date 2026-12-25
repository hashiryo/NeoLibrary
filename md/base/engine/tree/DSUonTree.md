---
title: DSU on tree (sack)
documentation_of: ../../neo/base/engine/tree/DSUonTree.hpp
---

根付き木の各頂点 v について、v の部分木の頂点を集めた状態から答えを出す枠組みです (sack、DSU on tree)。部分木の情報を、重い子の部分木を残して足し引きしながら全部の頂点について求めます。

```cpp
class DSUonTree {
  DSUonTree();                    // 空
  explicit DSUonTree(const Tree& tree);  // 骨格から。木は run の間生きていること
  template <class Add, class Remove, class Solve>
  void run(const Add& add, const Remove& remove, const Solve& solve) const;
  std::size_t size() const;
};
```

`add(v)` は頂点 v を状態に足し、`remove(v)` は状態から外します。`add` と `remove` は互いに打ち消し合うように書きます。`solve(v)` は、v の部分木の頂点がちょうど状態に入っているときに呼ばれます。`run` を呼ぶ前と後で状態は空に戻ります。森を渡すと、木ごとに順に回します。

骨格 [Tree](../../ds/tree/Tree.md) の重い子を先にした行き始め順の位置を使い、部分木を位置の連続した区間として扱います。重い子の部分木は残し、軽い子の部分木は回しては消すので、`add` と `remove` の呼び出しは合わせて $O(N \log N)$ 回、`solve` は $N$ 回です。再帰を使わないので、頂点の数と同じ高さの木でも関数の呼び出しが積み上がりません。

```cpp
// 部分木ごとの最頻値と、その値を持つ色の数 (AtCoder ABC454 G の形)
Tree tree(par);  // par[v] は親 (根は -1)
DSUonTree dsu(tree);
std::vector<int> cnt(n + 1, 0), freq(n + 1, 0);
int mx = 0;
freq[0] = n;  // まだ 1 つも入っていないので、n 色が 0 個
auto add = [&](int v) {
  const int c = color[v], old = cnt[c];
  --freq[old], ++freq[old + 1], cnt[c] = old + 1;
  if (old + 1 > mx) mx = old + 1;
};
auto remove = [&](int v) {
  const int c = color[v], old = cnt[c];
  --freq[old], ++freq[old - 1], cnt[c] = old - 1;
  if (old == mx && freq[old] == 0) --mx;
};
auto solve = [&](int v) { answer[v] = {mx, freq[mx]}; };
dsu.run(add, remove, solve);
```

`add` と `remove` が同じ頂点について何度呼ばれてもかまいませんが、`add(v)` を 2 回呼ばずに `remove(v)` を呼ぶような順にはなりません。状態を 1 つの配列で持つだけの使い方 (部分木の和など) でも、同じように `add` で足して `remove` で引きます。

## 中身

再帰の代わりに、頂点と「次に見る軽い子の部分木の先頭の位置」を持つ枠の列を使います。頂点 v の位置を $l$、部分木の終わりを $r$ とすると、重い子の部分木は位置 `[l + 1, r)` の先頭にあり、軽い子の部分木はその後ろに続きます。まず軽い子の部分木を順に回して消し、次に重い子の部分木を残したまま回します。そのあと軽い子の部分木の位置を先頭から足し、v を足して `solve(v)` を呼びます。残さない回では、最後に v の部分木の位置を先頭から `remove` します。

実装は自分で書きました。参考にした公開の実装は Nyaan の dsu-on-tree と hitonanode の guni で、コードは写していません。

乱択の木で愚直解と突き合わせました。頂点 1 から 30 個の木と森 600 個で、各部分木について色の数が状態と一致し、`run` のあとに状態が空に戻ることを確かめました。頂点 10 万個の道の木でも、再帰の深さで落ちずに回ることを確かめました。AtCoder ABC454 G の提出が使っています。
