---
title: 葉を足していく木の祖先と LCA
documentation_of: ../../neo/base/ds/tree/IncrementalTree.hpp
---

葉を足すだけで伸びる木 (森) で、k 個上の祖先と LCA を問い合わせます。辺を全部読んでから問えないときに使います。クエリで木が伸びる問題や、版の木をたどる永続のキューとスタックが典型です。辺が先に分かっているなら、[Tree](Tree.md) の `la` と `lca` や、[LevelAncestor](LevelAncestor.md) のほうが速くなります。

```cpp
IncrementalTree t(n);        // 節の置き場を n 個ぶん先に確保する (省いてよい)
int add_root();              // 新しい根を足して番号を返す
int add_leaf(int p);         // p の子を足して番号を返す
int parent(int v) const;     // 親。根は -1
int depth(int v) const;      // 根からの辺の数
int la(int v, int k) const;  // v の k 個上の祖先 (0 <= k <= depth(v))
int lca(int u, int v) const; // 最も近い共通の祖先。違う木なら -1
int dist(int u, int v) const; // 辺の数 (同じ木)
int size() const;
```

番号は足した順の 0, 1, 2, ... なので、節に持たせる値は番号で引く配列に置きます。永続のキューは、版を (末尾の節, 長さ) で表すと次のように書けます。先頭と末尾だけを使うなら、この木で書いてある [PersistentQueue](../seq/PersistentQueue.md) のほうが、枝分かれが多いときにも速くなります。先頭から k 番目の値も引きたいときは、この書き方で木を直接使います。

```cpp
IncrementalTree t(q + 1);
std::vector<int> val(q + 1);
int root= t.add_root();                       // 空のキューは (root, 0)
int w= t.add_leaf(v); val[w]= x;              // (v, len) の末尾に x を足す → (w, len + 1)
int front= val[t.la(v, len - 1)];             // (v, len) の先頭。取り除くと (v, len - 1)
```

## 中身

Myers の飛び先 (skew binary の木) です。各節は親のほかに、上のどれかの祖先への飛び先を 1 つだけ持ちます。`add_leaf` は、親の飛び先とそのまた飛び先の長さが同じなら 2 つをまとめた節へ、違えば親へ飛び先を張ります。この作りで、どの祖先へも $O(\log 深さ)$ 回でたどれます。飛び先の深さは節の深さだけで決まるので、`lca` は同じ深さにそろえてから、飛び先が違う間はまとめて飛びます。

直前に足した節の子を足すと番号が 1 つずつ続くので、各節は連番の始まりも持ちます。祖先が同じ連番の区間にあれば、番号の引き算だけで分かります。一本道を伸ばすだけの使い方では、`la` は $O(1)$ です。

節は 16 byte で、倍々の表 (節あたり $\log$ 個) を持つやり方より軽く、足すのも $O(1)$ です。

## 速さ

procon-judge の yosupo-persistent-queue で、版ごとに平衡二分木を経路複写する提出 (`lib-neo.cpp`) と比べました。手元 (Apple M2 Max、Apple clang) の 14 ケースで、最大は 425 ms が 69 ms、合計は 2141 ms が 515 ms、最大 RSS は 470 MB が 12 MB になりました。連番の区間を使わないと、一本道を伸ばすケースが 3〜5 倍遅くなります。
