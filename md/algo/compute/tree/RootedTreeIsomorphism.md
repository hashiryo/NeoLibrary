---
title: 根付き木の同型の分類
documentation_of: ../../neo/algo/compute/tree/RootedTreeIsomorphism.hpp
---

骨格 [Tree](../../../base/ds/tree/Tree.md) の根を根として、各頂点の部分木に、同型なら同じ番号を振ります。

```cpp
struct RootedSubtreeClasses {
  std::vector<int> cls;  // 頂点 → 部分木の類。0 から詰める
  int count;             // 類の数
};
RootedSubtreeClasses rooted_subtree_classes(const Tree& t);
RootedSubtreeClasses rooted_subtree_classes(std::span<const int> parent);
```

```cpp
Tree t(par);  // 親の列から。森は受けない
auto res = rooted_subtree_classes(t);
// res.cls[v] が頂点 v の部分木の類、res.count が類の数
auto res2 = rooted_subtree_classes(std::span<const int>(par));  // Tree を作らずに済む
```

番号は呼び出しごとに決まるもので、別の呼び出しの番号とは比べられません。同じ骨格からはいつも同じ番号が出ます。葉はどれも同じ類になり、同じ形の部分木は同じ番号、違う形の部分木は違う番号になります。森を受けると `assert` で止まります。

分類は子の類の番号を整列した列を鍵にする AHU の方法です。整列した列はハッシュ表で引き、同じ列には同じ番号を振ります。ハッシュが衝突しても、表の中の実際の列と比べてから決めるので、答えが乱れることはありません。整列した列そのものは類ごとに 1 つだけ持ち、メモリは $O(N)$ です。

位置の逆順は子が親より先に来る順なので、その順に 1 回走査するだけで、子の類が全部決まっています。再帰しません。計算量は、子の列の整列が入るので最悪 $O(N \log N)$ です (星)。道や二分木のように次数が小さい形では $O(N)$ です。

## 親の列から分類する版

`std::span<const int>` を受ける版は、親の列 `parent` (`parent[v]` が親、根は -1) をそのまま受けて、[Tree](../../../base/ds/tree/Tree.md) を組まずに分類します。森も受け、それぞれの木の根も 1 つの頂点として類を振ります。子が無い根は葉と同じ類になります。

子の類の番号を昇順に並べた列を鍵にする代わりに、子の類を先頭から 1 つずつ足していく途中の列に接頭辞の番号を付け、完成した列に類の番号を振ります。reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `Graph/Rooted_Tree_Isomorphism.cpp` (CC0-1.0) の方法で、整列もハッシュも使わないので、最悪でも $O(N)$ 時間・$O(N)$ 領域です。乱数を使わないので、同じ入力からはいつも同じ番号が出ます。

procon-judge の yosupo-rooted-tree-isomorphism-classification に、この版を使う提出 (`lib-neo-parent.cpp`) を置きました。入出力は `ScannerSimd` と `PrinterSimd` です。手元 (Apple M2 Max) の `pj run --env local` で 17 ケースとも AC で、実時間の最大は写しの `yosupo_425821.cpp` が 34 ms に対して 26 ms、合計は 311 ms に対して 281 ms でした。

## 乱択のハッシュと比べた結果

同じ問題の入力を手元のプログラムで読み、深さごとの乱数を使う多項式のハッシュ (今の lib-neo.cpp の形、$\mathrm{dp}[v] = \prod (\mathrm{dp}[u] + r_{\mathrm{height}[u]}) \bmod (2^{61} - 1)$ を値の並べ替えで圧縮する) と分類の時間を比べました。Apple M2 Max で、骨格の組み立てと入力を除いた時間 (ms) です。

| ケース | AHU (この関数) | 乱択のハッシュ |
| --- | ---: | ---: |
| max_line | 13.7 | 109.8 |
| max_star | 7.2 | 9.7 |
| max_isomorphic | 13.8 | 92.2 |
| max_random | 14.2 | 93.1 |
| sqrt (n = 161528) | 2.6 | 25.1 |

乱択のハッシュは、61 bit の積を毎頂点で計算したあと、$N$ 個の 128 bit の値を並べ替えて圧縮するので、全体の並べ替えが重くなります。道、乱択、同型が多い形では AHU が 6〜10 倍速く、星でも 1.4 倍ほど速くなりました。乱数を使わないので、ハッシュを潰す形の入力でも遅くならず、衝突の心配もありません。このためライブラリには AHU だけを置き、乱択のハッシュは置いていません。

procon-judge の yosupo-rooted-tree-isomorphism-classification に、この関数を使う提出 (`lib-neo-tree.cpp`) を置きました。手元 (Apple M2 Max、3 本を 1 回に測って) の実時間の最大と合計 (ms) です。

| 提出 | 最大 | 合計 | メモリ MB |
| --- | ---: | ---: | ---: |
| lib-neo-tree.cpp (この関数) | 65 | 447 | 44.0 |
| lib-neo.cpp (乱択のハッシュ) | 168 | 1061 | 36.2 |
| lib.cpp (今の Library) | 898 | 7244 | 83.7 |
