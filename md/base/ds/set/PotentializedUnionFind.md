---
title: ポテンシャル付き union-find
documentation_of: ../../neo/base/ds/set/PotentializedUnionFind.hpp
---

各要素に群 $G$ の値を割り当て、2 つの値の間の制約を足していくデータ構造です。`unite(u, v, w)` で $g(u) = g(v) \cdot w$ を課し、同じ成分の 2 要素については $g(v)^{-1} g(u)$ を取り出せます。矛盾する制約は検出できます。

```cpp
template <class G> class PotentializedUnionFind;
using T = typename GroupOf<G>::type::T;
explicit PotentializedUnionFind(int n = 0);

int find(int u);                      // 経路を縮めて根を返す
bool same(int u, int v);
int size(int u);
T potential(int u);                   // g(根)^-1 g(u)
int unite(int u, int v, const T &w);  // 0: 合併した、1: 同じ成分で成り立っていた、2: 矛盾した
std::optional<T> diff(int u, int v);  // 同じ成分なら g(v)^-1 g(u)、違えば std::nullopt
```

群 `G` は `using T`、`static T ti()`、`static T op(const T &, const T &)`、`static T inv(const T &)` を持つ struct で渡します。`T` という名前の型を持たない型 (`long long`、`ZMod` など) を渡すと、加法の群として読みます。`bool` は xor の群として読みます。読み替えは [structure](../../core/algebra/structure.md) の `GroupOf` にあります。可換でない群も渡せます。`unsigned char` などの型で xor を使うときは、`XorGroup` のような struct を渡します。

```cpp
struct XorGroup {
 using T = unsigned char;
 static T ti() { return 0; }
 static T op(const T &a, const T &b) { return a ^ b; }
 static T inv(const T &a) { return a; }
};
PotentializedUnionFind<XorGroup> uf(n);
uf.unite(0, 1, 1);       // g(0) = g(1) xor 1 を課す
auto d = uf.diff(0, 1);  // optional<unsigned char>。g(1)^-1 g(0)

PotentializedUnionFind<long long> add(n);  // 数の型なので加法の群
add.unite(0, 1, 5);                        // g(0) = g(1) + 5

PotentializedUnionFind<bool> parity(n);     // bool は xor の群
parity.unite(0, 1, true);                   // g(0) = g(1) xor 1
```

`unite` は、成分が違えば合併して `0`、同じ成分で既に成り立っていれば `1`、矛盾すれば `2` を返します。`1` と `2` のときは何も変えません。`potential(u)` は根を基準にした値 $g(\text{根})^{-1} g(u)$ で、成分の中で根に選ばれた要素が変わると値も変わります。根の値は単位元として扱うので、絶対値は決まりません。`UnionFind::unite` は合併したら `true` を返す bool です。こちらは `0` が合併なので、`if (!uf.unite(a, b, w))` をそのまま写すと合併したときに真になります。返り値は `== 0` で見てください。

実装は、親と親への相対を 1 つの配列の要素に持ち、`find` は再帰で経路を縮めます。合併は大きさの大きいほうに寄せるので、`find` は償却 $O(\alpha(n))$ です。経路を縮めるときは 1 段ごとに群の演算を 1 回行い、`unite` と `diff` は要素あたり定数回です。
