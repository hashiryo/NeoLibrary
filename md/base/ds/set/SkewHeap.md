---
title: 併合できるヒープ (skew heap)
documentation_of: ../../neo/base/ds/set/SkewHeap.hpp
---

2 つのヒープを 1 つにまとめられるヒープです。鍵の順で最大のものを根に置き、取り出せます。作用 (加算など) を遅延で持てます。

```cpp
template <class T, class Compare = std::less<T>, class M = void> struct SkewHeap;  // M = void なら作用を持たない
SkewHeap();                                    // 空
void push(T key);
T pop();                                       // 最大の鍵。空のときは呼ばない
const T& top() const;                          // 最大の鍵。空のときは呼ばない
bool empty() const;
void apply(const E& x);                        // 根に作用を当てる。M を渡したときだけ
SkewHeap& operator+=(SkewHeap r);              // 併合
SkewHeap operator+(SkewHeap r) const;          // 併合 (新しいヒープを返す)
```

鍵の順は `Compare` で決まり、既定の `std::less` では最大のものが取り出せます。最小を取り出すには `Compare` を反転します (`struct Greater { bool operator()(const T& a, const T& b) const { return a > b; } };`)。

作用は `M` で渡します。`M` は `using E`、`static void mp(T& key, const E& x)` (鍵に作用を当てる)、`static void cp(E& acc, const E& x)` (作用の合成) を持つ型です。`apply(x)` は根に当て、子へは下ろすときに配ります。

`push`、`pop`、`+=` は、根から下りながら左右の子を取り換えるので $O(\log n)$ の償却時間です。`apply` は $O(1)$ です。

同じディレクトリの [RadixHeap](RadixHeap.md) は鍵が単調に増える符号なし整数のときだけ使え、[DaryHeap](DaryHeap.md) は頂点に 1 つずつ鍵を持つ (鍵を下げる操作がある) 形です。このヒープは、2 つのヒープを併合する場面 (閉路を縮めるときなど) に向きます。

辺の番号を鍵にしたヒープに、全体から選んだ辺の重みを引く作用を当てる例です ([最小全域有向木](../../../algo/optimize/spanning/minimum_spanning_arborescence.md) で使う形)。

```cpp
using Key = std::pair<long long, int>;  // (重み, 辺の番号)
struct GreaterFirst {
  bool operator()(const Key& a, const Key& b) const { return a.first > b.first; }
};
struct Subtract {  // 全体の重みから x を引く
  using E = long long;
  static void mp(Key& key, E x) { key.first -= x; }
  static void cp(E& acc, E x) { acc += x; }
};
SkewHeap<Key, GreaterFirst, Subtract> h;
h.push({5, 0}), h.push({3, 1});
h.apply(3);              // どちらの重みも 3 減る
auto [weight, e] = h.top();  // (0, 1)
```

併合したあと、右辺のヒープは節を奪われるので使わないでください。節は `new` で作り、消しません (コンテストの提出ではそのまま捨てます)。

今の Library の `SkewHeap` と同じ口です。作用の型 (`using E`、`mp`、`cp`) の書き方も同じです。
