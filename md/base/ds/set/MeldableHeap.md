---
title: 併合できるヒープ (skew heap)
documentation_of: ../../neo/base/ds/set/MeldableHeap.hpp
---

2 つのヒープを 1 回の操作で併合できるヒープです。木の DP で子のヒープを親へ集めるときや、ヒープの全部の鍵に一定の値を足してから条件に合うものを取り出すときに使います。

```cpp
template <class M, class Compare= std::less<...>> class MeldableHeap;  // M は鍵の型か、using T を持つ構造
void push(T key);
T top() const;
T pop();                          // 先頭の鍵を取り除いて返す
void meld(MeldableHeap& other);   // other の中身を全部移す (other は空になる)
void apply(const E& f);           // 全部の鍵に作用 f を当てる (M に E、mp、cp があるとき)
bool empty() const;
int size() const;
static void reserve(std::size_t n);  // 節の置き場を先に確保する
```

既定では小さい鍵から出ます (`std::priority_queue` の既定とは逆)。大きいものから出したいときは `Compare` に `std::greater<T>` を渡します。

`apply` を使うときは、作用を `SegmentTree` と同じ形の構造で渡します。`mp` は鍵の大小の順を崩さないもの (足す、正の数を掛ける、下限で切り上げるなど) に限ります。

```cpp
struct Add {
  using T= long long;
  using E= long long;
  static void mp(T& v, E x) { v+= x; }
  static void cp(E& pre, E suf) { pre+= suf; }
};
std::vector<MeldableHeap<Add>> h(n);
h[v].push(a[v]);
h[v].meld(h[child]);   // h[child] は空になる
h[v].apply(cost);      // h[v] の全部の鍵に cost を足す
```

節は同じ型のヒープで 1 つの置き場を共有し、`pop` で空いた節を次の `push` で使い回します。節を書き換えるので、ヒープはコピーできません (ムーブはできます)。

1 回の `push`、`pop`、`meld` は償却 $O(\log n)$、`apply` は $O(1)$ です。再帰を使わないので、鍵の入れ方によってスタックが深くなることはありません。
