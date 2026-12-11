---
title: 両端から取り出せる優先度付きキュー (間隔ヒープ)
documentation_of: ../../neo/base/ds/set/DoubleEndedPriorityQueue.hpp
---

最小と最大の両方の端から取り出せる、重複を許す多重集合です。問題文の「最小の要素を取り出して出力する」「最大の要素を取り出して出力する」を、そのまま `pop_min()` と `pop_max()` で呼べます。

```cpp
template <class T> class DoubleEndedPriorityQueue;
bool empty() const;
int size() const;
const T& min() const;   // 最小の値
const T& max() const;   // 最大の値
void push(const T& x);
T pop_min();            // 最小の値を 1 つ取り除いて返す
T pop_max();            // 最大の値を 1 つ取り除いて返す
```

`T` は `<` で比べられる型なら何でもよく、同じ値をいくつ入れてもかまいません。`push` と `pop_min` と `pop_max` は $O(\log n)$、`min` と `max` と `size` と `empty` は $O(1)$ です。空のときに `pop_min`、`pop_max`、`min`、`max` は呼ばないでください。

```cpp
DoubleEndedPriorityQueue<long long> q;
q.push(3);
q.push(1);
q.push(4);
q.push(1);
q.min();      // 1
q.max();      // 4
q.pop_min();  // 1
q.pop_max();  // 4
q.size();     // 2
```

## 中身

間隔ヒープです。配列の節点 $k$ が最小側の値 `a[2k]` と最大側の値 `a[2k + 1]` を持ち、最小側は部分木の最小、最大側は部分木の最大になっています。最後の節点だけは最小側の 1 つだけを持ちます。最小側の列も最大側の列も二分ヒープなので、`pop_min` は最小側の列を、`pop_max` は最大側の列をたどります。

procon-judge の yosupo-double-ended-priority-queue ($N, Q \le 5 \times 10^5$) で、2 つの中身を比べました。手元の Apple M2 Max の clang で、間隔ヒープはケースごとの最大が 57.2 ms、合計が 384.3 ms、メモリが 30.2 MB でした。二分ヒープを最小側と最大側に 1 本ずつ持つ形 (片方から取り出した要素を、もう片方では遅延削除で飛ばす) は、最大が 100.0 ms、合計が 679.4 ms、メモリが 74.2 MB でした。間隔ヒープのほうが速く、メモリも少ないので、こちらを採りました。

値を全部先に知っているなら、値を座標圧縮して、[FastSet](FastSet.md) と値ごとの個数の配列で持つ形のほうが速いです。この型は、値がオンラインで来て座標圧縮ができないときでも、値の型をそのまま入れて使えます。
