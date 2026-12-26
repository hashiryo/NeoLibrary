---
title: 永続キュー
documentation_of: ../../neo/base/ds/seq/PersistentQueue.hpp
---

版ごとに末尾へ値を 1 つ足す・先頭を 1 つ除くことができるキューです。前の版は残るので、昔の状態から枝分かれできます。

```cpp
template <class T> class PersistentQueue {
 public:
  struct version_type;                     // 版を表す 12 byte の値
  static constexpr version_type kEmpty{};  // 空のキュー
  PersistentQueue();
  template <class... Args> version_type emplace(version_type v, Args&&... args);  // 償却 O(1)
  version_type push(version_type v, const T& value);   // 償却 O(1)
  version_type push(version_type v, T&& value);        // 償却 O(1)
  version_type pop(version_type v);                    // O(log 長さ)。たいてい O(1)
  const T& front(version_type v) const;                // O(1)
  std::size_t size(version_type v) const;              // O(1)
  bool empty(version_type v) const;                    // O(1)
  std::size_t node_count() const;                      // 足した値の数。O(1)
};
```

`kEmpty` から始めます。`push` と `emplace` は指定した版の末尾に値を足した新しい版を返し、`pop` は先頭を除いた版を返します。`front` は先頭の値を返します。

```cpp
PersistentQueue<int> queue;
std::vector<PersistentQueue<int>::version_type> v(q + 1, queue.kEmpty);
v[1]= queue.push(v[0], 5);
v[2]= queue.push(v[1], 7);
v[3]= queue.pop(v[2]);       // 7 だけのキュー
int x= queue.front(v[2]);    // 5。v[2] は残っている
```

版は、作ったのと同じオブジェクトに渡してください。`NDEBUG` でないときは、空の版の `front` と `pop` が例外 (`std::out_of_range`) で止まります。`front` が返す参照は、後から値を足しても無効になりません。`T` はムーブだけできる型でもかまいません。

末尾を除くほうは [PersistentStack](PersistentStack.md) です。

## 中身

足した値を、[IncrementalTree](../tree/IncrementalTree.md) (葉を足していく木) の節にします。`push` は末尾の節の子を足すことに当たり、キューの中身は、末尾の節から根の向きに長さの分だけたどった道になります。

先頭は末尾から長さ - 1 個上の祖先です。毎回たどると遅いので、先頭の側の節の番号を配列に何個か続けて書き出しておき、版は先頭の番号の位置、末尾の節、長さの 3 つだけを持ちます。`pop` は位置を 1 つ進めるだけで、書き出した分が尽きたときだけ、祖先をたどって続きを書き出します。書き出す個数は 1 個から 2 倍ずつ 32 個まで増やすので、同じ版から何度も枝分かれしても、1 回の `pop` の手間は $O(\log 長さ)$ に収まります。続きを一度書き出した所では、道が同じなら前のものを使います。

## 速さ

procon-judge の yosupo-persistent-queue ($Q \le 5 \times 10^5$) の全 14 ケースを手元 (Linux、gcc 15) で測ると、Hood–Melville のキューで書いた前の作りに比べて、読み書きを含めた時間の合計が 0.75 倍でした。前の作りより遅くなったケースはありません。

苦手なのは、何本もの長い列を交互に伸ばし、そのたくさんの版から 1 回ずつ `pop` する使い方です。`pop` のたびに木をたどるので、前の作りの 1.3〜3 倍の時間がかかります ($5 \times 10^5$ 回の操作で 56 ms)。同じ版の続きを何度も `pop` するなら、列が何本あっても前の作りの半分ほどで済みます。
