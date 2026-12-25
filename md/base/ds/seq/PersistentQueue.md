---
title: 永続キュー
documentation_of: ../../neo/base/ds/seq/PersistentQueue.hpp
---

版ごとに末尾へ値を 1 つ足す・先頭を 1 つ除くことができるキューです。前の版は残るので、昔の状態から枝分かれできます。

```cpp
template <class T> class PersistentQueue {
 public:
  using version_type = std::size_t;
  static constexpr version_type kEmpty = 0;
  PersistentQueue();
  template <class... Args> version_type emplace(version_type version, Args&&... args);  // 償却 O(1)
  version_type push(version_type version, const T& value);   // 償却 O(1)
  version_type push(version_type version, T&& value);        // 償却 O(1)
  version_type pop(version_type version);                    // 償却 O(1)
  const T& front(version_type version) const;                // O(1)
  std::size_t size(version_type version) const;              // O(1)
  bool empty(version_type version) const;                    // O(1)
  std::size_t node_count() const;                            // O(1)
};
```

版は `version_type` で表し、`kEmpty` (0) が空のキューです。`push` と `emplace` は指定した版の末尾に値を足した新しい版を返し、`pop` は先頭を除いた版を返します。`front` は先頭の値を返します。版は同じオブジェクトで作ったものを渡してください。`NDEBUG` でないときは、存在しない版と、空の版の `front` と `pop` が例外 (`std::out_of_range`) で止まります。`front` が返す参照は、後から値を足しても無効になりません。`T` はコピーできる型である必要があります。

[PersistentStack](PersistentStack.md) と版の形をそろえました。

## 中身

先頭側の列、末尾側の列 (新しい順)、先頭側の列を作る予定表の 3 つを持ちます。要素数は (先頭側の列の長さ) = (末尾側の列の長さ) + (予定表の長さ) を保ちます。`push` と `pop` は予定表を 1 つ進めます。予定表がまだ無い版と、予定表を読み切った版で `push` と `pop` を呼んだときは、末尾側の列を逆にした列と先頭側の列をつないだ新しい予定表を作ります。先頭側の列は予定表から 1 つずつ写し、末尾側の列の残りは 1 回にまとめて逆にしてつなぎます。そのため、まとめて逆にする 1 回の操作は $O(n)$ になることがありますが、全体では償却 $O(1)$ になります。

全体の領域は操作の回数に比例します。予定表の節の `next` と読み進めた位置は、どの版から読んでも同じ結果になるので、その場で書いて版どうしで共有します。procon-judge の yosupo-persistent-queue ($Q \le 5 \times 10^5$) で、このクラスを使う提出を比べています。
