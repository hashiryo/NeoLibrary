---
title: 永続スタック
documentation_of: ../../neo/base/ds/seq/PersistentStack.hpp
---

版ごとに末尾へ値を 1 つ足す・末尾を 1 つ除くことができるスタックです。前の版は残るので、昔の状態に戻れます。

```cpp
template <class T> class PersistentStack {
 public:
  using version_type = std::size_t;
  static constexpr version_type kEmpty = 0;
  PersistentStack();
  template <class... Args> version_type emplace(version_type version, Args&&... args);  // 償却 O(1)
  version_type push(version_type version, const T& value);   // 償却 O(1)
  version_type push(version_type version, T&& value);        // 償却 O(1)
  version_type pop(version_type version) const;              // O(1)。空なら kEmpty
  const T& top(version_type version) const;                  // O(1)
  std::size_t size(version_type version) const;              // O(1)
  bool empty(version_type version) const;                    // O(1)
  std::size_t node_count() const;                            // O(1)
};
```

版は `version_type` で表し、`kEmpty` (0) が空のスタックです。`push` と `emplace` は指定した版の末尾に値を足した新しい版を返し、元の版は残します。`pop` は末尾を除いた版を返します。版は同じオブジェクトで作ったものを渡してください。`NDEBUG` でないときは、存在しない版と、空の版の `top` が例外 (`std::out_of_range`) で止まります。

節は 1 つに値、前の版の番号、長さを持ち、`std::deque` に積みます。`top` が返す参照は、後から値を足しても無効になりません。

## 出典と測った値

reinsirk さんの [sirkit-cpp-library](https://github.com/reinsirk/sirkit-cpp-library) の `DataStructure/Persistent_Stack.cpp` (CC0-1.0) の写しです。名前空間を外し、入力の検査は `NDEBUG` のときに省くようにしました。中のコメントと書式は元のままです。

AtCoder ABC273 E で、このクラスを使う提出が手元 (M2、21 ケースの最大) で 60 ms、写しが 46 ms でした。
