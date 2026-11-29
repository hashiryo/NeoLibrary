---
title: 平方分割 (区間の chmin、chmax、加算、和、個数)
documentation_of: ../../neo/base/ds/range/SortedPerBucket.hpp
---

1 つの列に、区間の `chmin`、`chmax`、加算、和、個数を好きな順で行います。列を $B$ 個ずつのバケットに分け、バケットごとに値を並べた列とその累積和を持つ平方分割です。

```cpp
template <class T, std::size_t B = 700> class SortedPerBucket {
  explicit SortedPerBucket(std::size_t n);                            // 0 で埋める
  explicit SortedPerBucket(const std::vector<T>& a);
  std::size_t count(std::size_t l, std::size_t r, T ub) const;        // a[i] < ub の個数
  std::size_t count(std::size_t l, std::size_t r, T lb, T ub) const;  // lb <= a[i] < ub の個数
  T sum(std::size_t l, std::size_t r) const;                          // 和
  T sum(std::size_t l, std::size_t r, T ub) const;                    // a[i] < ub の和
  T sum(std::size_t l, std::size_t r, T lb, T ub) const;              // lb <= a[i] < ub の和
  void set(std::size_t k, T x);
  T get(std::size_t k) const;
  T operator[](std::size_t k) const;
  void add(std::size_t l, std::size_t r, T v);      // a[i] += v
  void chmin(std::size_t l, std::size_t r, T ub);   // a[i] = min(a[i], ub)
  void chmax(std::size_t l, std::size_t r, T lb);   // a[i] = max(a[i], lb)
  void chclamp(std::size_t l, std::size_t r, T lb, T ub);  // a[i] = clamp(a[i], lb, ub)
};
```

区間はすべて `[l, r)` の半開区間です。1 回の操作は $O(B + n/B)$、構築は $O(n \log B)$ です。`count` と `sum` の上限は半開区間の上端 (`a[i] < ub`) で、`lb` と `ub` は `lb <= ub` で使います。

バケット全体への `chmin`、`chmax`、加算は遅延として持つだけにして、端の半端なバケットだけ直に書き換えて並べ直します。値は `clamp(a[i], lb, ub) + add` として持ちます。遅延の番兵に `std::numeric_limits<T>::max() / 2` を使うので、値と、バケットの和と全体の和が `T` に収まる範囲で使ってください。

```cpp
SortedPerBucket<i64> spb(a);
spb.chmin(1, 4, 3);                      // a[1], a[2], a[3] = min(a[i], 3)
spb.add(2, 5, -1);                       // a[2], a[3], a[4] -= 1
i64 s = spb.sum(0, 5, 2);                // a[i] < 2 の和
std::size_t c = spb.count(0, 5, 0, 3);   // 0 <= a[i] < 3 の個数
```
