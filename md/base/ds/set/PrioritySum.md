---
title: 上位 k 個の和 (PrioritySum)
documentation_of: ../../neo/base/ds/set/PrioritySum.hpp
---

多重集合に値を足し、消しながら、上位 k 個の和と k 番目の値を $O(\log n)$ で答えます。`Max = false` にすると、小さいほうから k 個を対象にします。

```cpp
template <class T, bool Max = true> class PrioritySum {
  explicit PrioritySum(int k = 0);
  void insert(const T& x);
  void erase(const T& x);
  T sum() const;
  T kth();
  void set_k(int k);
  int k() const;
  int size() const;
};
```

`Max = true` のとき、`sum()` は大きいほうから `k` 個の値の和で、`kth()` は `k` 番目に大きい値です。`Max = false` のときは、小さいほうから `k` 個が対象で、`kth()` は `k` 番目に小さい値です。要素が `k` 個より少なければ、`sum()` は全部の和になります。

- `k` は 0 以上です。`k = 0` のときは `sum()` が 0 で、`kth()` は呼びません。
- `erase(x)` は、`x` が入っていることが前提です。同じ値がいくつあってもかまいません。
- `kth()` は、`1 <= k <= size()` のときに呼びます。
- `set_k(k)` は対象の個数を変えます。$|\Delta k|$ 個ほどの要素をヒープの間で移すので、この操作だけは $O(|\Delta k| \log n)$ です。

```cpp
PrioritySum<long long> ps(2);
for (int i = 0; i < 4; ++i) ps.insert(0);
ps.insert(5);  // {0, 0, 0, 0, 5}
ps.sum();      // 5 (上位 2 個は 5 と 0)
ps.erase(0);   // 0 を 1 つ消す
ps.insert(3);  // {0, 0, 0, 3, 5}
ps.kth();      // 3 (2 番目に大きい値)
ps.sum();      // 8
ps.set_k(1);
ps.sum();      // 5
```

AtCoder ABC306 E (Best Performances) のように、数列の 1 点を書き換えるたびに上位 k 項の和を出す問題で使います。

## 中身

上位 k 個の要素を `hi` に、残りを `lo` に持ちます。`Max = true` のとき、`hi` は最小ヒープ (先頭が上位 k 個のうち最小、つまり k 番目) で、`lo` は最大ヒープです。消した要素は元のヒープからすぐには除かず、削除用のヒープに値で積んで、先頭に来たときに読み飛ばします。`insert` と `erase` のあとに、`hi` の有効な要素の数が `k` になるようにヒープの先頭どうしを移します。`hi` の先頭がそのまま k 番目の値になるので、`kth()` はヒープの整理だけで $O(1)$ です。

実装は自分で書きました。参考にした公開の実装は ei1333 の priority-sum-structure、suisen の priority_sum、maspy の slide_split_sum で、コードは写していません。

乱択で `std::multiset` の参照と突き合わせました。`Max` の両側で 200 seed、各 300 操作 (重複する値、消す値の重複、`set_k` による k の変化を含む) で、`sum()`、`size()`、`kth()` が一致しました。AtCoder ABC306 E の例 (10 回の更新) の出力とも一致しました。
