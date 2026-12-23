---
title: 最長増加部分列
documentation_of: ../../neo/algo/optimize/sequence/longest_increasing_subsequence.hpp
---

列 a の最長増加部分列 (LIS) を $O(n \log n)$ で求めます。`strict = false` では長さを広義単調増加で数えます。

```cpp
// LIS の 1 本の添字 (昇順)
template <class T> std::vector<int> longest_increasing_subsequence_indices(const std::vector<T>& a, bool strict = true);
// 各要素が LIS の何番目に使えるかと、番目ごとの候補
template <class T> std::pair<std::vector<int>, std::vector<std::vector<int>>>
longest_increasing_subsequence(const std::vector<T>& a, bool strict = true);
```

長さや 1 本の LIS だけが要るときは、`longest_increasing_subsequence_indices` を使ってください。番目ごとの `vector` を作らないので、長い LIS でも軽くなります。

```cpp
const auto ids = longest_increasing_subsequence_indices(std::vector<int>{2, 1, 4, 5, 3});
// ids = {1, 2, 3}  (a[1] = 1, a[2] = 4, a[3] = 5)
```

LIS の長さを $L$ とします。返すのは (idx, cand) の組で、次の意味です。

- `idx[i]`: `a[i]` を LIS の何番目 (0 始まり) の要素に使えるか。使えない要素は -1。
- `cand[k]`: LIS の $k$ 番目に使える要素の添字を昇順に並べた列。`cand` の要素の数は $L$ です。

`strict = true` では、`idx[i] != -1` の要素は、LIS の 1 本に現れる要素とちょうど同じです。`cand[k]` から 1 つ選び、次の層で添字も値も大きい要素を選ぶ、を繰り返すと LIS を 1 本作れます。そのような要素は `cand[k + 1]` に必ずあります。

## 例

`a = {2, 1, 4, 5, 3}` では、LIS の長さは 3 で、LIS は `{2, 4, 5}` と `{1, 4, 5}` の 2 本です。

```cpp
auto [idx, cand] = longest_increasing_subsequence(std::vector<int>{2, 1, 4, 5, 3});
// idx  = {0, 0, 1, 2, -1}
// cand = {{0, 1}, {2}, {3}}
```

`idx[4] = -1` なので、`a[4] = 3` はどの LIS にも使えません。`cand[0] = {0, 1}` からは `a[0] = 2` を先頭にする LIS と `a[1] = 1` を先頭にする LIS の両方が作れます。

## 使い方

```cpp
std::vector<int> a = {2, 1, 4, 5, 3};
auto [idx, cand] = longest_increasing_subsequence(a);
int L = cand.size();  // LIS の長さ

// LIS に入りうる要素を集める (atcoder-abc354-f の形)
std::vector<int> usable;
for(int i= 0; i < (int)a.size(); ++i)
  if(idx[i] != -1) usable.push_back(i);
```

広義単調増加で数えるときは `longest_increasing_subsequence(a, false)` と書きます。

## strict = false のとき

長さ $L$ は広義単調増加の LIS の長さです。後ろから鎖をつなぐ判定も広義 (`a[i] <= 次の層の値`) で行うので、`idx[i] != -1` の要素は、広義単調増加の LIS の 1 本に現れる要素とちょうど同じです。たとえば `a = {1, 1}` では `idx = {0, 1}`, `cand = {{0}, {1}}` です。今の Library の `misc/longest_increasing_subsequence.hpp` は、ここを狭義でつなぐので `idx = {-1, 1}` を返します (`strict = true` の答えは同じです)。

## 仕組み

前から順に、長さ $k + 1$ の増加部分列の末尾の最小値を `dp[k]` に持つ列を作ります (`dp` は狭義なら狭義単調増加、広義なら広義単調増加)。各要素は二分探索で層に割り当てられ、`idx` の元の値はその層の番号です。二分探索は分岐しない形にし、末尾に足せる要素は探さずに足します。後ろから見て、最後の層の要素と、次の層でいちばん最後に残した要素より値が小さい (広義なら以下の) 要素を残し、残らなかった要素の `idx` を -1 にします。層の中では添字の順に値が広義単調に減るので、次の層でいちばん添字の小さい (値がいちばん大きい) 要素だけを見れば足ります。

`cand` は、残す要素の数を層ごとに数えてから、後ろから順に層の枠へ後ろ向きに書き込むので、`std::reverse` をせずに済みます。要素数が 0 の列 (`a` が空) では、空の `idx` と `cand` を返します。

`longest_increasing_subsequence_indices` は、層の番号を付けたあと、後ろから 1 本だけを拾います。手元 (M2) で、乱数の 50 万要素が 9 ms、増加列が 1.6 ms でした。`longest_increasing_subsequence` は同じ入力で 24 ms と 61 ms で、長い LIS では層ごとの `vector` の確保が時間の大半になります (2026-12-23)。
