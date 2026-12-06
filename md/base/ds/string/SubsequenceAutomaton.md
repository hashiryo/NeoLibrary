---
title: 部分列オートマトン
documentation_of: ../../neo/base/ds/string/SubsequenceAutomaton.hpp
---

列の各位置から、次に文字 $c$ が出る位置を $O(1)$ で引く表です。部分列の判定、部分列の DP、2 つの列の LCS の走査に使います。

```cpp
template <int Sigma> class SubsequenceAutomaton;
explicit SubsequenceAutomaton(const std::vector<int>& ids);
template <class Map> explicit SubsequenceAutomaton(const std::string& s, const Map& to_id);
int size() const;                  // 列の長さ n
static constexpr int sigma();      // Sigma
int next(int i, int c) const;      // i 文字目以降で最初に c が出る位置。無ければ n

class RuntimeSubsequenceAutomaton;  // 幅を実行時に受ける形
explicit RuntimeSubsequenceAutomaton(const std::vector<int>& ids, int sigma);
template <class Map> explicit RuntimeSubsequenceAutomaton(const std::string& s, const Map& to_id);
int sigma() const;                 // 幅 (実行時の値)
```

`ids` の値は $0$ 以上 `Sigma` 未満です。文字列の版は、`to_id` が文字を $0$ 以上 `Sigma` 未満に直し、範囲外の文字には $-1$ を返すようにしてください (`-1` の文字は表に入れません)。

```cpp
SubsequenceAutomaton<26> a(s, [](char c) { return c - 'a'; });
int j = a.next(i, c);  // s[i..] で最初に c が出る位置。無ければ s.size()
```

$i$ は $0$ から $n$ まで使えます。$i = n$ は「どの文字も出ない」を表し、どの $c$ でも $n$ を返します。

## 記憶の重さ

表は $(n + 1)$ 行 × `Sigma` 列の `int` で、**$(n + 1) \times \text{Sigma} \times 4$ byte** を使います。$n = 10^6$ で `Sigma` $= 26$ なら 104 MB、`Sigma` $= 2$ でも 104 MB です (`Sigma` は型で決まるので、使わない文字の欄も確保します)。`Sigma` を型で決めたくないときは、下の `RuntimeSubsequenceAutomaton` を使います。

$1$ MB 以上の表は 2 MB 境界に置き、Linux では huge page を頼みます。

## 幅を実行時に受ける形

`RuntimeSubsequenceAutomaton` は、表の幅 `sigma` を実行時の値として持ちます。記憶は同じ $(n + 1) \times \text{sigma} \times 4$ byte ですが、`sigma` を列に出る値の最大から決められるので、文字の種類が少ない列で小さくなります。$n = 10^6$ で `sigma` $= 2$ なら 8 MB です (`SubsequenceAutomaton<26>` は 104 MB)。

```cpp
RuntimeSubsequenceAutomaton a(s, [](char c) { return (int)(c - 'a'); });  // 幅は to_id の値の最大 + 1
RuntimeSubsequenceAutomaton b(ids, 3);  // 値が 0 以上 3 未満の列から。幅を明示する
```

文字列の版は、`to_id` が返す値の最大 $+ 1$ を幅にします ($-1$ の文字は数えません)。`next(i, c)` の `c` が $0 \le c < \text{sigma}$ の外にあるときは、その文字が列に出ないことは分かっているので $n$ を返します (型で受ける形と違い、`assert` で止めません)。

## 中身

構築は $O(n \cdot \text{Sigma})$ です。最後の行 (位置 $n$) をすべて $n$ で埋め、行 $i$ を後ろから作ります。行 $i$ は行 $i + 1$ を写し、文字 `s[i]` の欄だけ $i$ にします (`Sigma` が大きいと、この写しが構築のほとんどを占めます)。

`next(i, c)` は表を 1 回引くだけで $O(1)$ です。

procon-judge の self-string-subsequence-automaton (構築と $5 \times 10^5$ 問を $n = 10^6$ で測る) で、`RuntimeSubsequenceAutomaton` の提出 (`lib-neo-runtime.hpp`) が、`SubsequenceAutomaton<26>` の提出 (`lib-neo.hpp`) と幅を実行時に受ける手書きの表 (`runtime_sigma.hpp`) と書き比べられます。
