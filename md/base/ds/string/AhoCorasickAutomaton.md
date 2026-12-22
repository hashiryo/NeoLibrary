---
title: Aho–Corasick のオートマトン
documentation_of: ../../neo/base/ds/string/AhoCorasickAutomaton.hpp
---

パターンの列から Aho–Corasick のオートマトンを作り、列を 1 記号ずつ読んで、読んだ位置で終わるパターンを引けるようにします。

トライの親と suffix link の配列だけが要るときは、関数の [AhoCorasick](aho_corasick.md) もあります。こちらは遷移の表を返さないので、返すデータは小さくなります。

```cpp
template <class symbol_t> class AhoCorasickAutomaton;
template <class Seq> explicit AhoCorasickAutomaton(const std::vector<Seq>& ps);
int size() const;                           // 状態の数
int initial_state() const;                  // 根 (0)
int transition(int s, symbol_t c) const;    // 状態 s から記号 c を読んだ先
int link(int s) const;                      // suffix link
bool is_accept(int s) const;                // パターンで終わるか
int matched_count(int s) const;             // s で終わるパターンの数 (列を作らない)
std::span<const int> matched(int s) const;  // s で終わるパターンの番号
```

パターンは `std::vector<std::string>` でも、記号の列の列 (`std::vector<std::vector<int>>` など) でも渡せます。記号の型は整数です。文字列を渡したときは、文字を unsigned char の値として扱います。状態 0 が根で、状態の番号は文字列を 0 番から順にトライへ入れたときにできる順です。

遷移の表は、状態の数 × (使う記号の種類 + 1) の大きさで全部の状態に持ちます。欄 0 はパターンに出てこない記号の行き先で、どの状態からも根です。`transition` は記号を構築のときに詰めた番号に直して表を 1 回引くだけで、$O(1)$ です。パターンに無い記号は根へ移ります。記号の値の幅が狭いときは、記号から欄への対応を密な表で持ちます。広いときは昇順に並べた記号の二分探索にするので、1 回の遷移は $O(\log k)$ になります ($k$ は記号の種類)。

`link(s)` は、状態 s の表す列の真の接尾辞のうち、トライにある最長のものの状態です。根の link は 0 です。

`matched(s)` は、状態 s で終わるパターンの番号を、自分の分を先に、次に suffix link をたどった分を並べて返します。同じパターンが重複していれば、その数だけ入ります。番号の列は CSR で持ちますが、作るのは `matched` を初めて呼んだときです。状態ごとの一致の数は構築で求めるので、`is_accept` と `matched_count` だけを使う問題では列を作りません。`a`, `aa`, ..., `a^k` のような重なるパターンがあると、列の長さの合計が状態の数よりずっと大きくなります。

構築は、記号の数の和を $L$、使う記号の種類を $k$ として $O(Lk)$ の時間と $O(Lk)$ の記憶です。記号の幅が広くて二分探索にしたときは、記号を詰める分が $O(L \log L)$ になります。`matched` の列は、初めて呼んだときに列の長さの合計の分だけ作ります。

トライと suffix link の求め方は、[aho_corasick](aho_corasick.md) の遷移の表を全部持つ作りと同じ関数 (`dense`) です。この型は欄を 1 つ空けた幅で呼ぶので、遷移の表がそのまま残ります。

## 今の Library の AhoCorasick との対応

| 今の Library | この型 |
| --- | --- |
| `AhoCorasick(ps)` | コンストラクタ |
| `state_size()` | `size()` |
| `initial_state()` | `initial_state()` |
| `transition(s, c)` | `transition(s, c)` (Library は suffix link をたどるので $O(\text{深さ})$、こちらは表を 1 回引く) |
| `is_accept(s)` | `is_accept(s)` |
| `matched_patterns(s)` | `matched(s)` (Library は `std::vector<int>` を返し、こちらは `std::span<const int>` を返す。並びは同じ) |
| `matched_patterns(s).size()` | `matched_count(s)` |
| なし | `link(s)` (Library は失敗のリンクを公開していない) |

## DFA に渡す

[有限オートマトンの上の DP](../../../algo/count/automata/DFA.md) の状態の値に、この型の状態の番号をそのまま使えます。禁止パターンを含まない列を数えるときは、パターンで終わる状態への遷移を捨てる reject 状態を渡します。

```cpp
AhoCorasickAutomaton<char> ac(patterns);
const int reject = ac.size();
DFA dfa(alphabet, ac.initial_state(),
        [&](int s, char c) { return ac.is_accept(ac.transition(s, c)) ? reject : ac.transition(s, c); },
        [](int) { return true; }, reject);
```
