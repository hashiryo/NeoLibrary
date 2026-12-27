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
int state(int i) const;                     // i 番目のパターンの状態
bool is_accept(int s) const;                // パターンで終わるか
int matched_count(int s) const;             // s で終わるパターンの数
Matched matched(int s) const;               // s で終わるパターンの番号の列。範囲 for で回せる
```

パターンは `std::vector<std::string>` でも、記号の列の列 (`std::vector<std::vector<int>>` など) でも渡せます。記号の型は整数です。文字列を渡したときは、文字を unsigned char の値として扱います。`transition` にパターンに無い記号を渡すと、根へ移ります。

状態 0 が根で、番号は浅い順です。同じ深さでは、列の辞書順になります。**`link(s)` は必ず `s` より小さい** ので、suffix link に沿った集計は番号の順のループで書けます。根の link は 0 です。

`matched(s)` は、状態 `s` で終わるパターンの番号を、長いパターンから順に並べます。同じパターンが重複していれば、その数だけ、番号の小さい順に入ります。列を作らず、パターンの番号の連結リストをたどるので、`a`, `aa`, ..., `a^k` のような重なるパターンがあっても記憶は増えません。1 回の呼び出しで全部をたどる時間は、列の長さに比例します。

## 例：パターンごとの出現回数

テキストを流しながら着いた状態を数え、深い状態から suffix link の先へ足していきます。重なる出現がいくつあっても、テキストの長さと状態の数に比例する時間で済みます。

```cpp
std::vector<std::string> patterns = {"a", "ab", "bab"};
AhoCorasickAutomaton<char> ac(patterns);
std::vector<int> cnt(ac.size());
int s = ac.initial_state();
for (char c : std::string("ababab")) s = ac.transition(s, c), ++cnt[s];
for (int v = ac.size() - 1; v > 0; --v) cnt[ac.link(v)] += cnt[v];
for (int i = 0; i < 3; ++i) std::cout << cnt[ac.state(i)] << '\n';  // 3, 3, 2
```

## 計算量

記号の数の和を $L$、使う記号の種類を $k$ とします。

- 組み立ては $O(L)$ に、遷移の行を写す分 (int で $2^{20}$ 個ほどまで) が加わります。記号が 64 種類以上のときは、並べ替えの分で $O(L \log L)$ になります。
- 記憶は、記号 1 つあたり 30 byte ほどと、遷移の行の分です。$k$ に比例して増えるのは、行の分だけです。
- `transition` は、状態の数が $2^{20} / (k + 1)$ (小文字の英字だけなら 38000) 以下なら、表を 1 回引くだけの $O(1)$ です。
- 状態がそれより多いと、深い状態では suffix link をたどります。根から始めて列を流すなら、1 文字あたりならし $O(1)$ です。記号が 64 種類以上なら、たどるたびに二分探索が入ります。

## 中身

番号の小さい状態、つまり浅い状態にだけ、遷移の行を持ちます。文字列を流すときにいるのは、ほとんどが浅い状態だからです。深い状態は、子の記号の集合を 64 bit で持ち、子の番号を集合の中の順位から計算します。子が無ければ、自分に無い記号の子を持つ状態まで suffix link を飛ばして進みます。

組み立ては、トライへ 1 文字ずつ入れるのではなく、深さごとに進めます。状態を通るパターンの番号を並べて持ち、次の記号で分けていくので、できた順がそのまま番号になります。同じ文字で始まる状態の suffix link の先は番号の順に並ぶので、大きいトライでも離れた場所を読みに行きません。

全部の状態に遷移の行を持っていた前の作りと、手元の Mac で比べた時間です。

| 入力 | 組み立て | 長さ $10^6$ の列を流す |
| --- | ---: | ---: |
| 26 文字の長さ 10 を 2 万本 | 18.1 → 2.5 ms | 16.5 → 9.7 ms |
| 26 文字の長さ 5 を 20 万本 | 59.5 → 13.1 ms | 42.7 → 19.7 ms |
| 2 文字の長さ 50 を 2 万本 | 16.5 → 12.5 ms | 11.9 → 9.8 ms |
| 4 文字の長さ 1000 を 1000 本 | 35.1 → 9.6 ms | 8.1 → 3.5 ms |

procon-judge の atcoder-abc268-h (パターンの長さの合計は $5 \times 10^5$ 以下) の最大は、Xeon 6975P-C の x64-gcc で 49 ms から 23 ms になりました。今の Library の提出は 148 ms です。

## 今の Library の AhoCorasick との対応

| 今の Library | この型 |
| --- | --- |
| `AhoCorasick(ps)` | コンストラクタ |
| `state_size()` | `size()` |
| `initial_state()` | `initial_state()` |
| `transition(s, c)` | `transition(s, c)` |
| `is_accept(s)` | `is_accept(s)` |
| `matched_patterns(s)` | `matched(s)` (Library は `std::vector<int>` を返す。こちらは順にだけ読める列を返す。並びは同じ) |
| `matched_patterns(s).size()` | `matched_count(s)` |
| なし | `link(s)`、`state(i)` (Library は失敗のリンクもパターンの状態も公開していない) |

## DFA に渡す

[有限オートマトンの上の DP](../../../algo/count/automata/DFA.md) の状態の値に、この型の状態の番号をそのまま使えます。禁止パターンを含まない列を数えるときは、パターンで終わる状態への遷移を捨てる reject 状態を渡します。

```cpp
AhoCorasickAutomaton<char> ac(patterns);
const int reject = ac.size();
DFA dfa(alphabet, ac.initial_state(),
        [&](int s, char c) { return ac.is_accept(ac.transition(s, c)) ? reject : ac.transition(s, c); },
        [](int) { return true; }, reject);
```
