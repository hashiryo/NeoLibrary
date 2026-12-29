---
title: 時間の上のセグ木
documentation_of: ../../neo/base/engine/query/offline_lifetimes.hpp
---

要素の寿命と、時刻つきの問いを先に全部受け取り、足すことだけができる構造で時刻ごとの問いに答えます。寿命つきの要素を時刻のセグ木の節に $O(\log Q)$ 個ずつ載せ、DFS で節に入るときに足し、出るときに `time()` が取った時刻まで `rollback(t)` で戻します。消せない構造（最大値、最頻値、union-find など）でも、要素の消える時刻が分かっていれば、オフラインの削除を手に入れられます。

```cpp
template <class X> struct Timed    { int begin, end; X x; };  // [begin, end) の間だけ生きる要素
template <class X> struct TimedAsk { int time; X x; };        // 時刻 time の問い

template <class S>
concept Rollbackable = requires(S& s, int t) {
  { s.time() } -> std::convertible_to<int>;
  s.rollback(t);
};

template <class S, class Add, class X, class Ask, class Answer>
auto offline_lifetimes(int n_time, S& s, const Add& add,
                       const std::vector<Timed<X>>& items,
                       const std::vector<TimedAsk<Ask>>& asks,
                       const Answer& answer);
```

`items` の要素は時刻 `[begin, end)` の間だけ生きています。`asks` の要素は時刻 `time` の問いです。`add(s, x)` は要素 `x` を状態 `s` に足し、`answer(s, ask.x)` は問いに答えます。答えは `asks` の順に返ります。

構造 `s` は、積んだ履歴の数 `time()` と、`time()` が $t$ だったときの状態に戻す `rollback(t)` だけを持てばよく、足す操作は入口にラムダで渡します。構造が要素の型を知らずに済み、同じ構造を別の要素の型で使えます。`time()` は履歴を積んだ操作の数で、`rollback(t)` の `t` は今の `time()` 以下にします。足しても履歴を積まない操作（合併しなかった `unite` など）があってもかまいません。この口の concept `Rollbackable` は [neo/base/core/util/Rollbackable.hpp](../../core/util/Rollbackable.md) にあり、ここでは読み込むだけです。

```cpp
// 寿命つきの辺を足して、各時刻の連結成分の大きさを答える。
UndoableUnionFind<> uf(n);
std::vector<Timed<std::pair<int, int>>> items;  // {link の時刻, cut の時刻, (u, v)}
std::vector<TimedAsk<int>> asks;                // {時刻, 頂点}
auto ans = offline_lifetimes(n_time, uf,
  [](UndoableUnionFind<>& s, const std::pair<int, int>& e) { s.unite(e.first, e.second); },
  items, asks,
  [](const UndoableUnionFind<>& s, int v) { return s.size(v); });
```

## 中身

1. 問いを時刻の順に並べ、時刻の軸を問いの番号 $0, \ldots, Q-1$ に詰めます。問いの無い時刻に要素を足しても、どの答えも変わりません。
2. 要素の寿命 $b \le t < e$ を、問いの列で最初に時刻 $b$ 以上になる番号 $i_b$ と、最初に時刻 $e$ 以上になる番号 $i_e$ に直し、要素を $i_b$ 以上 $i_e$ 未満の問いに載せます。どの問いの時刻にも生きていない要素は落とします。
3. 要素を、その区間を覆う節に 1 個ずつ配ります。1 個の要素が載る節は $O(\log Q)$ 個です。
4. 節に入るときに `time()` を取り、節の要素を `add` で足し、子に降りて、出るときに `rollback(t)` で戻します。葉では問いに答えます。要素の無い部分木は、今の状態のままその部分木の問いを全部答えて降りません。

時刻の範囲が要素と問いの数に比べて小さければ、時刻から最初の問いの番号を引く表を 1 回作ります。範囲が大きければ（時刻がとびとびなど）、二分探索で引きます。

$N$ を要素の数、$Q$ を問いの数とすると、`add` と `rollback` は $O(N \log Q)$ 回、`answer` は $Q$ 回です。DFS の深さは $\lceil \log_2 Q \rceil$ で、再帰で書いています。DFS の前の状態はそのまま残るので、全時刻で生きる要素は呼ぶ前に 1 回足しておけます（`rollback` は DFS の中で足したぶんだけ戻します）。

## 載る構造

`time()` と `rollback(t)` を持つ構造なら何でも載ります。

- [UndoableUnionFind](../../ds/set/UndoableUnionFind.md)（連結成分、成分の大きさ）
- [UndoablePotentializedUnionFind](../../ds/set/UndoablePotentializedUnionFind.md)（二部グラフの判定、ポテンシャルの制約）
- XOR の基底（足す、戻す）
- ナップサックや数え上げの DP の表（書き換えたセルを積んで戻す）
- 値の多重集合（足す、戻す）

寿命つきの要素をまとめて処理する点では、[巻き戻しつきの Mo's algorithm](RollbackMo.md) と同じ能力の構造に載ります。Mo は問いが区間の形のときに使い、こちらは要素に寿命（足す時刻と消す時刻）があるときに使います。

## 戻す口の決まり

この技と [巻き戻しつきの Mo's algorithm](RollbackMo.md) の状態を受ける `run` は、どちらも `time()` と `rollback(t)` を使います。足しても履歴を積まない操作があっても、呼ぶ側は「いくつ戻すか」を数えずに済みます。

[MoWithUpdates](MoWithUpdates.md) の `apply` と `undo`、[MoOnTree](MoOnTree.md) の `toggle` は、時刻で戻す口ではなく別の能力（更新を当てて戻す、入れて外す）なので、この口には含めません。
