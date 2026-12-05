---
title: 並列二分探索 (全体二分)
documentation_of: ../../neo/base/engine/query/parallel_binary_search.hpp
---

問いをまとめて二分します。問い $i$ ごとに「状態を更新 $0$ 個から当て直して、更新 $t$ までで条件が満たされるか」を `check(i)` で聞き、満たされる最小の $t$ を返します。1 段ごとに、まだ幅のある問いの真ん中の $t$ を全部集め、$t$ の小さい順に更新を当て直すので、更新は段ごとに高々 1 回ずつしか当たりません。

```cpp
template <class Init, class Upd, class Check>
std::vector<int> parallel_binary_search(int q, int ok, int ng, const Init& init, const Upd& upd, const Check& check);
```

問い $i$ の答えは、`check(i)` が初めて真になる更新の数 $t$ ($ok \le t < ng$) です。真にならなければ $ng$ が返ります。$ng$ は「無い」を表す番兵で、$ng$ そのものは答えになりません。

`check(i)` は、更新を 0 から $t-1$ まで当てた状態で問い $i$ が満たされるかを返します。$t$ について偽が続いたあと真になる (単調) ことが前提です。`init()` は状態を更新 $0$ 個の状態に戻し、`upd(t)` は $t$ 番目 (0 始まり) の更新を当てます。枠組みが呼ぶのは、`upd` が 0 から $ng-2$ までと、`check` が $ok$ から $ng-1$ までです。答えに $ng$ を番兵として使うため、更新は $ng-1$ 本以上あるようにします。

```cpp
// 辺を 1 本ずつ足して、u と v が連結になるまでに足した本数を答える (無ければ -1)。
UnionFind uf(n);
auto init = [&]() { std::fill(uf.p.begin(), uf.p.end(), -1); };
auto upd = [&](int t) { uf.unite(edges[t].first, edges[t].second); };
auto check = [&](int i) { return uf.same(qs[i].first, qs[i].second); };
// 答えは 0 以上 m 以下、無ければ m + 1。
std::vector<int> res = parallel_binary_search(q, 0, m + 1, init, upd, check);
for (int i = 0; i < q; ++i) ans[i] = res[i] <= m ? res[i] : -1;
```

`upd` は $t$ の昇順に 1 回ずつ呼ばれます。`check` は、段の中で $mid$ の昇順に見た問いの順に呼ばれます。`init` と `upd` と `check` は、外の状態を書き換えるラムダをそのまま渡せます。1 段の問いの並べ方は次のとおりです。値域 $ng - ok$ が問いの数に比べて小さければ $mid$ を数えて前詰めにします。広ければ $mid$ で並べ替えます。

$R = ng - ok$ とすると、段の数は $\lceil \log_2 R \rceil$ で、1 段あたり `init` が 1 回、`upd` が高々 $ng - 1$ 回、`check` が高々 $q$ 回です。更新 1 回と判定 1 回の費用を $U$、$C$ とすると、全体で $O(\log R \cdot (ng \cdot U + q \cdot C))$ です。状態を初めに戻す費用は段の数だけかかります。

## maspy さんの口との違い

maspy さんの `ds/offline_query/parallel_binary_search.hpp` は `(Q, ok, ng, init, upd, check)` で、`check` が成り立つぎりぎりの更新の数 (真から偽に変わる境目) を返します。こちらは偽から真に変わる境目を返します。判定の向きが逆なだけで、段の回し方は同じです。向きは、連結になる最初の時刻や区間の $k$ 番目のように「初めて満たされる」を答える問題に合わせて選びました。`init` が状態を初めに戻す点は同じで、更新の数は `ng - 1` 本以上にします (maspy さんは $\max(ok, ng)$ 本を前提にしています)。

## 使うときの目安

- 判定が更新の数について単調で、同じ更新の列を問いの間で共有できるときに使います。問いごとに状態を作り直す実装より、更新を当てる回数が段の数分の 1 になります。
- 問いが独立で、更新の列を共有しないなら、普通の二分探索のほうが軽くなります。
- 要素の寿命 (足す時刻と消す時刻) を処理する [時間の上のセグ木](offline_lifetimes.md) とは役割が違います。こちらは判定の単調性を使い、問いごとの答えの境目を探します。
- 区間クエリを端点の移動で処理する [Mo's algorithm](Mo.md) とも別で、状態は時刻の軸に沿ってだけ進みます。
