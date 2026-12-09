---
title: Prüfer 列
documentation_of: ../../neo/base/ds/tree/prufer_code.hpp
---

木と Prüfer 列 (長さ $n - 2$ の列) を相互に変換します。頂点は $0$ から $n - 1$ の番号で、木と列は 1 対 1 に対応します (Cayley の公式: $n$ 頂点の木は $n^{n-2}$ 個)。

```cpp
template <EdgeRange Es> std::vector<int> prufer_code(int n, const Es& edges);
std::vector<int> prufer_code(const Tree& tree);
std::vector<std::pair<int, int>> prufer_decode(const std::vector<int>& code);
```

| 関数 | 返すもの |
| --- | --- |
| `prufer_code(n, edges)` | 辺の列の Prüfer 列。長さ $n - 2$ ($n = 1, 2$ では空) |
| `prufer_code(tree)` | 骨格 [Tree](Tree.md) の Prüfer 列 |
| `prufer_decode(code)` | 列の表す木の辺。$n - 1$ 本 |

辺の列は [EdgeRange](../../core/graph/EdgeRange.md) なら何でも渡せます。木 (連結で、自己ループと多重辺がない) を前提にします。`prufer_code(tree)` は森 (根が複数) には使えません。

`prufer_decode` が返す辺は、葉を剥がした順に (葉, 隣) の順で、最後の 1 本が残った 2 頂点を結ぶ辺です。順序を決め打ちたいときは、呼ぶ側で各辺を (小さい方, 大きい方) に直して並べ替えてください。長さ 0 の列は $n = 1$ の木とも読めるので、復号は $n \ge 2$ のときだけ使います。

どれも $O(n)$ の時間と $O(n)$ の記憶です。

## 中身

符号化は、次数 1 の頂点のうち番号が最小のものを $n - 2$ 回剥がし、剥がした頂点の隣を並べます。頂点ごとに次数と残った隣の番号の xor を持ち、次数 1 の頂点では xor がそのまま唯一の隣になります。

番号が最小の葉は、次の 2 つの小さい方を取ります。

- **pending:** 走査の添字より小さい所で新しく葉になった頂点。剥がすたびに高々 1 個できるので、次の 1 手で使い切る
- **scan:** 走査の添字から上へ進み、最初に見つかる葉。添字は前にしか進まない

新しく葉になった頂点が走査の添字より大きければ、走査がそのうち見つけるので何もしません。これで走査の添字は $0$ から $n - 1$ まで一度しか進まず、全体が $O(n)$ になります。

新しく葉になった頂点の番号が小さいときに、走査の添字をそこへ戻して毎回番号の小さい側から走査し直す形は、二分木のように葉と親が交互に現れる形で $O(n^2)$ になります (1 頂点あたり 10 µs ほどかかりました)。

復号も同じ辿り方で、列の値を次数に足してから葉を剥がします。最後に次数 1 の 2 頂点を結んで終わります。

procon-judge の self-tree-prufer-code (符号化と復号を $n = 10^6$ の形で測る) で書き比べます。
