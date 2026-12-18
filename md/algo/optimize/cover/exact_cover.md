---
title: exact cover (主の列と従の列)
documentation_of: ../../neo/algo/optimize/cover/exact_cover.hpp
---

主の列 (番号が `0` 以上 `primary` 未満の列) をちょうど 1 回、従の列 (番号が `primary` 以上 `primary + secondary` 未満の列) を高々 1 回覆う行の集合 (exact cover) をすべて列挙します (Knuth の Algorithm X)。行を選ぶと、その行と列を共有する行は残っている行から落ちます。次に選ぶ列は、残っている行がいちばん少ない主の列 (MRV) です。

```cpp
template <class F>
void exact_cover(int primary, int secondary, const std::vector<std::vector<int>>& rows, const F& out);
```

- `rows[i]` は行 `i` が覆う列の番号の列です。同じ行の中に同じ列は 2 回出しません。列の番号は `0 <= c < primary + secondary` で、外れている行や同じ列を 2 回含む行は `assert` で止まります。
- 見つけた被覆ごとに、選んだ行の番号を `selected` (`std::vector<int>&`) に入れて `out(selected)` を呼びます。`selected` は探索で選んだ順です。
- `out` が `bool` を返す型なら、`false` を返した時点で探索を止めます。`void` を返す型なら、すべての被覆を渡します。
- 主の列を 1 つも覆わない行 (空の行や、従の列だけを覆う行) は選びません。同じ列を覆う行が複数あるときは、行の番号が違うので別の被覆になります。
- 主の列が 0 列なら、空の被覆 (`selected` が空) を 1 回だけ `out` に渡します。主の列があるのに使える行が無ければ、1 回も呼びません。

## 例

主 3 列、従 1 列の小さな例です。

```cpp
std::vector<std::vector<int>> rows = {{0, 1}, {1, 2}, {0, 2, 3}, {2, 3}};
exact_cover(3, 1, rows, [](const std::vector<int>& sel) {
  // sel は {0, 3} の 1 つだけ (rows[0] と rows[3] が列 0,1,2 と従の列 3 を覆う)
});
```

数を数えるときは `out` で足します。

```cpp
long long cnt = 0;
exact_cover(primary, secondary, rows, [&](const std::vector<int>&) { ++cnt; });
```

最初の 1 つが見つかったら止めるときは、`out` から `false` を返します。

```cpp
bool found = false;
exact_cover(primary, secondary, rows, [&](const std::vector<int>& sel) {
  found = true;
  return false;
});
```

## 従の列の使い方

従の列は高々 1 回覆う列です。選んでも選ばなくてもよく、2 回以上は覆えません (その列を覆う行は最大 1 つです)。

- ABC 345 D の敷き詰め: 盤のマスを主の列にし、タイルを従の列にします。使わないタイルがあってよいので、タイルは従の列になります。
- N クイーン: 行と列を主の列にし、2 つの斜めを従の列にします。どの斜めも 1 つ以下のクイーンしか持ちません。

## ABC 345 D の組み立て

ABC 345 D (N <= 7 枚の長方形のタイル、H x W <= 10 x 10 の盤、タイルは回転してよく、使わないタイルがあってよい) は次のように書けます。敷き詰められるかだけを知りたいので、`out` から `false` を返して最初の被覆で止めます。

```cpp
bool can_tile(int H, int W, const std::vector<std::pair<int, int>>& tiles) {
  const int N = (int)tiles.size();
  std::vector<std::vector<int>> rows;
  for (int i = 0; i < N; ++i) {
    const int a = tiles[i].first, b = tiles[i].second;
    for (int t = 0; t < 2; ++t) {
      const int h = t ? b : a, w = t ? a : b;
      if (t && a == b) break;
      for (int r = 0; r + h <= H; ++r)
        for (int c = 0; c + w <= W; ++c) {
          std::vector<int> row;
          for (int dr = 0; dr < h; ++dr)
            for (int dc = 0; dc < w; ++dc) row.push_back((r + dr) * W + c + dc);
          row.push_back(H * W + i);
          rows.push_back(row);
        }
    }
  }
  bool ok = false;
  exact_cover(H * W, N, rows, [&](const std::vector<int>&) {
    ok = true;
    return false;
  });
  return ok;
}
```

主の列はマスの H * W 列です (マス `(r, c)` が `r * W + c`)。従の列はタイルの N 列です (i 枚目が `H * W + i`)。行はタイル i を向き `(h, w)` で左上 `(r, c)` に置いたときの、覆うマスとそのタイルの列です。使わないタイルの従の列は、覆われないまま残ります。

## 計算量と作業領域

時間は探索の木の節の数に比例します (最悪は指数時間です)。主の列の数を $P$、従の列の数を $S$、使える行 (主の列を 1 つ以上覆う行) の数を $R$、列の数を $C = P + S$ とします。1 節の手数は、MRV の列を選ぶのに残っている主の列の数 × $\lceil R / 64 \rceil$ 語のビット積と popcount です。行を選ぶたびに $\lceil R / 64 \rceil$ 語と $\lceil P / 64 \rceil$ 語を書き換えます。

作業領域は、列を覆う行のビット列が $C \lceil R / 64 \rceil$ 語、行が覆う列のビット列が $R \lceil C / 64 \rceil$ 語、行と衝突する行 (その行自身を含む) のビット列が $R \lceil R / 64 \rceil$ 語です。探索の深さごとに $\lceil R / 64 \rceil + \lceil P / 64 \rceil$ 語も持ちます。まとめると約 $(R^2 + 2RC)/8$ byte で、$R = 2000$、$C = 500$ なら 700 KB ほどです。衝突する行のビット列を作る前計算に、行の長さの和 × $\lceil R / 64 \rceil$ 語かかります。

列と行の数の上限は置いていません。手元では主 400 列と従 100 列と行 2000 本 (総要素数 8120) の入力が数 ms で終わりました (procon-judge の self-exact-cover の seed_018)。行の数が数千を超えると、$R^2$ の記憶域と MRV の走査が重くなります。行が 1 万を超えるような疎な入力では、行と行の衝突のビット列を持たない dancing links のほうが記憶域は少なくて済みます。

## 形の比べ

Apple M2 Max、nice -n 19、load average 16.9 (1 分) と 15.6 (5 分) と 12.9 (15 分) で測りました。単位は ms で、1 回の計測です。比べたのは、素直な参照 (used の配列と列ごとの行の並びをなめる Algorithm X)、dancing links (節点を配列の添字で持ち、リンクを付け替える)、このヘッダ (ビット列) の 3 つです。

self-exact-cover の 20 ケース (すべての被覆を数える) の合計と、重い 4 ケースです。

| 形 | 合計 | seed_012 (3 x 20 ペントミノ) | seed_014 (N クイーン 12) | seed_015 (8 x 8 ドミノ、被覆なし) | seed_019 (乱択 3 つ組、被覆なし) |
| --- | --- | --- | --- | --- | --- |
| 素直な参照 | 920.2 | 351.9 | 325.4 | 143.3 | 74.7 |
| dancing links | 235.0 | 68.7 | 61.9 | 84.7 | 10.8 |
| このヘッダ | 82.4 | 7.1 | 22.0 | 47.2 | 4.3 |

- このヘッダは素直な参照より合計で 11.2 倍、dancing links より 2.9 倍速いです。seed_012 では、それぞれ 49.3 倍と 9.6 倍です。
- dancing links はリンクの付け替えで列の行を 1 本ずつ落とすので、行の多い列ではビット列の形に負けます。seed_012 は 1 列あたりの行が多く、差が大きくなりました。

atcoder-abc345-d の 20 ケース (最初の被覆で止める) です。素直な DFS は、左上の空きマスにタイルの左上を合わせて置いていくこの問題専用の形です。dancing links とビット列の形は、同じ置き方の行を作って exact cover として解きます。

| 形 | 合計 | seed_018 (6 x 7 に 1 x 2 が 7 枚) | seed_017 (10 x 10 に 4 x 4 が 4 枚と 3 x 4 が 3 枚) |
| --- | --- | --- | --- |
| 素直な DFS | 25.0 | 21.7 | 0.21 |
| dancing links | 513.3 | 468.6 | 5.25 |
| ビット列 (このヘッダと同じ形) | 64.0 | 59.6 | 0.37 |

- exact cover にした 2 つの形のうちでは、ビット列の形が dancing links より 8.0 倍速いです。素直な DFS はこの問題専用の形なので、全体ではビット列の形より速いです。

## 確かめたこと

- 行の数が 18 以下の乱択 1500 seed で、行の部分集合の全探索と被覆の数と被覆の集合が一致しました。主の列だけ、従の列あり、列 0 本、行 0 本、空の行、重複する行、従の列だけを覆う行、被覆のない入力を含みます。
- `out` が `false` を返したあとに `out` が呼ばれないことを、返す位置を 0 から 3 回目まで変えて確かめました。ASan と UBSan でも同じ乱択が通りました。
- procon-judge の self-exact-cover と atcoder-abc345-d で、参照実装と愚直解 (行または置き方の部分集合の全探索) を各 1300 seed で突き合わせ、食い違いは 0 でした。2 問の提出 (reference と lib-neo) は手元の全 20 ケースで AC でした。
- arm の c++ と x86_64 の `clang++ -arch x86_64 -march=x86-64-v3` の `-fsyntax-only` が通りました。`using namespace std` のハーネスでも組めました。
