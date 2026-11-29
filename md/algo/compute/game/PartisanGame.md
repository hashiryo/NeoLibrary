---
title: 非不偏ゲームの値 (PartisanGame)
documentation_of: ../../../neo/algo/compute/game/PartisanGame.hpp
---

左と右で打てる手が違うゲーム (非不偏ゲーム) の値を、Conway の 2 進有理数 ([DyadicRational](../../../base/core/algebra/DyadicRational.md)) で求める型です。値は {左の手の値 | 右の手の値} のいちばん簡単な 2 進有理数で、左が有利なほど大きく、0 より大きければ左の勝ちです。

```cpp
template <typename Game, typename F> class PartisanGame {
 PartisanGame(const F& func);
 DyadicRational eval(Game g);  // g の値 (メモする)
};
```

`Game` はゲームの状態の型で、`std::map` の鍵にできること (`operator<` があること) が要ります。`F` は状態を受けて、左が打てる手の並びと右が打てる手の並びの組 `std::pair<std::vector<Game>, std::vector<Game>>` を返すものです。

値が数になるゲーム (どの状態でも、左の手の値の最大が右の手の値の最小より小さいゲーム) だけを扱えます。{0 | 0} のような数でないゲームは表せません。数でない状態を渡すと、`DyadicRational` のコンストラクタの `assert` で止まります (NDEBUG を付けて組むと止まらず、値が決まりません)。

状態の数を $S$、1 つの状態から移れる手の数の最大を $M$ とすると、$O(S M \log S)$ です。

## 例

状態 0 は手がない (値 0)、状態 1 は左だけが 0 に動ける (値 1)、状態 2 は左が 0 に、右が 1 に動ける ({0 | 1} = 1/2) とします。

```cpp
auto f= [](int g) {
 std::vector<int> left, right;
 if(g == 1) left.push_back(0);
 if(g == 2) {
  left.push_back(0);
  right.push_back(1);
 }
 return std::make_pair(left, right);
};
PartisanGame<int, decltype(f)> pg(f);
double value = pg.eval(2).to_double();  // 0.5
```

いくつかの成分を並べたゲームは、成分ごとの値の和で比べます。atcoder-abc229-h のように、盤面を列に分けて、列ごとの値を足した符号で勝敗を決める形で使います。

```cpp
DyadicRational sum(0);
for(int j= 0; j < N; ++j) sum+= pg.eval(column(j));
// sum > 0 なら左 (先手) の勝ち
```

## 中身

`eval` は、まだメモしていない状態について、左右の手の値をすべて求めてから、`DyadicRational` のコンストラクタに渡します。コンストラクタは左右の値の最大と最小を取り、その間にあるいちばん簡単な 2 進有理数を返します。

今の Library の `game/PartisanGame.hpp` と同じ口で、同じ値を返します。今の Library の版は `DyadicRational` も同じヘッダに入っていますが、こちらは数の型なので `neo/base/core/algebra/` に分けています。
