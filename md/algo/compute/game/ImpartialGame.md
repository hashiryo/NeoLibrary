---
title: 不偏ゲームの Grundy 数 (ImpartialGame)
documentation_of: ../../../neo/algo/compute/game/ImpartialGame.hpp
---

左右どちらの手番でも打てる手が同じゲーム (不偏ゲーム) の Grundy 数を、再帰とメモで求める型です。Grundy 数は、そこから移れる状態の Grundy 数に現れない最小の非負整数 (mex) です。いくつかのゲームを並べたときは、Grundy 数の XOR が 0 かどうかで勝敗が決まります。

```cpp
template <typename Game, typename F> struct ImpartialGame {
 std::map<Game, unsigned> mp;
 F f;                                   // Game -> std::vector<Game>
 ImpartialGame(const F& func);
 unsigned eval(Game g);                 // g の Grundy 数 (メモする)
 static unsigned mex(std::vector<unsigned> s);  // s に現れない最小の非負整数
};
```

`Game` はゲームの状態の型で、`std::map` の鍵にできること (`operator<` があること) が要ります。`F` は状態を受けて、そこから 1 手で移れる状態の並び `std::vector<Game>` を返すものです。同じ状態を 2 回目からはメモした値を返すので、同じ型のオブジェクトを使い回してください。

状態の数を $S$、1 つの状態から移れる手の数の最大を $M$ とすると、$O(S M (\log S + \log M))$ です。再帰の深さは、いちばん長い手順の長さです。

`mex` はクラスのメンバなので、提出にグローバルの `mex` があっても、`using namespace std` があっても、名前はぶつかりません (確かめてあります)。

## 例

石が `g` 個ある山から 1 個か 2 個を取るゲームの Grundy 数です。

```cpp
auto f= [](int g) {
 std::vector<int> ret;
 if(g >= 1) ret.push_back(g - 1);
 if(g >= 2) ret.push_back(g - 2);
 return ret;
};
ImpartialGame<int, decltype(f)> ig(f);
int grundy = ig.eval(10);  // 10 % 3 = 1
```

いくつかの山を並べたゲームは、それぞれの Grundy 数を XOR して 0 なら負けです。

```cpp
int sum = 0;
for(int g: piles) sum ^= ig.eval(g);
// sum == 0 なら手番の側の負け
```

## 中身

`eval` は、まだメモしていない状態について、移れる状態の Grundy 数をすべて求めてから `mex` を取ります。`mex` は並びを整列して重複を除き、小さいほうから見て添字と値が食い違う所を返します。値の並びは書き換えてよいので、呼ぶ側で move して渡しています。

今の Library の `game/ImpartialGame.hpp` と同じ口で、同じ値を返します。
