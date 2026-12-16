---
title: ハッシュ表 (u64 のキー)
documentation_of: ../../neo/base/ds/hash/HashMap.hpp
---

64 bit の符号なし整数のキーから値への連想配列です。

```cpp
template <class V> class HashMap;
HashMap();
int size() const;
bool empty() const;
bool contains(unsigned long long key) const;
V get(unsigned long long key, V d = V()) const;  // 無ければ d
V& operator[](unsigned long long key);          // 無ければ V() で入れる
void set(unsigned long long key, V v);
bool erase(unsigned long long key);             // あったら true
void clear();
template <class F> void for_each(F&& f) const;  // f(key, value) を入っている数だけ呼ぶ。順番は決まらない
void swap(HashMap& o);
```

キーは u64 の全域を使えます。int や long long のキーは u64 に直して渡します (負の値も別のキーになります)。`V` は、0 の bit 列が `V()` と等しい、trivially copyable な型に限ります (整数、浮動小数点数、それらの `std::array`、それらだけを持つ構造体など)。`std::pair` と `std::tuple` は代入の演算子を自前で持つので trivially copyable でなく、使えません。コピーはできず、move と swap はできます。1 回の操作は期待値で $O(1)$ です。

キーの順序 (前後の要素や k 番目) が要るなら [OrderedSet](../set/OrderedSet.md) を使います。キーが 0 以上 n 未満の整数 (n は $10^7$ ほどまで) で、入っているかと前後の要素だけを見るなら、[FastSet](../set/FastSet.md) の方が速く動きます。

## 中身

開番地法の線形探索で、キーと値を別の配列に 2 の冪の個数だけ並べ、埋まりが半分を超えたら 2 倍にします。キーは bit を反転して持ち、0 を空きの印にするので、calloc や mmap で取った 0 の領域がそのまま空の表になります。反転すると 0 になるキー ($2^{64} - 1$) だけは表の外に置きます。値を別の配列にするので、探しているあいだに触るのはキーの配列だけで済み、1 枠あたりも `int` の値なら 12 byte になります (1 枠に並べると 16 byte)。除くときは、後ろに続く組のうち動かせるものを詰め直すので、墓標を置かず、消したあとも探す長さが延びません。

位置は、表を作るときに steady_clock から取った種をキーに XOR してから 0x9E3779B97F4A7C15 (黄金比の $2^{64}$ 倍) を掛け、その上位 bit で決めます。掛け算は 1 回です。種を XOR するのでキーの差はそのまま残らず、種を知らない入力では、掛ける定数に合わせた衝突を作れません。掛ける数を種から作った乱数の奇数にすると、連続する整数のキーで種との相性が悪いことがまれにあり (100 種のうち 2 種ほど)、探す長さの最大が乱択のキーの 2 倍から 3 倍になりました。定数を黄金比に固定すると、その形でも探す長さは乱択より短く、種を変えても変わりません。

100 万個を入れて全部引いたときの探す長さの最大 (20 種のうちの最大) と平均です。

| キーの形 | 前 (種を足して splitmix64) | 新 (種を XOR して黄金比を掛ける) |
| --- | --- | --- |
| 連続する整数 | 最大 53、平均 1.63 | 最大 5、平均 1.13 |
| u << 32 \| v の組 | 最大 55、平均 1.63 | 最大 50、平均 1.63 |
| $2^{39}$ の倍数 | 最大 50、平均 1.39 | 最大 56、平均 1.12 |
| 上位の bit だけが違う | 最大 41、平均 1.62 | 最大 43、平均 1.38 |
| 等差数列 (256279 刻み) | 最大 56、平均 1.63 | 最大 70、平均 1.63 |
| 乱択 | 最大 53、平均 1.63 | 最大 48、平均 1.63 |

2 MB 以上の表は、Linux では 2 MB 境界に取って huge page を頼みます。ばらばらの位置を引く表なので、TLB の外れが減ります。

方式は procon-judge の yosupo-associative-array で比べて選びました ($Q = 10^6$、最大は 99 万個の新しいキーを入れ続けるケース)。今の形にすると、手元 (Apple M2 Max、Apple clang) の lib-neo の時間は、最大のケースで前の版の 0.75 倍、全ケースの合計で 0.76 倍です。lp_hp と比べると合計で 0.82 倍、最大のケースで 0.93 倍です。端点の組 ($u << 32 \mid v$) を引いてから書き換える使い方では、最小全域森と二部判定が持っていた 12 byte 枠の開番地法の表と同じ時間です (1.00 倍から 1.03 倍)。乱数を混ぜるハッシュを渡した std::unordered_map は、EPYC 9V74 の x64-gcc で lp_hp の 8.6 倍、std::map は 22 倍かかりました。Swiss table の形は、全ケースの合計では 2 割近く速かったものの、最大のケースの順は CPU で入れ替わり、消去に墓標が要るので、短く書ける線形探索にしました。記録は algo-notes の notes/associative-containers.md にあります。
