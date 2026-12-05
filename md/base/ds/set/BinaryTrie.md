---
title: 二分トライ (整数の多重集合)
documentation_of: ../../neo/base/ds/set/BinaryTrie.hpp
---

0 以上 $2^W$ 未満の整数の多重集合です。入れる、除く、個数に加えて、xor を掛けた最小と最大、xor を掛けた k 番目が引けます。全体に xor を掛ける操作 ($y$ を $y \oplus x$ に置き換える) は $O(1)$ です。

```cpp
template <int W, class Cnt = int> class BinaryTrie;
// 値の型 U は、W <= 32 なら unsigned int、W > 32 なら unsigned long long
BinaryTrie();                               // 空の多重集合
explicit BinaryTrie(std::size_t max_size);  // 高々 max_size 個を見込んで節の置き場を先に確保する
void insert(U x, Cnt c = 1);                // x を c 個入れる
bool insert_if_absent(U x);                 // x が無ければ 1 個入れて true、あれば何もせず false
Cnt erase(U x, Cnt c = 1);                  // x を c 個除く。実際に除いた個数を返す
Cnt count(U x) const;                       // x の個数
Cnt size() const;                           // 全体の個数
bool empty() const;
void clear();                               // 空にする (節の置き場は残す)
U xor_min(U x) const;                       // y xor x が最小になる要素 y。空でないこと
U xor_max(U x) const;                       // y xor x が最大になる要素 y。空でないこと
U kth(U x, Cnt k) const;                    // y xor x が小さい方から k 番目 (0 始まり) の要素 y。0 <= k < size()
void apply_xor(U x);                        // 全体に xor を掛ける。集合の要素は y xor x になる
U xor_tag() const;                          // 掛けた xor
```

入れる、除く、個数、`xor_min`、`xor_max`、`kth`、`insert_if_absent` は $O(W)$ です。`insert_if_absent` は、葉まで節が続けば何もせずに false を返し、途中で節が切れていればそこから下を作って true を返します。`count` で確かめてから `insert` する形は、無い値を入れるときに 2 回下ります。`insert_if_absent` は 1 回下り、見た節の個数を書き戻してから、切れた所から下を作ります。`xor_min`、`xor_max`、`kth` は要素 y を返すので、xor した値が要るときは `xor_min(x) ^ x` とします。空のときの `xor_min` と `xor_max`、$k \ge \mathrm{size}()$ の `kth` は呼んではいけません (assert で止まります)。

xor を掛ける操作は、掛ける値 tag を 1 つ持つだけで済ませます (遅延)。集合に入っている値を z とすると、外から見た値は z xor tag なので、どの操作も引数に tag を xor してから節をたどり、返す値に tag を xor して戻します。

## 中身

値の最上位の bit から W 段下りる二分トライです。各節は 2 つの子の添字と、その節の下にある値の個数を持ちます。値そのものは持たず、葉までの経路が値を表します。`xor_min` は各段で x の bit と同じ側の子があればそちらへ、無ければ反対側へ下ります。`xor_max` は反対側を先に試します。`kth` は、x の bit と同じ側の子の個数を k と比べて、どちらへ下りるかを決めます。

節は $2^{18}$ 個ずつを 1 つのブロックにして、必要になったときにブロックを足します。ブロックは動かさないので、入れるたびに節の置き場を確保し直すことはありません。除いて空になった葉と、それで空になった途中の節は回収して、次に入れるときに使い回します。同時に入っている値の数が同じなら、入れて除くを繰り返してもメモリは増えません。1 つのブロックは $2^{18}$ 個の節で、`Cnt` が int なら 3 MB あります。Linux では 2 MB 境界に置いて huge page を頼みます。

値が散らばっているときのメモリは、値の数に比例します。[FastSet](FastSet.md) は値の範囲 n を前もって決める 64 分木で、n = $2^{30}$ なら葉の段だけで 128 MB を使います。速さは FastSet のほうが上です。1 回の操作で、FastSet は 64 分木の 4 段ほどをたどるだけなのに対して、二分トライは段ごとに別の節を読む 30 段をたどるためです。

procon-judge の yosupo-set-xor-min ($Q \le 5 \times 10^5$、値は $2^{30}$ 未満) では、手元 (Apple M2 Max、Apple clang) の 12 ケースで algo 時間の最大が 213.5 ms、合計が 1026 ms でした。同じマシンで測った bit64.hpp が 14.9 ms、[FastSet](FastSet.md) を使う lib-neo.hpp が 28.2 ms、ライブラリを使わない手書きの二分トライ trie.hpp が 198.6 ms です。値が $2^{30}$ 未満に収まるなら、値の範囲をすべて持つ 64 分木のほうが速いです。二分トライは、値が 64 bit の全域に散らばるときや、xor を掛けた最大と k 番目、全体に xor を掛ける遅延が要るときに使います。この問題の集合は、既にある値を入れても何もせず、無い値を除いても何もしないので、提出は `insert_if_absent` で入れるか、`count` で確かめてから `insert` で入れています。
