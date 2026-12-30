---
title: 列の木 (塊の形)
documentation_of: ../../neo/base/ds/seq/Sequence.hpp
---

列を切り貼りしながら、区間の積、区間への作用、区間の反転を扱う木です。1 つの節に連続する値の配列 (塊) を持たせ、木が扱う節の数を値の数の塊の大きさ分の 1 ほどにします。構造体 `M` は [SegmentTree](../range/SegmentTree.md) と同じ決まりで渡します。

- モノイド: `using T`、`static T ti()`、`static T op(T a, T b)`
- 作用: `using E`、`static void mp(T& v, E x)` か `mp(T& v, E x, int len)` (len は区間の長さ)、`static void cp(E& pre, E suf)`

`mp` が `bool` を返す作用 (Segment Tree Beats) は受けません。`M` の代わりに `int` などの型を渡すと、値を並べるだけの列になります。可換でないモノイドを反転するときは逆順の積も持ちます。`M` に `using commute = void;` を書くと、それを省きます。永続にはできません。永続にするなら [WeightBalancedTree](WeightBalancedTree.md) を使ってください。

```cpp
template <class M, bool REV = false, int B = 0> class Sequence;  // B は塊の大きさ (0 なら型から決める)
Sequence();
explicit Sequence(int n, const T& v = T());
Sequence(const std::vector<T>& v);
template <class It> Sequence(It bg, It ed);
int size() const;
bool empty() const;
void clear();
static void reset();                 // この型の木を全部捨てて、置き場を空にする
std::pair<Sequence, Sequence> split(int k);              // 先頭の k 個と残り (この列は空になる)
std::tuple<Sequence, Sequence, Sequence> split3(int a, int b);  // [0, a)、[a, b)、[b, n) (この列は空になる)
Sequence operator+(R&& rhs);                             // つなげた列 (両方とも空になる。const の側は写す)
Sequence& operator+=(R&& rhs);                           // rhs は空になる (const なら写す)
void insert(int k, const T& v);
T erase(int k);                      // k 番目を消して返す
void push_back(const T& v);
void push_front(const T& v);
T pop_back();
T pop_front();
T get(int k);
T operator[](int k);
void set(int k, const T& v);
void mul(int k, const T& v);         // k 番目を op(今の値, v) にする (モノイドがあるとき)
T prod(int l, int r);                // op(a[l], ..., a[r-1])。空なら ti() (モノイドがあるとき)
T all_prod() const;
void apply(int l, int r, const E& x);  // (作用があるとき)
void reverse();                      // 列の全体を反転 (REV のとき)
void reverse(int l, int r);          // [l, r) を反転 (REV のとき)
std::vector<T> dump();
```

どの操作も、木の深さと塊の大きさの和に比例する手間です。同じ型の木は節と塊の置き場を共有するので、別の木どうしで切り貼りできます。

列をコピーすると中身ごと写すので、写した列を書き換えても元は変わりません (`std::vector` と同じで、$O(n)$ かかります)。ムーブすると元は空になります。`split`、`split3`、`+`、`+=` は、毎回写さないように中身を移すので、元の列は空になります。`const` の列を渡したときだけ写します。元を残したいときは、先にコピーしてから使ってください。`a + a` や `a += a` のように同じ列をつなぐと、片方を写します。

列を捨てても (スコープを抜けても)、節は置き場に残ります。代入で上書きした中身と、`clear()` で空にした中身の節は、置き場に戻して使い回します。テストケースごとに列を作り直すときや、短い列をたくさん作っては捨てるときは、切れ目で `Sequence<M>::reset()` を呼んで置き場を空にしてください。塊は値が 1 個でも決まった大きさを取るので、20 個の `long long` の列で 1 本 1 KB ほど残ります。

`monoid::AffineSum<ZMod<P>>` (法が定数の 1 次関数と区間和、[monoid/Affine](../../core/algebra/monoid/Affine.md)) を渡すと、塊の大きさが 512 になり、塊の中の和と作用を AVX2 で回します。

## 使い分け

- 永続にするときは [WeightBalancedTree](WeightBalancedTree.md) を使います。
- 可換でない列 (1 次関数の合成や行列の積など) を何度も反転するときも [WeightBalancedTree](WeightBalancedTree.md) の方が速いです。反転で入れ替えた塊の、順と逆順の積を塊の長さだけ求め直すためです。
- ほかは、この型が速いです。

手元 (M2) で、長さ 20 万の列に、挿入か削除、区間の積、(あれば) 区間への作用と反転を同じ割合で 20 万回行った時間は次のとおりです。3 × 3 の行列だけは、長さも回数も 10 万です。

| 値と op | 反転 | Sequence | WeightBalancedTree |
| --- | --- | ---: | ---: |
| 64 bit の和 | なし | 76 ms | 172 ms |
| 64 bit の和 | あり | 290 ms | 386 ms |
| 区間に足す、区間の最小 | なし | 190 ms | 401 ms |
| 区間に足す、区間の最小 | あり | 363 ms | 495 ms |
| 1 次関数の合成 | なし | 212 ms | 253 ms |
| 1 次関数の合成 | あり | 556 ms | 412 ms |
| 2 × 2 の行列の積 | なし | 357 ms | 371 ms |
| 2 × 2 の行列の積 | あり | 1117 ms | 859 ms |
| 3 × 3 の行列の積 | なし | 259 ms | 283 ms |
| 3 × 3 の行列の積 | あり | 929 ms | 623 ms |

CI の x64-gcc でも、行列の積の列を反転する self-seqtree-matrix-composite は、WeightBalancedTree が 445 ms、この型が 672 ms です (Xeon Platinum 8573C、ケースの最大)。

## 中身

木の部分は treap で、優先度の乱数の種は起動の時刻から取ります。塊の大きさ (CAP) は値の大きさから決めます (16 から 128)。塊の長さは、列の両端を除いて下限 (MIN、CAP の 4 分の 1) 以上に保ちます。併合では、境目の塊のどちらかが MIN より短いあいだ、2 つが 1 つの塊に収まればまとめ、収まらなければ 2 つの塊で長さを半分ずつに分け直します (各節に、部分木の左端と右端の塊の長さを持つ)。満杯の塊への挿入は塊を半分ずつに割り、空になった節は外します。

区間の積と作用は形を変えずに根から下り、端の塊だけを触ります。節には、子へ配る遅延と、自分の塊へ当てる遅延 (作用と反転の印) を別に持ちます。塊の反転の印は、配列を並べ替えずに添字を読み替えます。作用のあとの節は、長さも並びも変わらないので、積だけを求め直します。

区間の反転は、両端の塊のうち区間の外にある部分を逆順にして互いの塊へ移してから、塊の境目で割って印を付けます (Library Checker の nandhagk の 402977 の方法)。こうすると塊を割らずに済みます。移したあとの塊が CAP を超えるときだけ区間の端で塊を割り、MIN より短くなった塊は、つなぎ直すときに隣の塊とまとめます。移す 2 つの塊は、反転の印を残したまま外の部分だけを書き換えます。外の部分のうち短い方だけを一時の配列に写し、長い方は写し先へ直接写します。塊の境目で割るときは、両端の塊へ下りた 2 本の道を下からたどり、根から下り直しません (1 本目で左端の塊の前で割り、2 本目は右の木に残る節だけをたどって右端の塊の後ろで割る)。下りた向きは下りの途中で記録し、2 本の道を並べ直すときに使います。下限を保たないと、反転を続けるうちに短い塊が増えて節が増えます (dynamic-sequence の反転だけのケースで、平均の長さが 37 まで縮んだ)。

`monoid::AffineSum<ZMod<P>>` のときは、塊の大きさを 512、下限を 64、作るときの塊を 128 にします (ほかの型は下限が CAP の 4 分の 1、作るときは CAP の 4 分の 3)。核は、値をそのままの値で 2P 未満に持ち、掛け算は Shoup の方法で 8 個ずつ行います。区間の和は、塊を書き換えずに残っている塊の遅延を部分の和に当て、短い側の和から求めます。塊の一部への作用は、残っている塊の遅延と合わせて 1 回の走査で書きます (区間の内と外で掛ける数をレーンごとに選ぶ)。反転で移す外の部分のうち、逆順に写す方は AVX2 の並べ替えで 8 個ずつ写します (AVX2 が無い環境では `std::reverse_copy`)。塊を割る、反転で外の部分を移す、削除、代入のときも、塊の和を短い側の和の足し引きで求めます。作用は恒等写像で初めて、印で分けずに合成します。

塊の配列は、CAP より 1 キャッシュ行 (64 byte) 長い間隔で並べます。CAP のままの間隔 (`AffineSum<ZMod<P>>` では 2 KB) だと、どの塊の先頭も番地の下位の bit がそろい、短い塊はキャッシュの一部の組にしか入りません (dynamic-sequence の和だけのケースで 156.1 ms と 147.8 ms)。

procon-judge で書き比べました (記録は algo-notes の notes/sequence-tree.md)。値は run 44442381691 の x64-gcc の algo の最大です。

- yosupo-dynamic-sequence-range-affine-range-sum (Xeon 6975P-C): 626.96 ms で、下限を保つ前のこの型 (794.71 ms) の 0.79 倍、同じ作りの書き比べ (chunk2_256、658.47 ms) の 0.95 倍、今の Library の WeightBalancedTree (884.12 ms) の 0.71 倍でした。区間の反転で道を下からたどって割る形にして、run 44449363933 (EPYC 9V45) で 534.63 ms から 478.55 ms に縮みました。
- aoj-1508 (Xeon 6975P-C): 汎用の道で 40.04 ms で、今の Library の WeightBalancedTree (141.82 ms) の 3.5 倍の速さでした。

2026-12-30 に、反転で移す外の部分の写し方 (短い方だけ一時に写し、逆順の写しを AVX2 で行う)、下りた向きの記録、作用のあとの積だけの求め直しを入れました。同じ run 52703430673 (Xeon 6975P-C) で元の Sequence と試作を比べると、yosupo-dynamic-sequence-range-affine-range-sum は x64-gcc で最大 557.4 ms から 519.4 ms、合計 3288.0 ms から 3159.2 ms、x64-clang で最大 522.6 ms から 492.4 ms、合計 3064.8 ms から 2978.7 ms になりました (反転だけのケース max_02 は x64-gcc で 557.4 ms から 519.4 ms)。この run の yosupo_422769 は x64-gcc で 412.1 ms / 3075.4 ms、x64-clang で 525.2 ms / 3303.2 ms でした。
