---
title: 併合と分裂のできるセグメント木
documentation_of: ../../neo/base/ds/range/MergeableSegmentTree.hpp
---

値の範囲 `[0, n)` を決めて作るセグメント木で、2 本の木の併合と、1 本の木の分裂ができます。触った所だけ節を作り、根の番号 (`int`) で木を扱います。根 0 は空の木です。

```cpp
template <class M> class MergeableSegmentTree;
explicit MergeableSegmentTree(int n);           // 値の範囲 [0, n)。座標圧縮は呼ぶ側でする
static int new_tree();                          // 空の木 (0)
int merge(int a, int b);                        // b を a に併合し、a を返す。b は使えなくなる
std::pair<int,int> split(int a, long long k);   // 値の順で先頭 k 個と残り (T が整数のとき)
std::pair<int,int> split_value(int a, int k);   // 値が k 未満と k 以上の 2 本
T prod(int a, int l, int r);                    // 範囲 [l, r) の値の積
T all_prod(int a);                              // 木 a の全体の値
int kth(int a, long long k);                    // 値の順で k 番目 (0 始まり) の位置。無ければ -1
int set(int a, int i, T x);                     // 位置 i の値を x にする。新しい根を返す
int mul(int a, int i, T x);                     // 位置 i の値を op(今の値, x) にする。新しい根を返す
T get(int a, int i);                            // 位置 i の値。節が無ければ ti()
int size() const;                               // 値の範囲の長さ n
static void reserve(std::size_t n);             // 節 n 個ぶんの場所を先に取る
static void reset();                            // この型の木を全部捨てて、置き場を空にする
```

`M` の決まりは [SegmentTree](SegmentTree.md) と同じです。`using T`、`static T ti()`、`static T op(T a, T b)` を渡します。併合は値の順に混ざった多重集合を 1 本にするので、`op` は可換であることが要ります (可換の印 `commute` を名乗ってください)。

葉の値どうしの併合だけ別の演算にしたいときは、`static T merge_leaf(T a, T b)` も足します。無ければ `op` を使います。個数を数える木のように、葉は足して節は一番大きいものを選ぶ、という形はこれで書きます。併合の結果は、同じ位置の葉を `merge_leaf` で混ぜ、節を `op` で作り直したものになります。

```cpp
using M= monoid::Sum<long long>;
MergeableSegmentTree<M> seg(n);          // 値 0 から n - 1 を葉に持つ木
int a= MergeableSegmentTree<M>::new_tree();  // 空の木
a= seg.mul(a, 3, 2);                     // 値 3 の個数に 2 を足す
auto [x, y]= seg.split(a, 5);            // 小さい方から 5 個と残り
long long s= seg.prod(x, 0, n);
```

## 使いどころ

- 多重集合をたくさん持ち、小さい方から何個と残りに分ける (split)、2 つを 1 つにする (merge) を繰り返す形。洛谷 P5494 がこの形で、split_value で値の範囲を切り出し、merge で 1 本に戻します。
- 木の各頂点に色の個数の木を持ち、子から親へ併合して、頂点ごとの最頻の色を求める形。洛谷 P4556 がこの形です。最頻の色は、値の型を `{個数, 色}` にして、個数が大きい方を選び、同じなら色が小さい方を選ぶ `op` と、個数を足す `merge_leaf` を渡すと、all_prod で引けます。点の加算は `mul` で、`merge_leaf` が個数を足すのでそのまま使えます。

## 中身

節は値の範囲を半分に分ける二分木で、子の無い所は空 (番号 0) です。点の更新は、根から葉までの道で足りない節を作りながら下り、戻りで節の値を `op` で作り直します。併合は 2 本を同じ範囲どうしで再帰的に重ね、両方に節があれば a 側の節に b 側の値を `op` で足して b の節を捨てます。片方が空なら、もう片方をそのまま返します。分裂は範囲を切る道だけ節を作り直し、切った側の節を作って返します。空になった側の根は 0 です。

## 計算量と置き場

点の更新と分裂は $O(\log n)$ 個の節を作り、1 回 $O(\log n)$ です。`prod`、`get`、`kth` は木の高さまで下ります。併合は 2 本の節の数に比例します。節は値の型 `T` と 2 つの子の番号を持ちます。

節は型ごとに 1 本の置き場に置き、0 番を空の節にします。根がいくつでも作れて、同じ型の木は置き場を共有するので、木の大きさ $n$ はそろえてください。分裂を一度でも使うと、併合で使わなくなった b の節を、置き場が伸びる前に使い回します。併合だけの使い方では、節を使い回さずに捨てます (作る節の数は点の更新の数で決まるため)。`reset()` は、この型の木を全部捨てて置き場を空にします。テストケースごとに木を作り直すときに呼びます。作る節の数が見えているときは `reserve` で先に取ると、配列を作り直す分を省けます。

併合したあと、`a` が空だったときは返る根が `b` の根になります。根の番号は木そのものではないので、併合した木の値をあとから読むときは、併合の前に読んでおいてください。
