---
title: セグメント木
documentation_of: ../../neo/base/ds/range/SegmentTree.hpp
---

構造体 `M` でモノイドと作用を渡すセグメント木です。モノイドだけなら点の更新と区間の積、作用も渡せば遅延セグ木、作用だけなら双対セグ木になります。

```cpp
template <class M> class SegmentTree;
SegmentTree(int n);                                    // ti() で埋める (作用だけなら T())
SegmentTree(int n, T x);
SegmentTree(const std::vector<T>& a);
template <class F> SegmentTree(int n, const F& init);  // a[i] = init(i)
int size() const;
T get(int i);                   // operator[] も同じ
void set(int i, T x);
void mul(int i, T x);           // a[i] = op(a[i], x)
void unsafe_set(int i, T x);    // 葉に書くだけで上を作り直さない
void build();                   // unsafe_set で書いた葉から上を一度に作る
T prod(int l, int r);           // op(a[l], ..., a[r - 1])
T prefix(int r);                // op(a[0], ..., a[r - 1])。8 分の接頭辞積の木では prod(0, r) より速い
template <class X> X prod_eval(int l, int r, X x);  // eval(prod(l, r), x) を合成せずに求める
T all_prod();
void apply(int l, int r, E x);  // 作用があるときだけ
template <class C> int max_right(int l, const C& check);
template <class C> int min_left(int r, const C& check);
```

木によって口が違います。`monoid::Affine<Z>` の双対木 (`AffineDualTree<Z>`) では `prod`、`all_prod`、`mul`、`max_right`、`min_left` が使えず、`size`、`get`、`operator[]`、`set`、`apply` とコンストラクタだけです。`monoid::ChminChmaxAddSum` の速い木には `mul` がなく、`monoid::AddChminChmaxHistory` の速い木には `mul`、`set`、`max_right`、`min_left`、`unsafe_set`、`build()` がありません。

`M` の決まりは次のとおりです。

| 持つもの | 意味 |
| --- | --- |
| `using T`、`static T ti()`、`static T op(T a, T b)` | モノイド (単位元と積) |
| `using E`、`static void mp(T& v, E x)` | 作用。区間の長さが要るなら `mp(T& v, E x, int len)` |
| `static void cp(E& pre, E suf)` | 作用の合成。pre を先に、suf をあとに当てる合成を pre に書く |

添字の範囲が大きく (int に収まらない、または配列を取れない) 触る所がまばらなら、同じ決まりで long long の添字を受ける [DynamicSegmentTree](DynamicSegmentTree.md) を使います。

`mp` が bool を返す形は Segment Tree Beats です。偽を返すと、作用を節に残さずに子へ下りて作り直します (葉では必ず真を返すこと)。`max_right` と `min_left` は ACL と同じで、`check(ti())` が真、条件が区間の伸びに対して単調であることを前提にします。

今の Library と同じく、葉に値を書くだけで根までの節を作り直さない `unsafe_set(i, x)` と、葉を書き終えたあとに上を一度に作る引数なしの `build()` があります。初期値をまとめて入れるときは、`build()` を省ける関数を渡すコンストラクタ `SegmentTree(n, [](int i) { return ...; })` のほうが短く書けます。

```cpp
SegmentTree<M> seg(n);
for (int i = 0; i < n; ++i) seg.unsafe_set(i, a[i]);
seg.build();
```

2 つは二分木の形 (`BinarySegmentTree` と、1. と 2. の条件の外の `M`) にだけあります。`segtree/` の標準の構造体と 8 分の接頭辞積の木にはありません。`apply` を使ったあとでも呼べます。書いた値には、それより前の作用は掛かりません。木の大きさは 2 の冪に丸めるので、`mp` が bool を返す Beats では、詰め物の葉の分だけ余計に子へ下りることがあります (答えは変わりません)。

中身は、次を順に見て選びます。口は木によって違い、`unsafe_set`、`build()`、`prod_eval` は 3. の二分木にだけあり、`prefix` は 3. の二分木と 2. の `WideGroupTree`、`monoid::Sum` の `WideSumTree` にだけあります (ほかの `segtree/` の速い木にはありません)。

1. segtree/ の標準の構造体 (`monoid::Sum`、`monoid::AddMin`、`monoid::AffineSum` など) は、そのヘッダが中身を子を 8〜16 個持つ AVX2 の木に替えます。そのヘッダを読んでいないと、1. の構造体は 3. の二分木ではなく static_assert で止まります (速い木があるのに黙って二分木にしないため)。二分木でよいときは `BinarySegmentTree<M>` と書いてください。
2. `inv` (逆元) と `commute` (可換の印) を持ち、作用を持たないモノイドは、[segtree/Group](segtree/Group.md) の 8 個ずつの接頭辞積の木で受けます。
3. どれでもなければ、このヘッダの二分木で受けます。

2 の条件には、`M::T` が浮動小数点の型でないことも入ります。`monoid::Additive<PlusTimes<double>>` も `inv` と `commute` を持つので、外さないと二分木から接頭辞の差に変わって、`0.1 + 0.2` のような値で桁が落ちます。作用を持つ M (遅延セグ木と Beats) と、可換でない群も二分木のままです。

2 の木は、値と途中の積を `M::T` のまま持って `M::op` で積み、差は `M::inv` で出します。前提は、どの区間の積も `T` の範囲に収まることです。3 の二分木も節に区間の積を持つので、同じ前提です。範囲を超えると `M::op` の桁あふれのままになり、符号付きの足し算なら未定義の動作です。`monoid::Sum` の接頭辞和の木 (1.) は u64 の桁あふれのまま足して差で戻すので、答えが `T` の範囲に収まれば正しく出ます。整数の和で範囲が心配なら `monoid::Sum` を使ってください。

## 実装の名前

中身の実装にも公開の名前を付けてあります。口を通さずに実装を直接使いたいとき (速さを測るために自前の構造体を書く、といった回り道をしたくないとき) は、次の別名で名指しできます。どれも構造体と同じヘッダに置いてあり、コンストラクタと操作は `SegmentTree<M>` を通したときと同じです。

| 名前 | 中身 | 使える型 |
| --- | --- | --- |
| `BinarySegmentTree<M>` | 二分木 (汎用の形) | モノイド、作用、その両方 |
| `WideSumTree<V>` | [monoid::Sum](segtree/Sum.md) の 8 分の接頭辞和の木 | 64 bit 以下の整数 (bool を除く) |
| `WideAddSumTree<V>` | [monoid::AddSum](segtree/AddSum.md) の接頭辞和の木 2 本 | 64 bit 以下の整数 (bool を除く) と、法が 32 bit に収まる剰余の型 |
| `WideMinTree<V>`、`WideMaxTree<V>` | [monoid::Min](segtree/Min.md)、`monoid::Max` の 16 分の木 | 64 bit 以下の符号付き整数 |
| `WideAddMinTree<V>`、`WideAddMaxTree<V>` | [monoid::AddMin](segtree/AddMin.md)、`monoid::AddMax` の 16 分の木 | 64 bit 以下の符号付き整数 |
| `WideAssignSumTree<V>`、`WideAssignMinTree<V>`、`WideAssignMaxTree<V>` | [monoid::AssignSum](segtree/assign.md)、`monoid::AssignMin`、`monoid::AssignMax` の 16 分の木 | 64 bit 以下の符号付き整数 |
| `AffineSumTree<Z>`、`AffineDualTree<Z>` | [monoid::AffineSum](segtree/Affine.md)、`monoid::Affine` の中身 | 法が定数の `ZMod` なら 16 分の木、ほかの `Z` は二分木 |
| `AssignProdTree<M>` | [monoid::AssignProd](segtree/AssignProd.md) の二分木 | 任意のモノイド |
| `ChminChmaxAddSumTree<V>` | [monoid::ChminChmaxAddSum](segtree/ChminChmaxAddSum.md) の Beats | 64 bit 以下の符号付き整数 |
| `ChminChmaxAddHistoryTree<V>` | [monoid::AddChminChmaxHistory](segtree/AddChminChmaxHistory.md) の Beats (区間の歴史最大) | 64 bit 以下の符号付き整数 |
| `WideGroupTree<M>` | [segtree/Group](segtree/Group.md) の 8 分の接頭辞積の木 | `inv` と `commute` を持つ可換な群で、作用を持たず、`M::T` が浮動小数点でない `M` |

表の型の条件の外では、`SegmentTree<M>` は二分木になります。そのときの中身は `BinarySegmentTree<M>` です。`Wide...` の名前は、表の型の条件の外の型では static_assert で組めません。

二分木は大きさを 2 の冪に揃えた ACL と同じ非再帰の形です。区間の積は、値の型によらず、覆う節へ `countr_zero` で飛んで、左と右の 2 本の鎖を交互に畳みます。覆う節 1 つにつき演算は 1 回です。分岐は覆う節の数で決まり、段ごとに両端の bit を見る形と違って予測が外れません。最大公約数のように重い演算では、この形が写しの sirkit の SegmentTree の `prod` と並び、最小や和のような軽い演算でも速いです。1 次関数の合成のように演算の依存が長い型でも、左右の 2 本の鎖が並んで進むので、覆う節の番号を分岐なしで集めてから左の鎖、右の鎖の順に畳む形より速いです (procon-judge の yosupo-point-set-range-composite と self-range-product-affine)。どちらの鎖も最初の節の値から始めるので、単位元との演算はしません。畳んだ値は `op` へ移して渡すので、`op` が値で受ける型でも写しは増えません。作用の無い木では、列の外だけを覆う節は段ごとに 1 つしか読まれないので、そこだけを単位元にして、ほかは作りません。1 点代入は、祖先の節を作り直すとき、子を読み直さずに畳んだ値をレジスタに持って上がります。作用が残っているかは別の配列の印で持つので、作用の型に恒等元は要りません。1 MB 以上の配列は 2 MB 境界に置いて huge page を頼みます (Linux のみ)。作用と印の配列は、先頭を 2 KB と 64 byte ずらします。値と作用の要素が同じ大きさだと、同じ添字の 2 つの要素の番地の下位 21 bit がいつもそろい、Xeon 6975P-C で 2 割遅かったためです。

## 関数を値に当てる (prod_eval)

`prod_eval(l, r, x)` は、区間の積を求めてから `x` に当てるかわりに、覆う節の関数を `x` に順に当てて、`M::eval(prod(l, r), x)` と同じ値を返します。`M` が static な `eval(f, x)` を持ち、[concepts](../../core/algebra/concepts.md) の `Evaluable<M, X>` を満たすときだけ使えます。また、`M` には 2 つの性質を仮定します。`op` が `f` を先に `g` をあとに当てる積なら `eval(op(f, g), x) = eval(g, eval(f, x))` で、単位元については `eval(ti(), x) = x` です。計算量は $O(\log n)$ です。

覆う節は分岐なしで集めます。左の端から集まる節は見つけた順に `x` へ当て、右の端から集まる節は節の番号を積んでおいて最後に逆の順で当てます。1 節あたり `eval` を 1 回呼ぶだけで、関数どうしの合成 (`op`) はしません。可換でないモノイドでも区間の順が保たれます。空の区間は `x` を返します。

1 次関数の合成のように `op` が軽い型では、`prod` してから `eval` するほうが速いです (procon-judge の yosupo-point-set-range-composite)。`prod_eval` は、行列のように `eval` の計算量が `op` より小さい型で役に立ちます。

```cpp
using Z= ZMod<998244353>;
using CM= monoid::Composite<Z>;
SegmentTree<CM> seg(f);
Z y= seg.prod_eval(l, r, x);  // CM::eval(seg.prod(l, r), x) と同じ
```

`prod_eval` は二分木の汎用の形にだけあります。`segtree/` の速い木と 8 分の接頭辞積の木にはありません。[monoid::Composite](../../core/algebra/monoid/Composite.md) の関数は `eval` を持つのでこの口を使えます。
