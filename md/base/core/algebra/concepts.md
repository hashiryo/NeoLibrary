---
title: 構造の判定
documentation_of: ../../neo/base/core/algebra/concepts.hpp
---

ライブラリが受ける構造 (値の型と static 関数を並べた struct) の判定です。セグメント木、列、重み平衡木などが、渡された struct の種類をコンパイル時に見分けるのに使います。

```cpp
template <class M> concept Semigroup;    // using T、static T op(T, T)
template <class M> concept Monoid;       // Semigroup と static T ti()
template <class M, class X> concept Evaluable;  // Monoid と static eval(const T&, const X&)
template <class M> concept Action;       // using T、using E、static void mp(...)、static void cp(E&, E)
template <class M> concept ActionLen;    // Action で、mp が区間の長さを受ける
template <class M> concept ActionMayFail;  // Action で、mp が bool を返す (Segment Tree Beats)
template <class M> concept Commutative;  // using commute
template <class M> concept CpCommutative;  // using cp_commute
template <class M> concept Idempotent;   // using idempotent
template <class M> concept Group;        // Monoid と static T inv(T)
template <class M> concept Semiring;     // using T、static T zero()、one()、static T add(T, T)、mul(T, T)
template <class M> concept Ring;         // Semiring と static T sub(T, T)
template <class M> concept FloatingValue;  // M::T が浮動小数点の型 (M が T を持たなければ偽)
template <class M> struct ValueOf;       // using type= M の T (無ければ M 自身)
template <class M> struct ActionOf;      // using type= M の E (無ければ char)
template <class M, class Len = int> bool apply_action(T &v, const E &x, Len len);  // mp の 4 つの形
template <class M> void apply_action_nonempty(T &v, const E &x, int len);  // 要素が無いかもしれない節に当てる
```

`Semigroup` は単位元の要らない族 (`T`、`op`) で、[SparseTable](../../ds/range/SparseTable.md) などが受けます。`Monoid` はモノイド (`T`、`op`、`ti`)、`Action` は作用 (`T`、`E`、`mp`、`cp`) の決まりを満たすかを見ます。決まりの中身は `neo/base/ds/range/SegmentTree.hpp` と同じです。`Semiring` は半環 (`T`、`zero`、`one`、`add`、`mul`) で、`Ring` はそれに引き算 `sub` を足したものです。[Matrix](../linalg/Matrix.md)、[SquareMatrix](../linalg/SquareMatrix.md)、[closure](../linalg/closure.md) の入口と、[部分集合畳み込み](../../core/set_fps/subset_convolve.md) の道の振り分けが見ます。`FloatingValue` は値の型が浮動小数点の型かどうかで、接頭辞の差を取ると桁が落ちるので、[StaticRangeProduct](../../ds/range/StaticRangeProduct.md) と [WideGroupTree](../../ds/range/segtree/Group.md) が群の道から外すのに使います。`Commutative` は `using commute= void` があるかだけを見ます。`Idempotent` も同じく `using idempotent= void` (op(a, a) = a の印) があるかだけを見ます。[StaticRangeProduct](../../ds/range/StaticRangeProduct.md) が、この印を持つ M を塊の SparseTable に回します。`CpCommutative` は `using cp_commute= void` (作用の合成 cp が可換であることの印) があるかだけを見ます。[SubtreeAddLinkCutTree](../../ds/tree/SubtreeAddLinkCutTree.md) が、この印を持つ M を回転で遅延を押さない形に回します。`Group` はモノイドに `inv` を加えた群で、可換群は `Commutative` と組み合わせて見ます。

`Evaluable<M, X>` は、`M::T` の値 `f` を `X` の値 `x` に当てる static な `eval(f, x)` を持つかを見ます。[SegmentTree](../../ds/range/SegmentTree.md) と [PathProduct](../../ds/tree/PathProduct.md) の `prod_eval` が、`M` がこの口を持つかをこの concept で確かめます。`eval(op(f, g), x) = eval(g, eval(f, x))` と `eval(ti(), x) = x` は値の性質なので、判定には入れません。

`ValueOf<M>::type` は値の型で、`M` が `using T` を持てばその `T`、持たなければ `M` 自身です。`M` の代わりに `int` などの型を値として並べる口 (列の木、重み平衡木) のためにあります。`ActionOf<M>::type` は作用の型で、`M` が `using E` を持てばその `E`、持たなければ `char` (作用なしの印) です。セグメント木、列の木、重み平衡木、Euler Tour Tree、Link-Cut Tree が、この 2 つで値の型と作用の型を決めます。

`apply_action<M>(v, x, len)` は、作用 `mp` の 4 つの形 (戻り値が `bool` の Beats の 2 つと `void` の 2 つ、長さつきと長さなし) を 1 つにそろえて呼びます。偽を返したら作用が節に収まらなかったので、呼ぶ側は子へ下りて作り直します (葉では必ず真を返します)。`len` の型は呼ぶ側が決めます。セグメント木、列の木、重み平衡木、動的セグメント木、永続遅延セグメント木、Link-Cut Tree、Euler Tour Tree、top tree、オンライン動的連結性が使います。

`apply_action_nonempty<M>(v, x, len)` は、頂点を 1 つも含まないことのある節 (Euler Tour Tree の辺の節など) に使います。長さを受けない作用は `len` が 0 なら当てません。最小値の `ti()` に加算を当てると、桁あふれするか、`ti()` でなくなるためです。長さを受ける作用は、長さ 0 で値を変えないことを前提に、そのまま当てます。

`ActionMayFail` は、`mp` の戻り値の型が `bool` かどうかを見ます。Beats の作用を受けるのは [SegmentTree](../../ds/range/SegmentTree.md) だけで、ほかの木はこの concept で断ります (コンパイルエラーになります)。

判定は `&M::op` のような関数のアドレスで行い、`M::op(a, a)` を呼ぶ式では書きません。名前が 1 つの関数に決まることまで見るためです。関数を呼ぶ式にすると、引数の型が変換で合う型まで受けるようになり、受ける範囲が変わります。`Evaluable` だけは値の型 `X` ごとに `M::eval(f, x)` を呼べるかを見るので、呼ぶ式で書きます。

半環からモノイドを取る変換は [monoid](monoid/Additive.md)、演算子つきの型を構造に読み替える部品は [PlusTimes](PlusTimes.md) にあります。
