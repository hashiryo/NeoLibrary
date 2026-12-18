---
title: 末尾の 0 を落とす核 (多倍長整数と多項式の共通の部品)
documentation_of: ../../neo/base/core/util/trim.hpp
---

係数の配列の末尾の 0 を落とす核です。公開の名前ではありません。

```cpp
namespace trim_internal {
template <class K> void trim(std::vector<K>& a);
}
```

`a` の末尾から `K()` が続く間だけ `pop_back` します。空なら何もしません。

[BigInt](../nt/BigInt.md)、[BinaryBigInt](../nt/BinaryBigInt.md)、[poly_divmod](../poly/poly_divmod.md)、[poly_divmod_fast](../poly/poly_divmod_fast.md)、[poly_extgcd](../poly/poly_extgcd.md)、[poly_roots](../../../algo/compute/poly/poly_roots.md) の 6 本が、内部の名前空間から `using trim_internal::trim;` で使います。poly_factorize と poly_roots は `polydiv_internal::trim` と名前空間を付けて呼んでいますが、polydiv_internal の中で `using` しているので、呼び方は変えていません。

6 本にあった同じ本文の 7 つの定義 (poly_roots には `poly` の版と template の版があります) をここにまとめました。本文は比べる値を `K()` にそろえただけで、型と名前のほかは同じです。
