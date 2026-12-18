---
title: 畳み込みの核の変換の口の判定 (多項式の共通の部品)
documentation_of: ../../neo/base/core/poly/has_transforms.hpp
---

[compose](compose.md)、[compose_inv](compose_inv.md)、[poly_extgcd](poly_extgcd.md) が使う、畳み込みの核 `Conv` が型 `K` の変換の口 (`dft`、`idft`、`even_dft`) を持つかの判定です。公開の名前ではありません。

```cpp
namespace has_transforms_internal {
template <class Conv, class K> constexpr bool has_transforms;
}
```

`Conv::dft(p, 2)`、`Conv::idft(p, 2)`、`Conv::even_dft(p, 2)` が `K* p` で呼べるときに `true` になります。3 本のヘッダは内部の名前空間から `using has_transforms_internal::has_transforms;` で使います。

3 本が同じ判定を持っていたので、ここに 1 つにまとめました。poly_extgcd は前は `dft` と `idft` の 2 つだけを見ていましたが、3 つを見る形にそろえました。今ある核 (`NttSimd`、`NttScalar`、procon-judge の実験用の核) はどれも 3 つの口を持つので、判定の結果は変わりません。
