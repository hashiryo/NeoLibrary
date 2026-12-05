---
title: HL 分解 (旧い名前)
documentation_of: ../../neo/base/ds/tree/HeavyLightDecomposition.hpp
---

木の骨格の旧い名前です。中身は [Tree](Tree.md) に移しました。このヘッダは `using HeavyLightDecomposition = Tree;` だけを持ち、今の提出が `HeavyLightDecomposition` と書いたまま組めるように残しています。

```cpp
#include "neo/base/ds/tree/HeavyLightDecomposition.hpp"
HeavyLightDecomposition hld(n, edges);  // Tree と同じ型
```

`HeavyLightDecomposition` と `Tree` は同じ型なので、どちらの名前で書いても、`Tree` を受ける道具 ([LCA](LCA.md)、[PathProduct](PathProduct.md)、[SuffixTree](../string/SuffixTree.md)) にそのまま渡せます。新しいコードでは `Tree` と書いてください。
