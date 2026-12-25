---
title: Z/pZ の乗法モノイドの上の畳み込み
documentation_of: ../../neo/algo/compute/nt/mul_modp_convolution.hpp
---

$$c_k = \sum_{i j \equiv k \pmod p} a_i b_j \qquad (0 \le k < p)$$

を求めます。p は素数で、添字の積は p の剰余で取ります。

```cpp
template <class K, class Conv> std::vector<K> mul_modp_convolution(int p, const std::vector<K>& a, const std::vector<K>& b);
```

`a`, `b` は長さ p の配列です。`K` は、既定の構築ができて、積と足し算と引き算ができる型です。`Conv` は畳み込みの核で、省くと `K` の既定の核になります。`ZMod<998244353>` なら `neo/base/core/convolve/ntt.hpp` を include します。NTT に向かない法では `neo/base/core/convolve/crt.hpp` を include します。

```cpp
#include "neo/algo/compute/nt/mul_modp_convolution.hpp"
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/convolve/ntt.hpp"

using Mint= ZMod<998244353>;
std::vector<Mint> a(p), b(p);
// ... a, b を読む
const std::vector<Mint> c= mul_modp_convolution(p, a, b);
```

## 中身

0 でない添字は、原始根 g の冪で p − 1 回かけて 1 周します。i = g^x、j = g^y と置くと i j = g^{x+y} なので、0 でない添字どうしの積は、長さ p − 1 の巡回の畳み込みになります。線形の畳み込みを 1 回作り、長さ p − 1 で折り返します。i = 0 か j = 0 の組は、すべて c_0 に入ります。

時間は、長さ p − 1 の列どうしの畳み込み 1 回と O(p) です。原始根は `primitive_root.hpp` で求めます。
