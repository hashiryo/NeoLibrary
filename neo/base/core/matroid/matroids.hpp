#pragma once
#include "neo/base/core/matroid/CographicMatroid.hpp"
#include "neo/base/core/matroid/GraphicMatroid.hpp"
#include "neo/base/core/matroid/PartitionMatroid.hpp"
#include "neo/base/core/matroid/TransversalMatroid.hpp"
#include "neo/base/core/matroid/XorMatroid.hpp"
// マトロイドの型。5 つの型を読む束ね。
// - GraphicMatroid: 辺の集合で、森になるもの。can_exchange と circuit を持つ。
// - PartitionMatroid: 要素ごとの組で、組 c からは cap[c] 個までのもの。can_exchange と circuit を持つ。
// - XorMatroid: 64 bit のベクトルの集合で、xor で線形独立なもの。can_exchange と circuit を持つ。
// - TransversalMatroid: 二部グラフの左の頂点の集合で、マッチングで覆えるもの。circuit だけを持つ。
// - CographicMatroid: 辺の集合で、取り除いても各連結成分が連結のままのもの (グラフ的マトロイドの双対)。can_exchange だけを持つ。
// GraphicMatroid、PartitionMatroid、XorMatroid は、独立と分かっている要素を足すだけの add(x) も持つ (足したあと次の build
// までは can_exchange と circuit は使えない)。型がどの操作を持つかの判定は concepts.hpp にあり、算法はそれで道を選ぶ。
