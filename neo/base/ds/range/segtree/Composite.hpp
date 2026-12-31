#pragma once
#include <array>
#include "neo/base/core/algebra/monoid/Composite.hpp"
#include "neo/base/ds/range/SegmentTree.hpp"
// 1 次関数の合成のモノイド monoid::Composite<Z>。値 {a, b} は x -> a x + b で、op(f, g) は f を先に、g をあとに当てた関数。
// SegmentTree に渡すと二分木の汎用の形のままで、区間の積は覆う節へ飛んで左右の 2 本の鎖を交互に畳む。
// procon-judge の yosupo-point-set-range-composite では、Montgomery で書いた書き比べの提出より速かった。
// 区間代入と合わせるなら monoid::AssignProd に渡す (neo/base/ds/range/segtree/AssignProd.hpp)。
