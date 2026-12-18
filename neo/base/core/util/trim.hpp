#pragma once
#include <vector>
// 末尾の 0 を落とす trim。多倍長整数と多項式のヘッダ 6 本に同じ本文があったので、ここに 1 つ置く。
// 公開の名前ではない。
namespace trim_internal {
template <class K> void trim(std::vector<K>& a) {
 while (!a.empty() && a.back() == K()) a.pop_back();
}
}  // namespace trim_internal
