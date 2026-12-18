#pragma once
// 核 Conv が K の変換の口 (dft、idft、even_dft) を持つかの判定。compose、compose_inv、poly_extgcd が
// 同じ判定を持っていたので、ここに 1 つ置く。公開の名前ではない。
namespace has_transforms_internal {
template <class Conv, class K> constexpr bool has_transforms= requires(K* p) {
 Conv::dft(p, 2), Conv::idft(p, 2), Conv::even_dft(p, 2);
};
}  // namespace has_transforms_internal
