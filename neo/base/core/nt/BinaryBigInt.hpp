#pragma once
// 2 進の多倍長整数。2^32 進で持つので、16 進の文字列との変換が桁数に比例し、シフトとビットごとの演算を持つ。
// 本体は basic_bigint.hpp にある。Scanner と Printer と stream の演算子も 16 進で読み書きする。
// 10 進の入出力が多いときは、10^9 進の BigInt.hpp。
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <functional>
#include <utility>
#include <vector>
#include "neo/base/core/nt/basic_bigint.hpp"
using BinaryBigInt= BasicBigInt<(1ull << 32)>;

// 2^s 倍。s >= 0。
inline BinaryBigInt operator<<(const BinaryBigInt& a, int s) {
 assert(s >= 0);
 const std::size_t w= s / 32, n= a.d.size();
 std::vector<unsigned> d(w + n + 1);
 unsigned long long c= 0;
 for (std::size_t i= 0; i < n; ++i) c|= (unsigned long long)(a.d[i]) << (s % 32), d[w + i]= unsigned(c), c>>= 32;
 d[w + n]= unsigned(c), trim_internal::trim(d);
 return BinaryBigInt::with_sign(std::move(d), a.neg);
}
// floor(a / 2^s)。s >= 0。負の数も床に丸めるので -1 >> 1 は -1 で、0 に向けて丸める / とは違う。
inline BinaryBigInt operator>>(const BinaryBigInt& a, int s) {
 assert(s >= 0);
 if (a.neg) return -((-a - 1) >> s) - 1;
 const std::size_t w= std::min<std::size_t>(s / 32, a.d.size());
 std::vector<unsigned> d(a.d.size() - w);
 unsigned long long c= 0;
 for (std::size_t i= d.size(); i--;) c= c << 32 | a.d[w + i], d[i]= unsigned(c >> (s % 32));
 trim_internal::trim(d);
 return BinaryBigInt::with_sign(std::move(d), false);
}
inline BinaryBigInt& operator<<=(BinaryBigInt& a, int s) { return a= a << s; }
inline BinaryBigInt& operator>>=(BinaryBigInt& a, int s) { return a= a >> s; }

namespace bigint_internal {
// f は and か or か xor (引数を入れ替えても同じ)。
template <class F> BinaryBigInt bitwise(const BinaryBigInt& a, const BinaryBigInt& b, F f) {
 assert(!a.neg && !b.neg);
 if (a.d.size() < b.d.size()) return bitwise(b, a, f);
 std::vector<unsigned> d= a.d;
 const std::size_t m= b.d.size();
 for (std::size_t i= 0; i < m; ++i) d[i]= f(d[i], b.d[i]);
 for (std::size_t i= m; i < d.size(); ++i) d[i]= f(d[i], 0u);
 trim_internal::trim(d);
 return BinaryBigInt::with_sign(std::move(d), false);
}
}  // namespace bigint_internal
// 0 以上の数どうしのビットごとの演算。
inline BinaryBigInt operator&(const BinaryBigInt& a, const BinaryBigInt& b) { return bigint_internal::bitwise(a, b, std::bit_and<>()); }
inline BinaryBigInt operator|(const BinaryBigInt& a, const BinaryBigInt& b) { return bigint_internal::bitwise(a, b, std::bit_or<>()); }
inline BinaryBigInt operator^(const BinaryBigInt& a, const BinaryBigInt& b) { return bigint_internal::bitwise(a, b, std::bit_xor<>()); }
