#pragma once
// 区間に値を足すことと、区間の最大公約数を求めること。階差の列で持つ。
//   RangeAddRangeGcd<T> data(values)   // T は符号付き整数型 (std::int64_t など)。要素数は int に収まること
//   data.add(l, r, delta)              // 半開区間 [l, r) の各値に delta を足す
//   data.gcd(l, r)                     // 半開区間 [l, r) の最大公約数 (T の符号なし型)。空区間は 0
//   data.get(i)、data.size()
// 値の絶対値の上限を M として、構築は O(n log M)、add と gcd は O(log n log M)。加算のあとの値は T に収まること。
// NDEBUG でないときは、範囲外の添字と区間が例外で止まる。
// 階差の和の木は公開の Fenwick、差の絶対値の区間の最大公約数の木は公開の SegmentTree に gcd のモノイド
// (GcdMonoid) を渡したもの。どちらも公開の部品に替えた。
// 本体は reinsirk の sirkit-cpp-library の DataStructure/Range_Add_Range_Gcd.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。
// AtCoder ARC017 D の提出が使う。
// Library: DataStructure/Range_Add_Range_Gcd.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/range_add_range_gcd.md
// 参考（階差を利用する方法）: https://atcoder.jp/contests/arc017/tasks/arc017_4

#include <concepts>
#include <cstdint>
#include <numeric>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>
#include "neo/base/core/algebra/monoid/Sum.hpp"
#include "neo/base/ds/range/Fenwick.hpp"
#include "neo/base/ds/range/SegmentTree.hpp"

namespace range_add_range_gcd_internal {

#ifndef NEO_RANGE_ADD_RANGE_GCD_RANGE_ADD_RANGE_GCD_DEFINED
#define NEO_RANGE_ADD_RANGE_GCD_RANGE_ADD_RANGE_GCD_DEFINED

template <class U>
struct GcdMonoid
{
    using T = U;

    static constexpr T ti() noexcept
    {
        return 0;
    }

    static constexpr T op(T a, T b) noexcept
    {
        return std::gcd(a, b);
    }
};

template <std::signed_integral T = std::int64_t>
class RangeAddRangeGcd
{
    using Unsigned = std::make_unsigned_t<T>;

    struct Differences
    {
        std::vector<Unsigned> modular;
        std::vector<Unsigned> magnitude;
    };

public:
    RangeAddRangeGcd() = default;

    explicit RangeAddRangeGcd(std::span<const T> values)
        : RangeAddRangeGcd(build_differences(values))
    {
    }

    [[nodiscard]] int size() const noexcept
    {
        return modular_.n;
    }

    [[nodiscard]] T get(int index)
    {
#ifndef NDEBUG
        if (index < 0 || index >= size())
        {
            throw std::out_of_range("RangeAddRangeGcd::get: index");
        }
#endif
        return value_at(index);
    }

    void add(int first, int last, T delta)
    {
        check_range(first, last);
        if (first == last)
        {
            return;
        }
        const auto change = static_cast<Unsigned>(delta);
        if (last < size())
        {
            const T before = apply_delta(value_at(last - 1), change);
            magnitude_.set(last, distance(before, value_at(last)));
            modular_.add(last, static_cast<Unsigned>(Unsigned{} - change));
        }
        const T previous = first == 0 ? T{} : value_at(first - 1);
        const T after = apply_delta(value_at(first), change);
        magnitude_.set(first, distance(previous, after));
        modular_.add(first, change);
    }

    [[nodiscard]] Unsigned gcd(int first, int last)
    {
        check_range(first, last);
        if (first == last)
        {
            return 0;
        }
        return std::gcd(distance(T{}, value_at(first)), magnitude_.prod(first + 1, last));
    }

private:
    explicit RangeAddRangeGcd(const Differences &differences)
        : modular_(differences.modular), magnitude_(differences.magnitude)
    {
    }

    static Differences build_differences(std::span<const T> values)
    {
        Differences result;
        result.modular.reserve(values.size());
        result.magnitude.reserve(values.size());
        T previous{};
        for (const T value : values)
        {
            result.modular.push_back(static_cast<Unsigned>(static_cast<Unsigned>(value) - static_cast<Unsigned>(previous)));
            result.magnitude.push_back(distance(previous, value));
            previous = value;
        }
        return result;
    }

    static T apply_delta(T value, Unsigned delta) noexcept
    {
        return static_cast<T>(static_cast<Unsigned>(static_cast<Unsigned>(value) + delta));
    }

    static Unsigned distance(T a, T b) noexcept
    {
        const auto left = static_cast<Unsigned>(a);
        const auto right = static_cast<Unsigned>(b);
        return static_cast<Unsigned>(a < b ? right - left : left - right);
    }

    [[nodiscard]] T value_at(int index)
    {
        return static_cast<T>(modular_.prod(index + 1));
    }

    void check_range(int first, int last) const
    {
#ifndef NDEBUG
        if (first < 0 || first > last || last > size())
        {
            throw std::out_of_range("RangeAddRangeGcd: range");
        }
#else
        (void)first;
        (void)last;
#endif
    }

    ::Fenwick<::monoid::Sum<Unsigned>> modular_;
    SegmentTree<GcdMonoid<Unsigned>> magnitude_;
};

template <std::signed_integral T>
RangeAddRangeGcd(const std::vector<T> &) -> RangeAddRangeGcd<T>;

#endif

} // namespace range_add_range_gcd_internal

using range_add_range_gcd_internal::RangeAddRangeGcd;
