#pragma once
// 区間に値を足すことと、区間の最大公約数を求めること。階差の列で持つ。
//   RangeAddRangeGcd<T> data(values)   // T は符号付き整数型 (std::int64_t など)。要素数は int に収まること
//   data.add(l, r, delta)              // 半開区間 [l, r) の各値に delta を足す
//   data.gcd(l, r)                     // 半開区間 [l, r) の最大公約数 (T の符号なし型)。空区間は 0
//   data.get(i)、data.size()
// 値の絶対値の上限を M として、構築は O(n log M)、add と gcd は O(log n log M)。加算のあとの値は T に収まること。
// NDEBUG でないときは、範囲外の添字と区間が例外で止まる。
// 階差の和の木は公開の Fenwick、差の絶対値の区間の最大公約数の木は sirkit の SegmentTree の写しを持つ
// (公開の SegmentTree は最大公約数の範囲の積が写しより 3 倍ほど遅いので、写しを残した)。
// 本体は reinsirk の sirkit-cpp-library の DataStructure/Range_Add_Range_Gcd.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写しで、同梱の FenwickTree は公開の Fenwick に替えた。同梱の SegmentTree はそのまま残す。
// AtCoder ARC017 D の提出が使う。
// Library: DataStructure/Range_Add_Range_Gcd.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/range_add_range_gcd.md
// 参考（階差を利用する方法）: https://atcoder.jp/contests/arc017/tasks/arc017_4

#include <algorithm>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/monoid/Sum.hpp"
#include "neo/base/ds/range/Fenwick.hpp"

namespace range_add_range_gcd_internal {

#ifndef NEO_RANGE_ADD_RANGE_GCD_HLD_SEGMENT_ACCESS_FORWARD_DEFINED
#define NEO_RANGE_ADD_RANGE_GCD_HLD_SEGMENT_ACCESS_FORWARD_DEFINED
namespace detail { template<class Range> struct HldSegmentAccess; }
#endif

#ifndef NEO_RANGE_ADD_RANGE_GCD_SEGMENT_ARRAY_CAPACITY_DEFINED
#define NEO_RANGE_ADD_RANGE_GCD_SEGMENT_ARRAY_CAPACITY_DEFINED
namespace detail {
inline std::size_t CheckedSegmentLeafBase(std::size_t count, std::size_t limit, const char* error) {
    if (count == 0) return 1;
    if (count > std::bit_floor(limit)) throw std::length_error(error);
    return std::bit_ceil(count);
}

inline int CheckedSegmentArrayCount(std::size_t count, const char* error) {
    if (count > static_cast<std::size_t>(std::numeric_limits<int>::max())) throw std::length_error(error);
    return static_cast<int>(count);
}
}
#endif

#ifndef NEO_RANGE_ADD_RANGE_GCD_SEGMENT_TREE_DEFINED
#define NEO_RANGE_ADD_RANGE_GCD_SEGMENT_TREE_DEFINED
template<class S, auto op, auto e>
class SegmentTree {
    static_assert(std::is_invocable_r_v<S, decltype(op), S, S>, "SegmentTree: op(S,S) must return S");
    static_assert(std::is_invocable_r_v<S, decltype(e)>, "SegmentTree: e() must return S");
    using HldSegmentTag = void;
    template<class> friend struct ::range_add_range_gcd_internal::detail::HldSegmentAccess;
    S identity_;
    std::size_t n_ = 0, base_ = 1;
    std::vector<S> data_;
    static std::size_t leaf_base(std::size_t n) {
        return detail::CheckedSegmentLeafBase(n, std::vector<S>{}.max_size() / 2, "SegmentTree: size");
    }
    static std::size_t checked_size(int n) {
#ifndef NDEBUG
        if (n < 0) throw std::invalid_argument("SegmentTree: negative size");
#endif
        return static_cast<std::size_t>(n);
    }
    static int vector_size(const std::vector<S>& values) {
        return detail::CheckedSegmentArrayCount(values.size(), "SegmentTree: int size overflow");
    }
    void check_index(int i) const {
#ifndef NDEBUG
        if (i < 0 || static_cast<std::size_t>(i) >= n_) throw std::out_of_range("SegmentTree: index");
#else
        (void)i;
#endif
    }
    void check_range(int l, int r) const {
#ifndef NDEBUG
        if (l < 0 || l > r || static_cast<std::size_t>(r) > n_) throw std::out_of_range("SegmentTree: range");
#else
        (void)l; (void)r;
#endif
    }
    static unsigned aligned_node(unsigned value) {
        if (value == 0) __builtin_unreachable();
        return value >> std::countr_zero(value);
    }
    void rebuild() {
        for (auto p = base_; p > 1;) {
            --p;
            data_[p] = std::invoke(op, data_[2 * p], data_[2 * p + 1]);
        }
    }
    void update_carried_ancestors(std::size_t p) {
        if (p <= 1) return;
        S value = std::as_const(data_)[p];
        while (p > 1) {
            const S sibling = std::as_const(data_)[p ^ 1];
            const S left = (p & 1) ? sibling : value;
            const S right = (p & 1) ? value : sibling;
            value = std::invoke(op, left, right);
            p >>= 1;
            data_[p] = std::as_const(value);
        }
    }
    void update_ancestors(std::size_t p) {
        if constexpr (std::is_trivially_copyable_v<S> && std::is_copy_constructible_v<S> &&
                      std::is_copy_assignable_v<S> && sizeof(S) <= 16 &&
                      std::is_invocable_r_v<S, decltype(op), const S&, const S&>) {
#if defined(__clang__)
            if constexpr (sizeof(S) > 8) {
                // 照会を含む呼び出し側のコードが膨らむのを抑える。
                [[clang::noinline]] update_carried_ancestors(p);
                return;
            }
#endif
            update_carried_ancestors(p);
        } else {
            for (p >>= 1; p; p >>= 1) data_[p] = std::invoke(op, data_[2 * p], data_[2 * p + 1]);
        }
    }
public:
    SegmentTree() : SegmentTree(0) {}
    explicit SegmentTree(int n)
        : identity_(std::invoke(e)), n_(checked_size(n)), base_(leaf_base(n_)),
          data_(n_ ? 2 * base_ : 0, identity_) {}
    explicit SegmentTree(const std::vector<S>& values) : SegmentTree(vector_size(values)) {
        if (!n_) return;
        std::copy(values.begin(), values.end(), data_.begin() + base_);
        rebuild();
    }
    SegmentTree(const SegmentTree&) = default;
    SegmentTree& operator=(const SegmentTree& other) {
        if (this != &other) { SegmentTree replacement(other); swap(replacement); }
        return *this;
    }
    SegmentTree(SegmentTree&& other)
        : identity_(other.identity_), n_(other.n_), base_(other.base_), data_(std::move(other.data_)) {
        other.n_ = 0; other.base_ = 1; other.data_.clear();
    }
    SegmentTree& operator=(SegmentTree&& other) {
        if (this != &other) { SegmentTree replacement(std::move(other)); swap(replacement); }
        return *this;
    }
    int size() const noexcept { return static_cast<int>(n_); }
    bool empty() const noexcept { return n_ == 0; }
    S get(int i) const { check_index(i); return data_[base_ + static_cast<std::size_t>(i)]; }
    void set(int i, S value) {
        check_index(i);
        const auto p = base_ + static_cast<std::size_t>(i);
        data_[p] = std::move(value);
        update_ancestors(p);
    }
    template<class F> void transform(int i, F&& f) {
        check_index(i);
        const auto p = base_ + static_cast<std::size_t>(i);
        data_[p] = std::invoke(std::forward<F>(f), std::as_const(data_)[p]);
        update_ancestors(p);
    }
    S prod(int l, int r) const {
        check_range(l, r);
        if (l == r) return identity_;
        // n<=INT_MAXなので葉番号はunsignedに収まり、両端は常に正。
        unsigned first = static_cast<unsigned>(base_) + static_cast<unsigned>(l);
        unsigned last = static_cast<unsigned>(base_) + static_cast<unsigned>(r);
        auto step = first & (~first + 1);
        if (step > last - first) {
            // firstの整列幅より残りが短ければ、右端の下位bitを落としてfirstへ戻れる。
            S result = data_[aligned_node(last) - 1];
            last -= last & (~last + 1);
            while (first < last) {
                result = std::invoke(op, data_[aligned_node(last) - 1], result);
                last -= last & (~last + 1);
            }
            return result;
        }
        // 左から最大の整列ブロックを選ぶ。最初は節点をコピーし、単位元との積を省く。
        S left = data_[aligned_node(first)];
        first += step;
        if (first == last) return left;
        // 短い残区間では分割点の計算を省く。
        if (last - first <= 32) {
            while (first < last && (step = first & (~first + 1)) <= last - first) {
                left = std::invoke(op, left, data_[aligned_node(first)]);
                first += step;
            }
            if (first == last) return left;
            S right = data_[aligned_node(last) - 1];
            last -= last & (~last + 1);
            while (first < last) {
                right = std::invoke(op, data_[aligned_node(last) - 1], right);
                last -= last & (~last + 1);
            }
            return std::invoke(op, left, right);
        }
        // 左走査が止まる整列境界を先に求め、独立な左右の積を交互に進める。
        const unsigned stop = last & (0U - std::bit_floor((first - 1) ^ (last - 1)));
        if (stop == last) {
            while (first < stop) {
                left = std::invoke(op, left, data_[aligned_node(first)]);
                first += first & (~first + 1);
            }
            return left;
        }
        S right = data_[aligned_node(last) - 1];
        last -= last & (~last + 1);
        while (first < stop && last > stop) {
            left = std::invoke(op, left, data_[aligned_node(first)]);
            first += first & (~first + 1);
            right = std::invoke(op, data_[aligned_node(last) - 1], right);
            last -= last & (~last + 1);
        }
        while (first < stop) {
            left = std::invoke(op, left, data_[aligned_node(first)]);
            first += first & (~first + 1);
        }
        while (last > stop) {
            right = std::invoke(op, data_[aligned_node(last) - 1], right);
            last -= last & (~last + 1);
        }
        return std::invoke(op, left, right);
    }
    S all_prod() const { return n_ ? data_[1] : identity_; }
    template<bool (*Pred)(S)> int max_right(int l) const { return max_right(l, Pred); }
    template<class Pred> int max_right(int l, Pred pred) const {
        check_range(l, l);
#ifndef NDEBUG
        if (!std::invoke(pred, identity_)) throw std::invalid_argument("SegmentTree: predicate(e())");
#endif
        if (static_cast<std::size_t>(l) == n_) return size();
        S accumulated = identity_;
        auto node = base_ + static_cast<std::size_t>(l);
        while (true) {
            while (!(node & 1)) node >>= 1;
            S candidate = std::invoke(op, accumulated, data_[node]);
            if (!std::invoke(pred, candidate)) {
                while (node < base_) {
                    node *= 2;
                    S next = std::invoke(op, accumulated, data_[node]);
                    if (std::invoke(pred, next)) { accumulated = std::move(next); ++node; }
                }
                return static_cast<int>(std::min(n_, node - base_));
            }
            accumulated = std::move(candidate);
            ++node;
            if ((node & (node - 1)) == 0) return size();
        }
    }
    template<bool (*Pred)(S)> int min_left(int r) const { return min_left(r, Pred); }
    template<class Pred> int min_left(int r, Pred pred) const {
        check_range(r, r);
#ifndef NDEBUG
        if (!std::invoke(pred, identity_)) throw std::invalid_argument("SegmentTree: predicate(e())");
#endif
        if (r == 0) return 0;
        S accumulated = identity_;
        auto node = base_ + static_cast<std::size_t>(r);
        while (true) {
            --node;
            while (node > 1 && (node & 1)) node >>= 1;
            S candidate = std::invoke(op, data_[node], accumulated);
            if (!std::invoke(pred, candidate)) {
                while (node < base_) {
                    node = 2 * node + 1;
                    S next = std::invoke(op, data_[node], accumulated);
                    if (std::invoke(pred, next)) { accumulated = std::move(next); --node; }
                }
                return static_cast<int>(node + 1 - base_);
            }
            accumulated = std::move(candidate);
            if ((node & (node - 1)) == 0) return 0;
        }
    }
    std::vector<S> values() const {
        if (!n_) return {};
        return std::vector<S>(data_.begin() + base_, data_.begin() + base_ + n_);
    }
    void assign(const std::vector<S>& values) { SegmentTree replacement(values); swap(replacement); }
    void reset(int n) { SegmentTree replacement(n); swap(replacement); }
    void reset() { std::fill(data_.begin(), data_.end(), identity_); }
    void clear() noexcept { data_.clear(); n_ = 0; base_ = 1; }
    void swap(SegmentTree& other) noexcept(std::is_nothrow_swappable_v<S>) {
        using std::swap;
        swap(identity_, other.identity_);
        swap(n_, other.n_); swap(base_, other.base_); data_.swap(other.data_);
    }
};
#endif

} // namespace range_add_range_gcd_internal

namespace range_add_range_gcd_internal {

#ifndef NEO_RANGE_ADD_RANGE_GCD_RANGE_ADD_RANGE_GCD_DEFINED
#define NEO_RANGE_ADD_RANGE_GCD_RANGE_ADD_RANGE_GCD_DEFINED

template <std::signed_integral T = std::int64_t>
class RangeAddRangeGcd
{
    using Unsigned = std::make_unsigned_t<T>;

    struct Differences
    {
        std::vector<Unsigned> modular;
        std::vector<Unsigned> magnitude;
    };

    static constexpr Unsigned merge_gcd(Unsigned a, Unsigned b) noexcept
    {
        return std::gcd(a, b);
    }

    static constexpr Unsigned zero() noexcept
    {
        return 0;
    }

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
    SegmentTree<Unsigned, merge_gcd, zero> magnitude_;
};

template <std::signed_integral T>
RangeAddRangeGcd(const std::vector<T> &) -> RangeAddRangeGcd<T>;

#endif

} // namespace range_add_range_gcd_internal

using range_add_range_gcd_internal::RangeAddRangeGcd;
