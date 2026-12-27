#pragma once
// 列の区間の mex (含まれない最小の非負整数) を、区間をまとめて受けて答える (オフライン)。全区間の mex の度数も出せる。
//   range_mex(values, queries)        // queries は RangeMexQuery{left, right} (半開) の並び。答えは照会の順
//   subarray_mex_histogram(values)    // 空でない全区間の mex の出現回数を、0 から N まで
// 区間の長さの最大を K として O((N + Q) log K)。values は整数の列なら型を問わない (負の値も可)。
// reinsirk の sirkit-cpp-library の Algorithm/Range_Mex.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) の写し。
// AtCoder ABC194 E の提出 (120 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は range_mex_internal)、入力の検査は NDEBUG のときに省く。値の列は
// std::int64_t に限らず受ける。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Algorithm/Range_Mex.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/range_mex.md
//
// API一覧
// RangeMexQuery{left,right}: 0始まりの半開区間[left,right)。0<=left<=right<=N。
// range_mex(values,queries): 各区間のmex（含まれない最小の非負整数）を照会順で返す。空区間は0。
// 最長の区間長をKとしてO((N+Q)log(K+2))時間・O(N+Q)領域。
// subarray_mex_histogram(values): 全非空区間のmexの出現回数を0からNまで返す。O((N+1)log(N+2))時間・O(N+1)領域。
// 配列の要素は符号付き64ビット整数。負の値も許す。

#include <algorithm>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

struct RangeMexQuery
{
    std::size_t left;
    std::size_t right;
};

namespace range_mex_internal
{
inline std::size_t range_mex_base(std::size_t max_length)
{
    constexpr auto kMaxBase = std::size_t{1} << (std::numeric_limits<std::size_t>::digits - 2);
    if (max_length >= kMaxBase)
    {
        throw std::length_error("range_mex: interval too long");
    }
    return std::bit_ceil(max_length + 1);
}

inline std::uint64_t mex_subarray_count(std::size_t n)
{
    const auto odd = std::uint64_t{n | std::size_t{1}};
    const auto half_even = std::uint64_t{n / 2 + (n % 2)};
    if (half_even != 0 && odd > std::numeric_limits<std::uint64_t>::max() / half_even)
    {
        throw std::overflow_error("subarray_mex_histogram: interval count overflows");
    }
    return odd * half_even;
}

// 各左端で条件を満たす最小の右端は、単調非減少。同じ右端になる左端を区間ごとに保持する。
class MexRightBounds
{
public:
    MexRightBounds(std::size_t size, std::uint64_t count)
        : count_(count)
    {
        for (std::size_t pos = 0; pos <= size; ++pos)
        {
            bounds_.emplace_hint(bounds_.end(), pos, pos);
        }
    }

    void raise(std::size_t left, std::size_t height)
    {
        const auto head = std::prev(bounds_.upper_bound(left));
        if (head->second >= height)
        {
            return;
        }
        auto end = head;
        auto through = left;
        do
        {
            const auto next = std::next(end);
            count_ -= std::uint64_t{next->first - through} * (height - end->second);
            through = next->first;
            end = next;
        } while (end->second < height); // 左端がheight以降なら元の右端もheight以上になる。
        bounds_.erase(head->first == left ? head : std::next(head), end);
        bounds_.emplace_hint(end, left, height);
    }

    [[nodiscard]] std::uint64_t count() const
    {
        return count_;
    }

private:
    std::map<std::size_t, std::size_t> bounds_;
    std::uint64_t count_;
};
} // namespace range_mex_internal

// values は整数の列 (vector<int>、vector<long long>、span など)。
template <std::ranges::random_access_range Values>
    requires std::integral<std::ranges::range_value_t<Values>>
std::vector<std::size_t> range_mex(const Values &values, std::span<const RangeMexQuery> queries)
{
    std::size_t max_length = 0;
    std::size_t last_right = 0;
    for (const auto &[left, right] : queries)
    {
#ifndef NDEBUG
        if (left > right || right > static_cast<std::size_t>(std::ranges::size(values)))
        {
            throw std::out_of_range("range_mex: invalid interval");
        }
#endif
        if (left < right)
        {
            max_length = std::max(max_length, right - left);
            last_right = std::max(last_right, right);
        }
    }
    const auto no_query = queries.size();
    std::vector<std::size_t> result(no_query);
    if (max_length == 0)
    {
        return result;
    }
    std::vector<std::size_t> head(last_right, no_query), next_query(no_query);
    for (std::size_t id = 0; id < no_query; ++id)
    {
        const auto &[left, right] = queries[id];
        if (left < right)
        {
            next_query[id] = std::exchange(head[right - 1], id);
        }
    }
    const auto base = range_mex_internal::range_mex_base(max_length);
    std::vector<std::size_t> minimum(base * 2);
    for (std::size_t i = 0; i < last_right; ++i)
    {
        const auto value = std::ranges::begin(values)[i];
        if (value >= 0 && static_cast<std::uint64_t>(value) <= max_length)
        {
            auto node = base + static_cast<std::size_t>(value);
            minimum[node] = i + 1; // 1始まりの位置と未出現を表す0を区別する。
            while (node > 1)
            {
                node /= 2;
                minimum[node] = std::min(minimum[2 * node], minimum[2 * node + 1]);
            }
        }
        for (auto id = head[i]; id != no_query; id = next_query[id])
        {
            auto node = std::size_t{1};
            while (node < base)
            {
                node *= 2;
                if (minimum[node] > queries[id].left)
                {
                    ++node;
                }
            }
            result[id] = node - base;
        }
    }
    return result;
}

template <std::ranges::random_access_range Values>
    requires std::integral<std::ranges::range_value_t<Values>>
std::vector<std::uint64_t> subarray_mex_histogram(const Values &values)
{
    const auto n = static_cast<std::size_t>(std::ranges::size(values));
    auto count = range_mex_internal::mex_subarray_count(n);
    std::vector<std::uint64_t> result(n + 1);
    std::vector<std::vector<std::size_t>> occurrence(n);
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto value = std::ranges::begin(values)[i];
        if (value >= 0 && static_cast<std::uint64_t>(value) < n)
        {
            occurrence[static_cast<std::size_t>(value)].push_back(i);
        }
    }
    range_mex_internal::MexRightBounds right_bounds(n, count);
    for (std::size_t value = 0; value < n && count != 0; ++value)
    {
        std::size_t start = 0;
        for (const auto pos : occurrence[value])
        {
            right_bounds.raise(start, pos);
            start = pos + 1;
        }
        if (start < n)
        {
            right_bounds.raise(start, n);
        }
        const auto remaining = right_bounds.count();
        result[value] = count - remaining;
        count = remaining;
    }
    result[n] = count;
    return result;
}
