#pragma once
// 文字列の巡回シフト (回転) を辞書順に並べる。
//   cyclic_rotation_ranks(text)               // 各開始位置の回転の辞書順の順位 (同じ回転は同じ順位、欠番なし)
//   cyclic_rotation_ranks(texts)              // 同じ長さの複数の文字列をまとめて順位付け
//   cyclic_rotation_order(text)               // 開始位置を回転の辞書順に並べる (同じ順位は開始位置の小さい順)
//   count_cyclic_rotation_pairs(first, second) // 同じ長さの 2 つで、first の回転 <= second の回転となる開始位置の組の数
// 1 つの文字列は O(n)。
// reinsirk の sirkit-cpp-library の String/Cyclic_Rotation_Order.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。同梱の接尾辞配列は公開の suffix_array と lcp_array に替えた。AtCoder ABC272 F の提出が使う。
// Library: String/Cyclic_Rotation_Order.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考（接尾辞配列による回転対の数え上げ）: https://atcoder.jp/contests/abc272/editorial/4988
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/cyclic_rotation_order.md
//
// API一覧
// cyclic_rotation_ranks(text): 各巡回シフトの辞書順順位。0始まりで同じ回転は同順位、欠番なし。
// cyclic_rotation_ranks(texts): 同じ長さnのm個の文字列を一緒に順位付け。結果[i*n+j]は第i文字列の開始位置j。
// cyclic_rotation_order(text): 開始位置を回転の辞書順に並べる。同順位では開始位置の小さい順。
// count_cyclic_rotation_pairs(first,second): 同じ長さの2列についてfirstの回転<=secondの回転となる開始位置対の個数。
// 符号なしバイト順。空文字には開始位置がなく、結果は空または0。2*m*n<=INT_MAX-2。
// 複数列の順位はO(m*n+m+1)時間・O(m*n+1)領域。他はO(n+1)時間・領域。

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#include "neo/base/ds/string/suffix_array.hpp"

namespace cyclic_rotation_internal {

#ifndef NEO_CYCLIC_ROTATION_CYCLIC_ROTATION_ORDER_DEFINED
#define NEO_CYCLIC_ROTATION_CYCLIC_ROTATION_ORDER_DEFINED

namespace detail
{
inline std::size_t checked_rotation_count(std::size_t width, std::size_t words)
{
    constexpr auto limit = static_cast<std::size_t>(std::numeric_limits<int>::max() - 2);
    if (words > limit / 2 / width)
    {
        throw std::length_error("cyclic_rotation_ranks: input too long");
    }
    return words * width;
}
} // namespace detail

[[nodiscard]] inline std::vector<int> cyclic_rotation_ranks(std::span<const std::string_view> texts)
{
    if (texts.empty())
    {
        return {};
    }
    const auto length = texts.front().size();
    for (const auto text : texts)
    {
        if (text.size() != length)
        {
            throw std::invalid_argument("cyclic_rotation_ranks: unequal lengths");
        }
    }
    if (length == 0)
    {
        return {};
    }

    const auto count = ::cyclic_rotation_internal::detail::checked_rotation_count(length, texts.size());
    const auto stride = 2 * length;
    std::string joined;
    joined.reserve(2 * count);
    for (const auto text : texts)
    {
        joined.append(text);
        joined.append(text);
    }
    const auto suffixes = suffix_array(joined);
    const auto adjacent_lcp = lcp_array(joined, suffixes);

    std::vector<int> ranks(count);
    int rank = 0;
    bool seen_rotation = false;
    // 長さlengthの接頭辞が同じ接尾辞を一つの順位にまとめる。
    for (std::size_t slot = 0; slot < suffixes.size(); ++slot)
    {
        if (slot == 0 || adjacent_lcp[slot - 1] < static_cast<int>(length))
        {
            rank += seen_rotation;
            seen_rotation = false;
        }
        const auto position = static_cast<std::size_t>(suffixes[slot]);
        const auto offset = position % stride;
        if (offset < length)
        {
            ranks[position / stride * length + offset] = rank;
            seen_rotation = true;
        }
    }
    return ranks;
}

[[nodiscard]] inline std::vector<int> cyclic_rotation_ranks(std::string_view text)
{
    return cyclic_rotation_ranks(std::span<const std::string_view>(&text, 1));
}

[[nodiscard]] inline std::vector<int> cyclic_rotation_order(std::string_view text)
{
    const auto ranks = cyclic_rotation_ranks(text);
    std::vector<int> order(ranks.size());
    std::vector<std::size_t> next(ranks.size() + 1);
    for (const auto rank : ranks)
    {
        ++next[static_cast<std::size_t>(rank) + 1];
    }
    std::partial_sum(next.begin(), next.end(), next.begin());
    for (std::size_t i = 0; i < ranks.size(); ++i)
    {
        order[next[static_cast<std::size_t>(ranks[i])]++] = static_cast<int>(i);
    }
    return order;
}

[[nodiscard]] inline std::uint64_t count_cyclic_rotation_pairs(std::string_view first, std::string_view second)
{
    const auto ranks = cyclic_rotation_ranks(std::array{first, second});
    std::vector<std::uint32_t> counts(ranks.size());
    for (std::size_t i = 0; i < first.size(); ++i)
    {
        ++counts[static_cast<std::size_t>(ranks[i])];
    }
    std::partial_sum(counts.begin(), counts.end(), counts.begin());
    std::uint64_t result = 0;
    for (std::size_t i = first.size(); i < ranks.size(); ++i)
    {
        result += counts[static_cast<std::size_t>(ranks[i])];
    }
    return result;
}

#endif

} // namespace cyclic_rotation_internal

using cyclic_rotation_internal::count_cyclic_rotation_pairs;
using cyclic_rotation_internal::cyclic_rotation_order;
using cyclic_rotation_internal::cyclic_rotation_ranks;
