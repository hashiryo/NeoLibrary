#pragma once
// 幅 k の窓を 1 つずつずらしたときの、各窓の最小 (比較を渡せば最大など) を、単調な両端キューで O(n) で求める。2 次元版もある。
//   sliding_window_extrema(values, k[, compare])         // 各窓で選んだ値 (窓の左端の昇順)。compare は既定で std::less<> (最小)
//   sliding_window_argextrema(values, k[, compare])      // 各窓で選んだ要素の添字
//   sliding_window_extrema_2d(grid, kh, kw[, compare])   // 高さ kh、幅 kw の各窓から選んだ値 (grid は長方形の vector<vector<T>>)。O(HW)
// std::greater<>{} を渡すと最大。等しい候補では、添字 (2 次元では行、次に列) の小さいものを選ぶ。窓が入力より大きいか、幅が 0 なら空。
// reinsirk の sirkit-cpp-library の DataStructure/Sliding_Window_Extrema.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。AOJ DSL_3_D の提出 (2 ms) と AtCoder ABC228 F の提出 (34 ms、2 次元版) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は sliding_window_extrema_internal)、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: DataStructure/Sliding_Window_Extrema.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考: https://atcoder.jp/contests/abc228/editorial/2945
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/sliding_window_extrema.md
//
// API一覧
// sliding_window_argextrema(values,k,compare=std::less<>{}): 幅kの各窓で選ぶ要素の0始まり添字を返す。
// sliding_window_extrema(values,k,compare=std::less<>{}): 同じ窓の選んだ値を返す。
// 長さnをO(1)で取得しランダムアクセスできる列。O(n)時間・O(k)作業領域。出力は左端の昇順。
// sliding_window_extrema_2d(grid,kh,kw,compare=std::less<>{}): 高さkh、幅kwの各窓から値を選ぶ。
// gridは長方形のvector<vector<T>>。O(HW)時間・O(H(W-kw+1)+max(kh,kw))追加領域。
// compareはconst呼出し可能な狭義弱順序。std::greater<>{}なら最大値。等価な候補では行、次いで列の小さいものを選ぶ。
// 幅または高さ0、または窓が入力より大きければ空配列。検査有効時に不揃いな行は例外。

#include <algorithm>
#include <cstddef>
#include <functional>
#include <iterator>
#include <ranges>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace sliding_window_extrema_internal
{
template <class Sequence>
concept WindowExtremaRange =
    std::ranges::random_access_range<const Sequence> && std::ranges::sized_range<const Sequence>;

template <class At, class Compare, class Emit>
void ScanWindowExtrema(std::size_t length, std::size_t width, std::vector<std::size_t> &queue, const At &at,
                       const Compare &compare, const Emit &emit)
{
    std::size_t head = 0;
    std::size_t tail = 0;
    std::size_t count = 0;
    for (std::size_t i = 0; i < length; ++i)
    {
        if (i >= width && queue[head] <= i - width)
        {
            if (++head == width)
            {
                head = 0;
            }
            --count;
        }

        const auto &current = at(i);
        while (count != 0)
        {
            const auto back = (tail == 0 ? width : tail) - 1;
            if (!std::invoke(compare, current, at(queue[back])))
            {
                break;
            }
            tail = back;
            --count;
        }
        queue[tail] = i;
        if (++tail == width)
        {
            tail = 0;
        }
        ++count;
        if (i >= width - 1)
        {
            emit(i - (width - 1), queue[head]);
        }
    }
}

template <bool Indices, WindowExtremaRange Sequence, class Compare>
auto SlidingWindowExtrema(const Sequence &values, std::size_t width, const Compare &compare)
{
    using Element = std::ranges::range_value_t<const Sequence>;
    using Result = std::conditional_t<Indices, std::size_t, Element>;
    std::vector<Result> output;
    const auto length = static_cast<std::size_t>(std::ranges::size(values));
    if (width == 0 || width > length)
    {
        return output;
    }

    std::vector<std::size_t> queue(width);
    output.reserve(length - width + 1);
    const auto at = [first = std::ranges::begin(values)](std::size_t i) -> decltype(auto) {
        return first[static_cast<std::iter_difference_t<decltype(first)>>(i)];
    };
    ScanWindowExtrema(length, width, queue, at, compare, [&](std::size_t, std::size_t selected) {
        if constexpr (Indices)
        {
            output.push_back(selected);
        }
        else
        {
            output.emplace_back(at(selected));
        }
    });
    return output;
}
} // namespace reinsirk::detail

template <::sliding_window_extrema_internal::WindowExtremaRange Sequence, class Compare = std::less<>>
[[nodiscard]] std::vector<std::size_t> sliding_window_argextrema(const Sequence &values, std::size_t width,
                                                               const Compare &compare = {})
{
    return ::sliding_window_extrema_internal::SlidingWindowExtrema<true>(values, width, compare);
}

template <::sliding_window_extrema_internal::WindowExtremaRange Sequence, class Compare = std::less<>>
[[nodiscard]] std::vector<std::ranges::range_value_t<const Sequence>>
sliding_window_extrema(const Sequence &values, std::size_t width, const Compare &compare = {})
{
    return ::sliding_window_extrema_internal::SlidingWindowExtrema<false>(values, width, compare);
}

template <class T, class Compare = std::less<>>
[[nodiscard]] std::vector<std::vector<T>> sliding_window_extrema_2d(
    const std::vector<std::vector<T>> &grid, std::size_t window_height, std::size_t window_width,
    const Compare &compare = {})
{
    const auto height = grid.size();
    const auto width = grid.empty() ? 0 : grid.front().size();
#ifndef NDEBUG
    for (const auto &row : grid)
    {
        if (row.size() != width)
        {
            throw std::invalid_argument("sliding_window_extrema_2d: ragged grid");
        }
    }
#endif
    if (window_height == 0 || window_width == 0 || window_height > height || window_width > width)
    {
        return {};
    }

    const auto horizontal_width = width - window_width + 1;
    std::vector<std::size_t> queue(std::max(window_height, window_width));
    std::vector<std::vector<T>> output(height);
    for (std::size_t y = 0; y < height; ++y)
    {
        const auto &row = grid[y];
        output[y].reserve(horizontal_width);
        ::sliding_window_extrema_internal::ScanWindowExtrema(
            width, window_width, queue, [&](std::size_t x) -> decltype(auto) { return row[x]; }, compare,
            [&](std::size_t, std::size_t selected) { output[y].push_back(row[selected]); });
    }

    for (std::size_t x = 0; x < horizontal_width; ++x)
    {
        const auto at = [&](std::size_t y) -> decltype(auto) { return std::as_const(output)[y][x]; };
        // 出力を書き込む行は現在の窓の先頭で、次の窓から外れる。
        ::sliding_window_extrema_internal::ScanWindowExtrema(
            height, window_height, queue, at, compare, [&](std::size_t y, std::size_t selected) {
                if (y != selected)
                {
                    output[y][x] = at(selected);
                }
            });
    }
    output.resize(height - window_height + 1);
    return output;
}
