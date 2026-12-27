#pragma once
// ヒストグラムに内接する最大の長方形と、条件を満たすマスだけからなる格子の最大の長方形を、単調なスタックで線形時間で求める。
//   largest_histogram_rectangle(heights)          // 幅 1 の棒の並び。答えは HistogramRectangle{left, right, height, area}
//   largest_grid_rectangle(rows, cols, accepted)  // accepted(row, col) を行優先で各マス 1 回呼ぶ。答えは GridRectangle
// ヒストグラムは O(n) 時間と O(n) の領域、格子は O(HW) 時間と O(W) の領域。座標は 0 始まりの半開。
// reinsirk の sirkit-cpp-library の Algorithm/Largest_Rectangle.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。AOJ DPL_3_B の提出 (0 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は largest_rectangle_internal)、入力の検査は NDEBUG のときに省く。棒の高さの列は
// std::uint64_t に限らず受ける。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Algorithm/Largest_Rectangle.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/largest_rectangle.md
// 参考（Verify問題）: https://atcoder.jp/contests/abc189/tasks/abc189_c
//
// API一覧
// largest_histogram_rectangle(heights): 幅1の棒に内接する最大長方形。{left,right,height,area}を返す。
// heightsは非負uint64_t列。O(n)時間・O(n)領域。
// largest_grid_rectangle(rows,cols,accepted): 条件を満たすセルだけからなる最大長方形。
// {top,bottom,left,right,area}を返す。accepted(row,col)を行優先で各セル1回呼ぶ。O(HW)時間・O(W)領域。
// 座標は0始まり・半開区間。面積0なら全フィールド0。最大面積がuint64_tを超える場合はoverflow_error。

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <vector>

struct HistogramRectangle
{
    std::size_t left = 0, right = 0;
    std::uint64_t height = 0, area = 0;
};

struct GridRectangle
{
    std::size_t top = 0, bottom = 0, left = 0, right = 0;
    std::uint64_t area = 0;
};

namespace largest_rectangle_internal
{
struct HistogramBar
{
    std::size_t left = 0;
    std::uint64_t height = 0;
};

template <class Heights>
HistogramRectangle ScanHistogram(const Heights &heights, std::vector<HistogramBar> &stack)
{
    const auto count = static_cast<std::size_t>(std::ranges::size(heights));
    stack.clear();
    HistogramRectangle best;
    const auto extend = [&](std::size_t right, std::uint64_t height)
    {
        auto left = right;
        // 低い棒が現れたら、それまで延ばせた長方形の右端が決まる。
        while (!stack.empty() && stack.back().height > height)
        {
            const auto bar = stack.back();
            stack.pop_back();
            left = bar.left;
            const auto width = right - left;
            if (width > std::numeric_limits<std::uint64_t>::max() / bar.height)
            {
                throw std::overflow_error("largest_histogram_rectangle: area exceeds uint64_t");
            }
            const auto area = bar.height * width;
            if (area > best.area)
            {
                best = {left, right, bar.height, area};
            }
        }
        if (height != 0 && (stack.empty() || stack.back().height < height))
        {
            stack.push_back({left, height});
        }
    };
    for (std::size_t i = 0; i < count; ++i)
    {
        extend(i, static_cast<std::uint64_t>(std::ranges::begin(heights)[i]));
    }
    extend(count, 0);
    return best;
}
}

// heights は 0 以上の整数の列 (vector<int>、vector<long long>、span など)。
template <std::ranges::random_access_range Heights>
    requires std::integral<std::ranges::range_value_t<Heights>>
HistogramRectangle largest_histogram_rectangle(const Heights &heights)
{
    std::vector<largest_rectangle_internal::HistogramBar> stack;
    stack.reserve(std::ranges::size(heights));
    return largest_rectangle_internal::ScanHistogram(heights, stack);
}

template <class Accepted>
GridRectangle largest_grid_rectangle(std::size_t rows, std::size_t columns, Accepted &&accepted)
{
    if (rows == 0 || columns == 0)
    {
        return {};
    }
    std::vector<std::uint64_t> heights(columns);
    std::vector<largest_rectangle_internal::HistogramBar> stack;
    stack.reserve(columns);
    GridRectangle best;
    // 現在の行を下端として、各列で条件が連続した高さを使う。
    for (std::size_t row = 0; row < rows; ++row)
    {
        for (std::size_t column = 0; column < columns; ++column)
        {
            heights[column] = accepted(row, column) ? heights[column] + 1 : 0;
        }
        const auto current = largest_rectangle_internal::ScanHistogram(heights, stack);
        if (current.area > best.area)
        {
            best = {row + 1 - static_cast<std::size_t>(current.height), row + 1,
                    current.left, current.right, current.area};
        }
    }
    return best;
}
