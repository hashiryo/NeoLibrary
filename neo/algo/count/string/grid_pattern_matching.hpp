#pragma once
// 文字の格子 (H 行 W 列) の中で、R 行 C 列の模様と完全に一致する長方形の左上を、行優先の順に全部返す (重なる一致も数える)。
//   find_grid_pattern(text, pattern)   // どちらも std::string_view に変換できる行の並び。答えは {行, 列} の並び
// 時間は O(H + R + σ(HW + RC) + K) (σ は模様に出てくる異なる文字の数、K は一致の数)、追加の領域は O(RC + W + K)。
// reinsirk の sirkit-cpp-library の String/Grid_Pattern_Matching.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。AOJ ALDS1_14_C の提出が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は grid_pattern_matching_internal)、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: String/Grid_Pattern_Matching.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考: R. S. Bird, Two dimensional pattern matching (1977).
// https://ora.ox.ac.uk/objects/uuid:8831b471-0180-41d7-b60e-f590cd428368
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/grid_pattern_matching.md
//
// API一覧
// find_grid_pattern(text, pattern): 長方形の完全一致の左上座標 {行, 列} を0始まりの行優先順で返す。
// 各行はstd::string_viewへ変換できるバイト列。重なりも列挙する。高さまたは幅が0なら空配列を返す。
// 行の長さが不揃いなら検査有効時にstd::invalid_argument。
// 時間O(H+R+σ(HW+RC)+K)、追加領域O(RC+W+K)。盤面H×W、パターンR×C、一致数K、
// σはパターンに含まれる異なるバイト数（非空なら1..256）。

#include <array>
#include <cstddef>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace grid_pattern_matching_internal
{
template <class Grid>
concept GridPatternRows = requires(const Grid &grid, std::size_t index) {
    static_cast<std::size_t>(grid.size());
    std::string_view{grid[index]};
};

template <GridPatternRows Grid>
std::size_t grid_pattern_width(const Grid &grid)
{
    if (grid.size() == 0)
    {
        return 0;
    }
    const auto width = std::string_view{grid[0]}.size();
#ifndef NDEBUG
    for (std::size_t row = 1; row < static_cast<std::size_t>(grid.size()); ++row)
    {
        if (std::string_view{grid[row]}.size() != width)
        {
            throw std::invalid_argument("find_grid_pattern: ragged grid");
        }
    }
#endif
    return width;
}

// 行の幅が共通なので、最長一致の状態番号をそのまま行の識別子にできる。
class GridPatternRowAutomaton
{
    struct Node
    {
        std::size_t first_child = 0;
        std::size_t next_sibling = 0;
        std::size_t failure = 0;
        unsigned char byte = 0;
    };

    std::array<std::size_t, 256> root_children_{};
    std::vector<Node> nodes_{1};

    [[nodiscard]] std::size_t child(std::size_t state, unsigned char byte) const
    {
        if (state == 0)
        {
            return root_children_[byte];
        }
        for (auto next = nodes_[state].first_child; next != 0; next = nodes_[next].next_sibling)
        {
            if (nodes_[next].byte == byte)
            {
                return next;
            }
        }
        return 0;
    }

public:
    std::size_t add(std::string_view row)
    {
        std::size_t state = 0;
        for (const unsigned char byte : row)
        {
            auto next = child(state, byte);
            if (next == 0)
            {
                next = nodes_.size();
                nodes_.push_back({0, nodes_[state].first_child, 0, byte});
                if (state == 0)
                {
                    root_children_[byte] = next;
                }
                else
                {
                    nodes_[state].first_child = next;
                }
            }
            state = next;
        }
        return state;
    }

    void build()
    {
        std::vector<std::size_t> order;
        order.reserve(nodes_.size() - 1);
        for (const auto state : root_children_)
        {
            if (state != 0)
            {
                order.push_back(state);
            }
        }
        for (std::size_t i = 0; i < order.size(); ++i)
        {
            const auto state = order[i];
            for (auto next = nodes_[state].first_child; next != 0; next = nodes_[next].next_sibling)
            {
                auto &node = nodes_[next];
                node.failure = step(nodes_[state].failure, node.byte);
                order.push_back(next);
            }
        }
    }

    [[nodiscard]] std::size_t step(std::size_t state, unsigned char byte) const
    {
        auto next = child(state, byte);
        while (next == 0 && state != 0)
        {
            state = nodes_[state].failure;
            next = child(state, byte);
        }
        return next;
    }
};
} // namespace grid_pattern_matching_internal

template <grid_pattern_matching_internal::GridPatternRows Text, grid_pattern_matching_internal::GridPatternRows Pattern>
[[nodiscard]] std::vector<std::pair<std::size_t, std::size_t>> find_grid_pattern(const Text &text, const Pattern &pattern)
{
    const auto text_width = grid_pattern_matching_internal::grid_pattern_width(text);
    const auto pattern_width = grid_pattern_matching_internal::grid_pattern_width(pattern);
    const auto text_height = static_cast<std::size_t>(text.size());
    const auto pattern_height = static_cast<std::size_t>(pattern.size());
    if (pattern_width == 0 || pattern_height > text_height || pattern_width > text_width)
    {
        return {};
    }

    grid_pattern_matching_internal::GridPatternRowAutomaton automaton;
    std::vector<std::size_t> row_ids;
    row_ids.reserve(pattern_height);
    for (std::size_t y = 0; y < pattern_height; ++y)
    {
        row_ids.push_back(automaton.add(std::string_view{pattern[y]}));
    }
    automaton.build();

    std::vector<std::size_t> border(pattern_height);
    for (std::size_t i = 1; i < pattern_height; ++i)
    {
        auto matched = border[i - 1];
        while (matched != 0 && row_ids[matched] != row_ids[i])
        {
            matched = border[matched - 1];
        }
        border[i] = matched + (row_ids[matched] == row_ids[i]);
    }

    const auto first_end = pattern_width - 1;
    std::vector<std::size_t> column_matches(text_width - first_end);
    std::vector<std::pair<std::size_t, std::size_t>> result;
    for (std::size_t y = 0; y < text_height; ++y)
    {
        const auto &row = text[y];
        const std::string_view bytes{row};
        std::size_t state = 0;
        for (std::size_t x = 0; x < first_end; ++x)
        {
            state = automaton.step(state, bytes[x]);
        }
        for (std::size_t x = first_end; x < text_width; ++x)
        {
            state = automaton.step(state, bytes[x]);
            auto &matched = column_matches[x - first_end];
            while (matched != 0 && row_ids[matched] != state)
            {
                matched = border[matched - 1];
            }
            matched += (row_ids[matched] == state);
            if (matched == pattern_height)
            {
                result.emplace_back(y - (pattern_height - 1), x - first_end);
                matched = border[matched - 1];
            }
        }
    }
    return result;
}
