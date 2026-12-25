#pragma once
// 2 つの列の編集距離 (1 文字の挿入、削除、置き換えを 1 回と数えた最小の回数、Levenshtein 距離) と、編集の操作列を求める。
//   edit_distance(a, b)               // O(nm) 時間、O(min(n, m)) の領域
//   edit_distance_at_most(a, b, k)    // 距離が k 以下ならその値、超えるなら std::nullopt。帯の中だけを見るので O(max(n, m) k)
//   edit_alignment(source, target[, equal])   // 最小の回数と操作の列 (std::string_view か std::span か std::vector。equal は std::span と std::vector のときだけ)
// reinsirk の sirkit-cpp-library の String/Edit_Distance.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) の写し。
// AOJ DPL_1_E の提出が使う。
// 変えた所: 同梱の編集操作の復元が別の二重読み込みの防ぎを持つので、名前空間 sirkit を edit_distance_internal に改名し、外には上の 3 つを
// using で出す。防ぎのマクロは NEO_EDIT_DISTANCE_ を頭に付け直し、入力の検査は NDEBUG のときに省く。中のコメントは元のまま、書式も
// 元のまま (整えるのは後に回す)。
// Library: String/Edit_Distance.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考（線形領域での分割復元）: https://doi.org/10.1145/360825.360861
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/edit_distance.md
//
// API一覧
// edit_distance(a,b): 1文字の挿入・削除・置換を各1回とした最小編集回数。O(n*m+1)時間・O(min(n,m)+1)領域。
// edit_distance_at_most(a,b,k): 距離がk以下ならその値、超えるならnullopt。
// k<max(n,m)のとき O((max(n,m)+1)*min(2*k+1,min(n,m)+1))時間・O(min(k,min(n,m))+1)領域。
//
// [同梱の編集操作の復元]
// edit_alignment: std::vectorをそのまま渡せる。spanへの変換時に要素はコピーしない。
// edit_alignment(source,target[,equal]): spanまたはvector (equalを渡せる) かstring_view (2引数だけ) を受け取り、最小編集回数と操作列を返す。
// spanとvectorではequal(a,b)で元の値aと先の値bの一致を判定する。既定比較は==。
// EditAlignment{distance,steps}: distanceは挿入・削除・置換の合計、stepsは先頭から処理する操作列。
// EditAction::kMatch/kReplaceは両列、kEraseは元の列、kInsertは先の列を1要素進める。
// n,mを長さとしてO(n*m+n+m+1)時間、結果を除きO(1+min(n,m)+log(max(n,m)+1))領域。
// 空の列にも対応。同じコストの操作列が複数あればいずれかを返す。

#include <algorithm>
#include <cstddef>
#include <functional>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <vector>
#include <optional>
#include <utility>

namespace edit_distance_internal {
#ifndef NEO_EDIT_DISTANCE_EDIT_ALIGNMENT_DEFINED
#define NEO_EDIT_DISTANCE_EDIT_ALIGNMENT_DEFINED

enum class EditAction : unsigned char
{
    kMatch,
    kReplace,
    kErase,
    kInsert,
};

struct EditAlignment
{
    std::size_t distance = 0;
    std::vector<EditAction> steps;
};

namespace detail
{
inline std::size_t checked_edit_alignment_size(std::size_t source, std::size_t target, std::size_t capacity)
{
    if (source > capacity || target > capacity - source)
    {
        throw std::length_error("edit_alignment: operation capacity exceeded");
    }
    return source + target;
}

template <bool Reverse, class A, class B, class Equal>
std::vector<std::size_t> edit_alignment_cost_row(std::span<const A> source, std::span<const B> target, Equal &equal)
{
    std::vector<std::size_t> length(target.size() + 1);
    std::iota(length.begin(), length.end(), std::size_t{0});
    for (std::size_t i = 0; i < source.size(); ++i)
    {
        const auto &a = source[Reverse ? source.size() - 1 - i : i];
        auto diagonal = length[0]++;
        for (std::size_t j = 0; j < target.size(); ++j)
        {
            const auto &b = target[Reverse ? target.size() - 1 - j : j];
            const auto previous = length[j + 1];
            length[j + 1] = std::min({length[j] + 1, previous + 1, diagonal + !std::invoke(equal, a, b)});
            diagonal = previous;
        }
    }
    return length;
}

template <class A, class B, class Equal>
std::size_t edit_alignment_split(std::span<const A> left, std::span<const A> right, std::span<const B> target,
                                 Equal &equal)
{
    const auto start = detail::edit_alignment_cost_row<false>(left, target, equal);
    const auto end = detail::edit_alignment_cost_row<true>(right, target, equal);
    std::size_t split = 0;
    auto best = start[0] + end[target.size()];
    for (std::size_t j = 1; j <= target.size(); ++j)
    {
        const auto cost = start[j] + end[target.size() - j];
        if (cost < best)
        {
            best = cost;
            split = j;
        }
    }
    return split;
}

template <class A, class B, class Equal>
void append_edit_alignment(std::span<const A> a, std::span<const B> b, Equal &equal, EditAlignment &result,
                           EditAction erase, EditAction insert)
{
    const auto append = [&](EditAction kind, std::size_t count)
    {
        result.steps.insert(result.steps.end(), count, kind);
        if (kind != EditAction::kMatch)
        {
            result.distance += count;
        }
    };
    if (b.empty())
    {
        append(erase, a.size());
        return;
    }
    if (a.size() == 1)
    {
        const auto found = std::ranges::find_if(b, [&](const B &value)
                                                {
                                                    return std::invoke(equal, a.front(), value);
                                                });
        if (found == b.end())
        {
            append(EditAction::kReplace, 1);
            append(insert, b.size() - 1);
        }
        else
        {
            const auto position = static_cast<std::size_t>(found - b.begin());
            append(insert, position);
            append(EditAction::kMatch, 1);
            append(insert, b.size() - 1 - position);
        }
        return;
    }
    const auto middle = a.size() / 2;
    const auto left = a.first(middle), right = a.subspan(middle);
    const auto split = detail::edit_alignment_split(left, right, b, equal);
    detail::append_edit_alignment(left, b.first(split), equal, result, erase, insert);
    detail::append_edit_alignment(right, b.subspan(split), equal, result, erase, insert);
}
}

template <class A, std::size_t NX, class B, std::size_t NY, class Equal = std::equal_to<>>
[[nodiscard]] EditAlignment edit_alignment(std::span<A, NX> source, std::span<B, NY> target, Equal equal = {})
{
    const std::span<const std::remove_const_t<A>> a = source;
    const std::span<const std::remove_const_t<B>> b = target;
    EditAlignment result;
    result.steps.reserve(detail::checked_edit_alignment_size(a.size(), b.size(), result.steps.max_size()));
    if (a.size() >= b.size())
    {
        detail::append_edit_alignment(a, b, equal, result, EditAction::kErase, EditAction::kInsert);
    }
    else
    {
        const auto reverse = [&](const B &right, const A &left)
        {
            return std::invoke(equal, left, right);
        };
        detail::append_edit_alignment(b, a, reverse, result, EditAction::kInsert, EditAction::kErase);
    }
    return result;
}

[[nodiscard]] inline EditAlignment edit_alignment(std::string_view source, std::string_view target)
{
    return edit_alignment(std::span<const char>(source.data(), source.size()),
                          std::span<const char>(target.data(), target.size()));
}

template <class A, class SourceAllocator, class B, class TargetAllocator, class Equal = std::equal_to<>>
    requires(!std::is_same_v<A, bool> && !std::is_same_v<B, bool>)
[[nodiscard]] EditAlignment edit_alignment(const std::vector<A, SourceAllocator> &source,
                                           const std::vector<B, TargetAllocator> &target, Equal equal = {})
{
    // 引数依存の名前探索で利用者側の同名関数が選ばれないようにする。
    return (edit_alignment)(std::span<const A>(source), std::span<const B>(target), std::ref(equal));
}

#endif

#ifndef NEO_EDIT_DISTANCE_EDIT_DISTANCE_DEFINED
#define NEO_EDIT_DISTANCE_EDIT_DISTANCE_DEFINED

inline std::size_t edit_distance(std::string_view a, std::string_view b)
{
    if (a.size() < b.size())
    {
        std::swap(a, b);
    }
    if (b.empty())
    {
        return a.size();
    }
    std::vector<std::size_t> row(b.size() + 1);
    std::iota(row.begin(), row.end(), std::size_t{0});
    for (char c : a)
    {
        auto diagonal = row[0]++;
        for (std::size_t j = 0; j < b.size(); ++j)
        {
            const auto above = row[j + 1];
            row[j + 1] = std::min({above + 1, row[j] + 1, diagonal + (c != b[j])});
            diagonal = above;
        }
    }
    return row.back();
}

inline std::optional<std::size_t> edit_distance_at_most(std::string_view a, std::string_view b, std::size_t limit)
{
    if (a.size() < b.size())
    {
        std::swap(a, b);
    }
    const auto n = a.size(), m = b.size();
    if (n - m > limit)
    {
        return std::nullopt;
    }
    if (limit >= n)
    {
        return edit_distance(a, b);
    }
    const auto unreachable = limit + 1;
    const auto increment = [unreachable](std::size_t value)
    {
        return value < unreachable ? value + 1 : value;
    };
    const auto width = limit >= m / 2 ? m + 1 : 2 * limit + 1;
    std::vector<std::size_t> previous(width), current(width);
    std::iota(previous.begin(), previous.end(), std::size_t{0});
    std::size_t previous_left = 0, previous_right = std::min(m, limit);
    for (std::size_t i = 1; i <= n; ++i)
    {
        const auto left = i > limit ? i - limit : 0;
        const auto right = i >= m || limit >= m - i ? m : i + limit;
        const auto from_previous = [&](std::size_t j)
        {
            return j <= previous_right ? previous[j - previous_left] : unreachable;
        };
        for (std::size_t j = left; j <= right; ++j)
        {
            if (j == 0)
            {
                current[0] = i;
                continue;
            }
            const auto insertion = j == left ? unreachable : increment(current[j - left - 1]);
            const auto deletion = increment(from_previous(j));
            auto replacement = from_previous(j - 1);
            if (a[i - 1] != b[j - 1])
            {
                replacement = increment(replacement);
            }
            current[j - left] = std::min({insertion, deletion, replacement});
        }
        previous.swap(current);
        previous_left = left;
        previous_right = right;
    }
    const auto answer = previous[m - previous_left];
    return answer <= limit ? std::optional{answer} : std::nullopt;
}

#endif

} // namespace edit_distance_internal

using edit_distance_internal::edit_alignment;
using edit_distance_internal::edit_distance;
using edit_distance_internal::edit_distance_at_most;
