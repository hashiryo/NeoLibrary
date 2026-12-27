#pragma once
// 整数の頂点からなる多角形の内部と境界の格子点の数を、Pick の定理で求める。
//   LatticePolygonPoints lattice_polygon_points(std::span<const std::pair<int64_t, int64_t>> vertices);
// 頂点は境界順 (時計回り・反時計回り、閉路の先頭の再掲も可) で渡す。要素は、2 つの整数に分けられれば vector<Point<long long>> などでもよい。
// 返り値の interior (内部)、boundary (境界)、total() (合計)。
// 最大の座標差が 2^32 - 1 を超えるときと、interior と boundary の和が uint64_t を超えるときは std::overflow_error。空、点、一直線上の入力にも対応する。
// 頂点数 n、最大の座標差 w として O(n log(w + 2)) 時間、O(1) 追加領域。整数だけで正確に計算する。
// reinsirk の sirkit-cpp-library の Geometry/Lattice_Polygon.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) の写し。
// 競プロ典型 90 問の 041 の提出が使う。凸包は NeoLibrary の Convex (base/core/geo/Convex.hpp) で作り、この関数に渡す。
// 変えた所: 名前空間 sirkit と detail を外し (内部は lattice_polygon_internal)。同梱の geo の型と convex_hull は、
// NeoLibrary に同じ役割の Point と Convex があるので写していない。中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Geometry/Lattice_Polygon.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/lattice_polygon.md
//
// API一覧
// lattice_polygon_points(vertices): 整数頂点の単純多角形について、内部と境界の格子点を数える。
// 頂点はpair<int64_t,int64_t>の境界順。時計回り・反時計回り、閉路先頭の再掲も可。
// 各軸の最大座標差は2^32-1以下。超過時はoverflow_error。空、点、一直線上の入力にも対応。
// LatticePolygonPoints{interior,boundary}。点や線分のinteriorは0。total()は合計、uint64_t超過でoverflow_error。
// 頂点数n、最大座標差wとしてO(n log(w+2))時間、O(1)追加領域。整数のみで正確に計算する。

#include <algorithm>
#include <concepts>
#include <cstdint>
#include <limits>
#include <numeric>
#include <ranges>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace lattice_polygon_internal
{
using LatticePolygonVertex = std::pair<std::int64_t, std::int64_t>;

inline std::uint64_t lattice_polygon_checked_add(std::uint64_t a, std::uint64_t b)
{
    if (b > std::numeric_limits<std::uint64_t>::max() - a)
    {
        throw std::overflow_error("lattice_polygon_points: count out of range");
    }
    return a + b;
}

inline std::int64_t lattice_polygon_center(std::int64_t first, std::int64_t last)
{
    const auto width = static_cast<std::uint64_t>(last) - static_cast<std::uint64_t>(first);
    if (width > std::numeric_limits<std::uint32_t>::max())
    {
        throw std::overflow_error("lattice_polygon_points: coordinate span out of range");
    }
    // 中心を切り上げ、座標差をint32_tの範囲におさめる。
    return first + static_cast<std::int64_t>((width + 1) / 2);
}

inline std::uint64_t lattice_polygon_difference(std::int64_t a, std::int64_t b) noexcept
{
    if (a < b)
    {
        std::swap(a, b);
    }
    return static_cast<std::uint64_t>(a) - static_cast<std::uint64_t>(b);
}

struct LatticePolygonDoubleArea
{
    // 128ビット2の補数を2語に分ける。各交差積はint64_tに収まる。
    std::uint64_t high = 0;
    std::uint64_t low = 0;

    void append(std::int64_t area) noexcept
    {
        const auto before = low;
        low += static_cast<std::uint64_t>(area);
        high += static_cast<std::uint64_t>(area < 0 ? -1 : 0) + (low < before);
    }

    void make_absolute() noexcept
    {
        if ((high >> 63) != 0)
        {
            high = ~high + (low == 0);
            low = std::uint64_t{0} - low;
        }
    }

    [[nodiscard]] std::uint64_t count_interior(std::uint64_t boundary) const
    {
        auto adjusted = *this;
        adjusted.append(2);
        if (adjusted.high == 0 && adjusted.low < boundary)
        {
            throw std::invalid_argument("lattice_polygon_points: inconsistent boundary");
        }
        adjusted.high -= adjusted.low < boundary;
        adjusted.low -= boundary;
        if (adjusted.high > 1)
        {
            throw std::overflow_error("lattice_polygon_points: count out of range");
        }
        return (adjusted.high << 63) | (adjusted.low >> 1);
    }
};
}

struct LatticePolygonPoints
{
    std::uint64_t interior;
    std::uint64_t boundary;

    [[nodiscard]] std::uint64_t total() const
    {
        return lattice_polygon_internal::lattice_polygon_checked_add(interior, boundary);
    }
};

[[nodiscard]] inline LatticePolygonPoints lattice_polygon_points(
    std::span<const std::pair<std::int64_t, std::int64_t>> vertices)
{
    using Vertex = lattice_polygon_internal::LatticePolygonVertex;
    if (vertices.empty())
    {
        return {0, 0};
    }
    const auto [left, right] = std::ranges::minmax_element(vertices, {}, &Vertex::first);
    const auto [bottom, top] = std::ranges::minmax_element(vertices, {}, &Vertex::second);
    const auto center_x = lattice_polygon_internal::lattice_polygon_center(left->first, right->first);
    const auto center_y = lattice_polygon_internal::lattice_polygon_center(bottom->second, top->second);
    const auto centered = [&](const Vertex &p)
    {
        return Vertex{p.first - center_x, p.second - center_y};
    };
    const auto segment_gcd = [](const Vertex &a, const Vertex &b)
    {
        return std::gcd(lattice_polygon_internal::lattice_polygon_difference(a.first, b.first),
                        lattice_polygon_internal::lattice_polygon_difference(a.second, b.second));
    };
    lattice_polygon_internal::LatticePolygonDoubleArea area;
    std::uint64_t boundary = 0;
    auto previous = centered(vertices.back());
    for (const auto &point : vertices)
    {
        const auto current = centered(point);
        area.append(previous.first * current.second - previous.second * current.first);
        boundary = lattice_polygon_internal::lattice_polygon_checked_add(boundary, segment_gcd(previous, current));
        previous = current;
    }
    if (area.high == 0 && area.low == 0)
    {
        const auto [first, last] = std::ranges::minmax_element(vertices);
        return {0, segment_gcd(*first, *last) + 1};
    }
    area.make_absolute();
    return {area.count_interior(boundary), boundary};
}

// 要素を構造化束縛で 2 つの整数に分けられる列 (vector<Point<long long>>、vector<pair<int, int>> など)。
template <std::ranges::input_range Vertices>
    requires(!std::convertible_to<const Vertices &, std::span<const std::pair<std::int64_t, std::int64_t>>>)
[[nodiscard]] LatticePolygonPoints lattice_polygon_points(const Vertices &vertices)
{
    std::vector<std::pair<std::int64_t, std::int64_t>> converted;
    for (const auto &[x, y] : vertices)
    {
        static_assert(std::is_integral_v<std::remove_cvref_t<decltype(x)>> && std::is_integral_v<std::remove_cvref_t<decltype(y)>>);
        converted.emplace_back(x, y);
    }
    return lattice_polygon_points(std::span<const std::pair<std::int64_t, std::int64_t>>(converted));
}
