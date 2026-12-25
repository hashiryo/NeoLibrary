#pragma once
// 無向グラフの各辺を含む長さ 4 の単純閉路 (C4) の個数を、辺の入力順に返す (速い版)。
//   count_four_cycles_per_edge(n, edges)   // edges は std::pair<int, int> の並び。答えは std::vector<std::uint64_t>
// 多重辺は別々に数え、自己辺の答えは 0。時間は下の元のコメントのとおり。同じことをする four_cycles_per_edge (four_cycles.hpp)
// と並べて置いている (どちらを残すかは後で決める)。
// reinsirk の sirkit-cpp-library の Graph/Count_Four_Cycles.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。Library Checker の counting_c4 の 422037 (2026-12-06、81 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は count_four_cycles_internal)、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Graph/Count_Four_Cycles.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考: Chiba & Nishizeki, Arboricity and Subgraph Listing Algorithms, https://doi.org/10.1137/0214017
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/count_four_cycles.md
//
// API一覧
// count_four_cycles_per_edge(n,edges): 各入力辺を含む長さ4の単純閉路の個数を入力順に返す。
// 頂点は0..n-1。無向多重辺は別々に数え、自己辺の答えは0。閉路の始点や向きを数え分けない。
// 入力辺数m≤4,000,000、自己辺と並行辺を除いた辺数dとしてO(n+m log(m+1)+d√d)時間・O(n+m)領域。

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace count_four_cycles_internal
{
using FourCycleEndpoints = std::pair<int, int>;

struct FourCycleGroup
{
    FourCycleEndpoints endpoints;
    std::uint64_t multiplicity = 0;
    std::uint64_t answer = 0;
};

inline void CheckFourCycleEdgeCount(std::size_t count)
{
    constexpr std::size_t kMaxEdges = 4'000'000;
    if (count > kMaxEdges)
    {
        // 固定した1辺に対し、残り3辺の組合せの上界をuint64_tに収める。
        throw std::length_error("count_four_cycles_per_edge: too many edges");
    }
}

inline void CountDenseSimpleFourCycles(int n, std::span<FourCycleGroup> groups)
{
    const std::size_t words = (n + 63) / 64;
    std::vector<std::uint64_t> adjacency(n * words);
    std::vector<int> degree(n);
    for (const auto &group : groups)
    {
        const auto [u, v] = group.endpoints;
        adjacency[u * words + v / 64] |= std::uint64_t{1} << (v % 64);
        adjacency[v * words + u / 64] |= std::uint64_t{1} << (u % 64);
        ++degree[u];
        ++degree[v];
    }
    const auto stride = static_cast<std::size_t>(n);
    std::vector<std::uint16_t> common(stride * stride);
    std::vector<std::uint32_t> totals(n);
    for (int u = 0; u < n; ++u)
    {
        totals[u] += degree[u];
        common[u * stride + u] = degree[u];
        for (int v = u + 1; v < n; ++v)
        {
            unsigned count = 0;
            for (std::size_t w = 0; w < words; ++w)
            {
                count += std::popcount(adjacency[u * words + w] & adjacency[v * words + w]);
            }
            common[u * stride + v] = common[v * stride + u] = count;
            totals[u] += count;
            totals[v] += count;
        }
    }

    std::vector<std::uint32_t> sum(n);
    for (auto next = groups.begin(); next != groups.end();)
    {
        const auto u = next->endpoints.first;
        const bool use_complement = degree[u] > n / 2;
        std::fill(sum.begin() + u + 1, sum.end(), 0);
        for (int x = 0; x < n; ++x)
        {
            const bool adjacent = (adjacency[u * words + x / 64] >> (x % 64)) & 1;
            if (adjacent != use_complement)
            {
                const auto *row = common.data() + x * stride;
                for (int v = u + 1; v < n; ++v)
                {
                    sum[v] += row[v];
                }
            }
        }
        do
        {
            const auto v = next->endpoints.second;
            const auto paths = use_complement ? totals[v] - sum[v] : sum[v];
            // x=v の項と、途中で u に戻る歩道を除く。
            next->answer = paths - degree[v] - (degree[u] - 1);
            ++next;
        } while (next != groups.end() && next->endpoints.first == u);
    }
}

inline void CountSparseFourCycles(int n, std::span<FourCycleGroup> groups, std::vector<std::size_t> &offset)
{
    std::partial_sum(offset.begin(), offset.end(), offset.begin());
    struct Arc
    {
        int to;
        std::uint32_t group;
    };
    std::vector<Arc> arcs(offset.back());
    auto next = offset;
    for (std::uint32_t id = 0; id < groups.size(); ++id)
    {
        const auto [u, v] = groups[id].endpoints;
        arcs[next[u]++] = {v, id};
        arcs[next[v]++] = {u, id};
    }
    std::vector<std::uint64_t> keys(n);
    for (int v = 0; v < n; ++v)
    {
        keys[v] = (static_cast<std::uint64_t>(offset[v + 1] - offset[v]) << 32) | static_cast<unsigned>(v);
    }
    std::vector<std::uint64_t> paths(n);
    std::vector<int> touched;
    for (int u = 0; u < n; ++u)
    {
        const auto key = keys[u];
        // 各四角形は(次数, 頂点番号)が最大の頂点uで処理する。
        const auto visit_wedges = [&](auto action)
        {
            for (auto i = offset[u]; i < offset[u + 1]; ++i)
            {
                const auto [middle, first] = arcs[i];
                if (keys[middle] >= key)
                {
                    continue;
                }
                for (auto j = offset[middle]; j < offset[middle + 1]; ++j)
                {
                    const auto [opposite, second] = arcs[j];
                    if (keys[opposite] < key)
                    {
                        action(opposite, groups[first], groups[second]);
                    }
                }
            }
        };
        bool has_alternatives = false;
        visit_wedges([&](int v, const FourCycleGroup &first, const FourCycleGroup &second)
                     {
                         if (paths[v] == 0)
                         {
                             touched.push_back(v);
                         }
                         else
                         {
                             has_alternatives = true;
                         }
                         paths[v] += first.multiplicity * second.multiplicity;
                     });
        if (has_alternatives)
        {
            visit_wedges([&](int v, FourCycleGroup &first, FourCycleGroup &second)
                         {
                             const auto alternatives = paths[v] - first.multiplicity * second.multiplicity;
                             first.answer += second.multiplicity * alternatives;
                             second.answer += first.multiplicity * alternatives;
                         });
        }
        for (const int v : touched)
        {
            paths[v] = 0;
        }
        touched.clear();
    }
}
}

inline std::vector<std::uint64_t> count_four_cycles_per_edge(int n, std::span<const std::pair<int, int>> edges)
{
#ifndef NDEBUG
    if (n < 0)
    {
        throw std::invalid_argument("count_four_cycles_per_edge: negative vertex count");
    }
#endif
    count_four_cycles_internal::CheckFourCycleEdgeCount(edges.size());
    using Endpoints = count_four_cycles_internal::FourCycleEndpoints;
    std::vector<std::pair<Endpoints, std::uint32_t>> sorted;
    sorted.reserve(edges.size());
    const auto edge_count = static_cast<std::uint32_t>(edges.size());
    for (std::uint32_t i = 0; i < edge_count; ++i)
    {
        auto [u, v] = edges[i];
#ifndef NDEBUG
        if (u < 0 || u >= n || v < 0 || v >= n)
        {
            throw std::out_of_range("count_four_cycles_per_edge: invalid endpoint");
        }
#endif
        if (u != v)
        {
            sorted.emplace_back(std::minmax(u, v), i);
        }
    }
    std::sort(sorted.begin(), sorted.end());
    std::vector<count_four_cycles_internal::FourCycleGroup> groups;
    std::vector<std::uint32_t> assignment(edge_count, edge_count);
    std::vector<std::size_t> offset(static_cast<std::size_t>(n) + 1);
    int active = 0;
    bool simple = true;
    for (const auto &[endpoints, id] : sorted)
    {
        if (groups.empty() || groups.back().endpoints != endpoints)
        {
            groups.push_back({endpoints});
            active += offset[endpoints.first + 1]++ == 0;
            active += offset[endpoints.second + 1]++ == 0;
        }
        else
        {
            simple = false;
        }
        ++groups.back().multiplicity;
        assignment[id] = static_cast<std::uint32_t>(groups.size() - 1);
    }
    // 密な場合に限って共通近傍表を使い、領域を O(m) に抑える。
    if (simple && active >= 32 && active <= 2048 && groups.size() * 8 >= static_cast<std::size_t>(active) * active)
    {
        if (active != n)
        {
            // 番号の大小を保って詰めるので、辺の整列順も変わらない。
            int rank = 0;
            for (int v = 0; v < n; ++v)
            {
                const bool incident = offset[v + 1] != 0;
                offset[v] = rank;
                rank += incident;
            }
            for (auto &group : groups)
            {
                auto &[u, v] = group.endpoints;
                u = static_cast<int>(offset[u]);
                v = static_cast<int>(offset[v]);
            }
        }
        count_four_cycles_internal::CountDenseSimpleFourCycles(active, groups);
    }
    else
    {
        count_four_cycles_internal::CountSparseFourCycles(n, groups, offset);
    }
    std::vector<std::uint64_t> answer(edges.size());
    for (std::size_t i = 0; i < edges.size(); ++i)
    {
        if (assignment[i] != edge_count)
        {
            answer[i] = groups[assignment[i]].answer;
        }
    }
    return answer;
}
