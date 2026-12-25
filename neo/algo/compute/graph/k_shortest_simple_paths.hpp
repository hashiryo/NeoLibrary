#pragma once
// k 番目までの s-t 単純路 (Yen の方法)。
// 重みの非負な無向または有向のグラフで、s から t への単純路を長さの小さい順に k 本まで返す。
//   k_shortest_simple_paths(n, edges, source, target, k, undirected = false)
//     -> std::vector<SimpleWeightedPath>{distance, vertices, edges}
//   edges は ShortestPathEdge{from, to, weight} の列で、端点は 0 始まり、重みは非負の uint64_t。
//   distance は重みの和、vertices は頂点の列、edges は入力の順の辺の番号の列。
//   同じ長さでも辺の番号の列が異なる単純路は別に数える。同じ長さどうしの順は決めない。
//   始点と終点が同じなら長さ 0 の路だけ返す。重みの和が uint64_t を超える路は除く。
//   自己辺と多重辺があってよい。最悪 O(k n (n + m log(m + 1) + n log(k + 1) + k)) 時間、O(n + m + k n) 領域。
// reinsirk の sirkit-cpp-library の Graph/K_Shortest_Simple_Paths.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) の写し。
// yukicoder 1069 の提出が使う。
// 変えた所: 名前空間 sirkit を k_shortest_simple_paths_internal に改名し、外には下の名前を using で出す。
// 二重読み込みの防ぎのマクロは NEO_YEN_ を頭に付け直し、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Submission: https://yukicoder.me/submissions/1203203
// Library: Graph/K_Shortest_Simple_Paths.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考（Yen 法）: https://doi.org/10.1287/mnsc.17.11.712
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/k_shortest_simple_paths.md
//
// API一覧
// k_shortest_simple_paths(n,edges,source,target,k,undirected=false): 単純路を長さの小さい順に最大 k 本返す。
//   ShortestPathEdge{from,to,weight} は0始まりの端点と非負の uint64_t 重み。自己辺・多重辺可。
//   SimpleWeightedPath{distance,vertices,edges} は距離、頂点列、入力順の辺 ID 列。
//   同じ長さでも辺 ID 列の異なる単純路は別に数える。同距離での順は未規定。
//   始点と終点が同じなら長さ0の路だけ。距離が uint64_t を超える路は除外する。
//   最悪 O(kn(n+m log(m+1)+n log(k+1)+k)) 時間、O(n+m+kn) 領域。

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <limits>
#include <optional>
#include <queue>
#include <set>
#include <span>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace k_shortest_simple_paths_internal {
#ifndef NEO_YEN_SHORTEST_PATH_DISTANCE_DEFINED
#define NEO_YEN_SHORTEST_PATH_DISTANCE_DEFINED

struct ShortestPathEdge
{
    int from;
    int to;
    std::uint64_t weight;
};

namespace detail
{
using ShortestPathAdjacency = std::vector<std::vector<std::pair<std::uint64_t, int>>>;

inline std::vector<std::optional<std::uint64_t>> shortest_path_edge_distances(const ShortestPathAdjacency &graph, int source)
{
    using State = std::pair<std::uint64_t, int>;
    std::priority_queue<State, std::vector<State>, std::greater<State>> pending;
    std::vector<std::optional<std::uint64_t>> distance(graph.size());
    distance[source] = 0;
    pending.emplace(0, source);
    while (!pending.empty())
    {
        const auto [prefix, vertex] = pending.top();
        pending.pop();
        if (prefix != distance[vertex].value())
        {
            continue;
        }
        for (const auto &[weight, next] : graph[vertex])
        {
            if (weight > std::numeric_limits<std::uint64_t>::max() - prefix)
            {
                continue;
            }
            const std::uint64_t candidate = prefix + weight;
            if (!distance[next] || candidate < distance[next].value())
            {
                distance[next] = candidate;
                pending.emplace(candidate, next);
            }
        }
    }
    return distance;
}
} // namespace detail

#endif

#ifndef NEO_YEN_K_SHORTEST_SIMPLE_PATHS_DEFINED
#define NEO_YEN_K_SHORTEST_SIMPLE_PATHS_DEFINED

struct SimpleWeightedPath
{
    std::uint64_t distance;
    std::vector<int> vertices;
    std::vector<std::size_t> edges;
};

inline std::vector<SimpleWeightedPath> k_shortest_simple_paths(
    int n, std::span<const ShortestPathEdge> edges, int source, int target,
    std::size_t k, bool undirected = false)
{
#ifndef NDEBUG
    if (source < 0 || source >= n || target < 0 || target >= n)
    {
        throw std::out_of_range("k_shortest_simple_paths: invalid terminal");
    }
#endif
    if (k == 0)
    {
        return {};
    }
    struct Arc
    {
        int to;
        std::size_t id;
    };
    std::vector<std::vector<Arc>> graph(n);
    for (std::size_t id = 0; id < edges.size(); ++id)
    {
        const auto [from, to, weight] = edges[id];
#ifndef NDEBUG
        if (from < 0 || from >= n || to < 0 || to >= n)
        {
            throw std::out_of_range("k_shortest_simple_paths: invalid endpoint");
        }
#endif
        graph[from].push_back({to, id});
        if (undirected && from != to)
        {
            graph[to].push_back({from, id});
        }
    }

    std::vector<unsigned char> blocked_vertices(n), blocked_edges(edges.size());
    std::vector<std::optional<std::uint64_t>> distances(n);
    std::vector<int> previous_vertex(n);
    std::vector<std::size_t> previous_edge(n);
    using Entry = std::pair<std::uint64_t, int>;
    std::vector<Entry> pending;
    const std::greater<Entry> farther;
    auto shortest = [&](int start, std::uint64_t prefix) -> std::optional<SimpleWeightedPath>
    {
        std::ranges::fill(distances, std::nullopt);
        pending.clear();
        distances[start] = prefix;
        pending.emplace_back(prefix, start);
        while (!pending.empty())
        {
            std::pop_heap(pending.begin(), pending.end(), farther);
            const auto [distance, u] = pending.back();
            pending.pop_back();
            if (distance != *distances[u])
            {
                continue;
            }
            if (u == target)
            {
                SimpleWeightedPath result{distance, {target}, {}};
                for (int v = target; v != start;)
                {
                    result.edges.push_back(previous_edge[v]);
                    v = previous_vertex[v];
                    result.vertices.push_back(v);
                }
                std::ranges::reverse(result.vertices);
                std::ranges::reverse(result.edges);
                return result;
            }
            for (const auto &[v, id] : graph[u])
            {
                const auto weight = edges[id].weight;
                if (blocked_vertices[v] || blocked_edges[id] || weight > std::numeric_limits<std::uint64_t>::max() - distance)
                {
                    continue;
                }
                const auto next = distance + weight;
                if (!distances[v] || next < *distances[v])
                {
                    distances[v] = next;
                    previous_vertex[v] = u;
                    previous_edge[v] = id;
                    pending.emplace_back(next, v);
                    std::push_heap(pending.begin(), pending.end(), farther);
                }
            }
        }
        return std::nullopt;
    };

    struct Shorter
    {
        bool operator()(const SimpleWeightedPath &a, const SimpleWeightedPath &b) const
        {
            return std::tie(a.distance, a.edges) < std::tie(b.distance, b.edges);
        }
    };
    std::vector<SimpleWeightedPath> result;
    std::set<SimpleWeightedPath, Shorter> candidates;
    auto first = shortest(source, 0);
    if (!first)
    {
        return result;
    }
    result.push_back(std::move(*first));
    std::vector<std::size_t> common;
    while (result.size() < k)
    {
        const auto &base = result.back();
        common.clear();
        for (const auto &path : result)
        {
            const auto prefix = std::mismatch(base.edges.begin(), base.edges.end(), path.edges.begin(), path.edges.end());
            common.push_back(static_cast<std::size_t>(prefix.first - base.edges.begin()));
        }

        std::ranges::fill(blocked_vertices, 0);
        std::uint64_t prefix = 0;
        for (std::size_t i = 0; i < base.edges.size(); ++i)
        {
            // 同じ接頭辞から、採用済みのどの路とも異なる辺に進む。
            for (std::size_t j = 0; j < result.size(); ++j)
            {
                if (i <= common[j])
                {
                    blocked_edges[result[j].edges[i]] = 1;
                }
            }
            if (auto suffix = shortest(base.vertices[i], prefix))
            {
                suffix->vertices.insert(suffix->vertices.begin(), base.vertices.begin(), base.vertices.begin() + i);
                suffix->edges.insert(suffix->edges.begin(), base.edges.begin(), base.edges.begin() + i);
                candidates.insert(std::move(*suffix));
                if (candidates.size() > k - result.size())
                {
                    // 残り本数より下位の候補は最終結果に必要ない。
                    candidates.erase(std::prev(candidates.end()));
                }
            }
            for (std::size_t j = 0; j < result.size(); ++j)
            {
                if (i <= common[j])
                {
                    blocked_edges[result[j].edges[i]] = 0;
                }
            }
            blocked_vertices[base.vertices[i]] = 1;
            prefix += edges[base.edges[i]].weight;
        }
        if (candidates.empty())
        {
            break;
        }
        result.push_back(std::move(candidates.extract(candidates.begin()).value()));
    }
    return result;
}

#endif

} // namespace k_shortest_simple_paths_internal

using k_shortest_simple_paths_internal::k_shortest_simple_paths;
using k_shortest_simple_paths_internal::ShortestPathEdge;
using k_shortest_simple_paths_internal::SimpleWeightedPath;
