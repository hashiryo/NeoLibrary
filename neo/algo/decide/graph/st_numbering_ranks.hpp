#pragma once
// 無向グラフの st 番号付け (各辺を番号の小さい頂点から大きい頂点へ向けると、どの頂点も s から t への道に載る番号付け) を O(n + m) で求める。
//   st_numbering_ranks(n, s, t, edges)   // edges は std::pair<int, int> の並び。答えは std::optional<std::vector<int>> (rank[v] が順位、s は 0、t は n-1)
// 番号付けが無ければ std::nullopt。多重辺は可、自己辺は無視する。s と t は隣り合っていなくてよい。反復の DFS と連結リストで書いている。
// 同じことをする st_numbering (st_numbering.hpp、引数は (n, edges, s, t)) と並べて置いている (どちらを残すかは後で決める)。
// reinsirk の sirkit-cpp-library の Graph/ST_Numbering.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) の写し。
// Library Checker の st_numbering の 419932 (2026-11-27、42 ms) が使う。
// 変えた所: 元の関数名 st_numbering が NeoLibrary の st_numbering と同じなので、名前空間 sirkit を st_numbering_ranks_internal に改名し、
// 外には st_numbering_ranks という名前で出す。二重読み込みの防ぎのマクロは NEO_ST_NUMBERING_RANKS_ を頭に付け直し、入力の検査は
// NDEBUG のときに省く。中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Graph/ST_Numbering.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考（Tarjanの符号挿入法）: https://doi.org/10.3233/FI-1986-9105
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/st_numbering.md
//
// API一覧
// st_numbering(n,source,sink,edges): 無向グラフのST番号付けを返す。存在しなければstd::nullopt。
// rank[v]が頂点vの0始まりの順位。sourceは0、sinkはn-1。各辺を小さい順位から大きい順位へ向けると
// 各頂点がsourceからsinkへ向かうパスに載る。sourceとsinkは非隣接でも可。
// 頂点番号は[0,n)。多重辺可、自己辺は無視する。空グラフ・同一端点には番号付けなし。
// 反復DFSと連結リストでO(n+m)時間・領域。

#include <algorithm>
#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace st_numbering_ranks_internal {
#ifndef NEO_ST_NUMBERING_RANKS_ST_NUMBERING_DEFINED
#define NEO_ST_NUMBERING_RANKS_ST_NUMBERING_DEFINED

namespace detail
{
struct StNumberingAdjacency
{
    std::vector<std::size_t> offsets;
    std::vector<int> neighbors;
};

inline StNumberingAdjacency make_st_numbering_graph(int n, std::span<const std::pair<int, int>> edges)
{
    StNumberingAdjacency graph{std::vector<std::size_t>(static_cast<std::size_t>(n) + 1), {}};
    for (const auto &[u, v] : edges)
    {
#ifndef NDEBUG
        if (u < 0 || u >= n || v < 0 || v >= n)
        {
            throw std::out_of_range("st_numbering: edge endpoint out of range");
        }
#endif
        if (u != v)
        {
            ++graph.offsets[u + 1];
            ++graph.offsets[v + 1];
        }
    }
    for (int v = 0; v < n; ++v)
    {
        graph.offsets[v + 1] += graph.offsets[v];
    }
    graph.neighbors.resize(graph.offsets.back());
    auto cursor = graph.offsets;
    for (const auto &[u, v] : edges)
    {
        if (u != v)
        {
            graph.neighbors[cursor[u]++] = v;
            graph.neighbors[cursor[v]++] = u;
        }
    }
    return graph;
}

inline std::vector<int> restore_st_ranks(
    const std::vector<int> &preorder, const std::vector<int> &parent, const std::vector<int> &low)
{
    const auto n = preorder.size();
    const int source = preorder[0], sink = preorder[1];
    std::vector<int> link_before(n, -1), link_after(n, -1);
    std::vector<unsigned char> positive(n);
    link_before[sink] = source;
    link_after[source] = sink;
    for (std::size_t i = 2; i < n; ++i)
    {
        const int v = preorder[i], p = parent[v];
        const bool insert_after = positive[preorder[low[v]]] != 0;
        const int before = insert_after ? p : link_before[p];
        const int after = insert_after ? link_after[p] : p;
        link_after[before] = v;
        link_before[after] = v;
        link_before[v] = before;
        link_after[v] = after;
        positive[p] = !insert_after;
    }

    std::vector<int> ranks(n);
    int rank = 0;
    for (int v = source; v >= 0; v = link_after[v])
    {
        ranks[v] = rank++;
    }
    return ranks;
}
} // namespace detail

inline std::optional<std::vector<int>> st_numbering(
    int n, int source, int sink, std::span<const std::pair<int, int>> edges)
{
    if (n < 0)
    {
        throw std::length_error("st_numbering: negative vertex count");
    }
    if (n == 0)
    {
        return std::nullopt;
    }
#ifndef NDEBUG
    if (source < 0 || source >= n || sink < 0 || sink >= n)
    {
        throw std::out_of_range("st_numbering: source or sink out of range");
    }
#endif
    if (source == sink || edges.empty())
    {
        return std::nullopt;
    }
    const auto graph = detail::make_st_numbering_graph(n, edges);
    if (graph.offsets[source] == graph.offsets[source + 1])
    {
        return std::nullopt;
    }

    struct Frame
    {
        int vertex;
        std::size_t next;
    };
    std::vector<Frame> pending;
    std::vector<int> parent(n), number(n, -1), low(n), preorder;
    preorder.reserve(n);
    const auto enter = [&](int v, int p)
    {
        parent[v] = p;
        number[v] = low[v] = static_cast<int>(preorder.size());
        preorder.push_back(v);
        pending.push_back({v, graph.offsets[v]});
    };

    // 仮のsource-sink辺を最初に通ったとみなし、source以外をsinkから探索する。
    number[source] = 0;
    preorder.push_back(source);
    enter(sink, source);
    while (!pending.empty())
    {
        auto &frame = pending.back();
        const int v = frame.vertex;
        if (frame.next != graph.offsets[v + 1])
        {
            const int to = graph.neighbors[frame.next++];
            if (number[to] < 0)
            {
                enter(to, v);
            }
            else
            {
                // 親への辺が混ざっても、下の「親より厳密に小さい」条件には影響しない。
                low[v] = std::min(low[v], number[to]);
            }
            continue;
        }

        pending.pop_back();
        if (v != sink)
        {
            const int p = parent[v];
            if (low[v] >= number[p])
            {
                return std::nullopt;
            }
            low[p] = std::min(low[p], low[v]);
        }
    }
    if (preorder.size() != static_cast<std::size_t>(n))
    {
        return std::nullopt;
    }
    return detail::restore_st_ranks(preorder, parent, low);
}

#endif
} // namespace st_numbering_ranks_internal

inline std::optional<std::vector<int>> st_numbering_ranks(int n, int source, int sink, std::span<const std::pair<int, int>> edges) {
 return st_numbering_ranks_internal::st_numbering(n, source, sink, edges);
}
