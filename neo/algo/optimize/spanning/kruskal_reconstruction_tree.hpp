#pragma once
// 無向グラフの辺を重みの順に併合した履歴を木にする (Kruskal の再構成木)。2 頂点が初めて同じ成分に入る重みや、しきい値での成分を引ける。
//   KruskalReconstructionTree tree(n, edges[, order]);   // edges は SpanningTreeEdge{from, to, weight} (0 始まりの頂点) の列
//   tree.merge_node(u, v)、tree.merge_weight(u, v)        // 2 頂点が初めて同じ成分に入る節と重み。同じ頂点なら節はその頂点、重みは std::nullopt。O(1)
//   tree.component_at(v, weight)                         // 指定の重みまで辺を加えたときの成分の節。O(log^2 (n + 1))
//   tree.node(i)、tree.size()、tree.node_count()          // 節 (parent, left, right, vertex_count, weight)、元の頂点数、併合の節を含む全節の数
// order は KruskalOrder::increasing (軽い辺から。既定) か KruskalOrder::decreasing (重い辺から) で、同じ重みの辺は入力の順に処理する。
// 葉は 0..n-1、併合ごとに n から新しい番号を取る。根の親と葉の子は -1、葉の weight は std::nullopt。非連結のグラフでもよい。
// reinsirk の sirkit-cpp-library の Graph/Kruskal_Reconstruction_Tree.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) の写し。
// 同梱されていた LCA と UnionFind は公開の LCA (と Tree) と UnionFind に替えた。最小全域森 minimum_spanning_forest は写しのまま残す
// (mst_sensitivity.hpp と同じマクロで共有する)。AtCoder ABC394 G の提出が使う。
// 変えた所: 名前空間 sirkit を spanning_tree_internal に改名し、外には下の名前を using で出す。二重読み込みの防ぎのマクロは NEO_SPANNING_ を頭に付け直し、
// 入力の検査は NDEBUG のときに省く。中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Graph/Kruskal_Reconstruction_Tree.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/kruskal_reconstruction_tree.md
//
// API一覧
// KruskalReconstructionTree(n, edges, order=KruskalOrder::increasing): 無向グラフの併合履歴を森にする。
//   decreasingは重い辺から処理。等重みは入力順。葉は0..n-1、併合ごとに新しい番号を取る。
//   構築はO(n log(n+1)+m log(m+1))時間・領域以下。
// size()/node_count(): 元の頂点数/併合ノードを含む全ノード数。O(1)。
// node(i): Node{parent,left,right,vertex_count,weight}の参照。根の親と葉の子は-1。葉のweightはnullopt。
// merge_node(u,v): 初めて同じ成分に入るノード。v==uならu、非連結なら-1。O(1)。
// merge_weight(u,v): そのときの辺重み。繋がらないか同じ頂点ならnullopt。O(1)。
// component_at(v,weight): 指定の重みまで辺を加えたときの成分を表すノード。O(log^2(n+1))。

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>
#include "neo/base/ds/set/UnionFind.hpp"
#include "neo/base/ds/tree/LCA.hpp"
#include "neo/base/ds/tree/Tree.hpp"

namespace spanning_tree_internal {

#ifndef NEO_SPANNING_MINIMUM_SPANNING_TREE_DEFINED
#define NEO_SPANNING_MINIMUM_SPANNING_TREE_DEFINED

struct SpanningTreeEdge
{
    int from;
    int to;
    std::int64_t weight;
};

namespace detail
{
inline void SortSpanningEdgeWeights(std::vector<std::uint64_t> &keys, int id_bits, int weight_bits)
{
    constexpr unsigned kDigitBits = 8;
    constexpr std::size_t kBuckets = 1U << kDigitBits;
    constexpr auto kDigitMask = kBuckets - 1;
    std::vector<std::uint64_t> temporary(keys.size());
    // 並べ替えでも各桁の度数は不変。4桁ずつ一度の走査で数える。
    for (int offset = 0; offset < weight_bits; offset += 32)
    {
        const int shift = offset + id_bits;
        std::array<std::array<std::size_t, kBuckets>, 4> counts{};
        const int digits = std::min(4, (weight_bits - offset + 7) / 8);
        for (auto key : keys)
        {
            const auto w = key >> shift;
            ++counts[0][w & kDigitMask];
            if (digits >= 2) ++counts[1][(w >> 8) & kDigitMask];
            if (digits >= 3) ++counts[2][(w >> 16) & kDigitMask];
            if (digits >= 4) ++counts[3][(w >> 24) & kDigitMask];
        }
        for (int digit = 0; digit < digits; ++digit)
        {
            auto &count = counts[digit];
            if (count[0] == keys.size()) continue;
            std::size_t seen = 0;
            for (auto &bucket : count)
            {
                const auto frequency = bucket;
                bucket = seen;
                seen += frequency;
            }
            for (auto key : keys)
            {
                temporary[count[(key >> (shift + digit * 8)) & kDigitMask]++] = key;
            }
            keys.swap(temporary);
        }
    }
}

inline void SortWideSpanningEdgeWeights(std::span<const SpanningTreeEdge> edges, std::uint64_t minimum,
                                        std::vector<std::uint64_t> &order)
{
    struct Key
    {
        std::uint64_t weight;
        std::size_t id;
    };

    constexpr int kDigitBits = 8;
    constexpr std::size_t kBuckets = 1U << kDigitBits;
    constexpr auto kDigitMask = kBuckets - 1;
    std::vector<Key> keys;
    keys.reserve(edges.size());
    std::uint64_t varying = 0;
    for (std::size_t id = 0; id < edges.size(); ++id)
    {
        const auto weight = static_cast<std::uint64_t>(edges[id].weight) - minimum;
        keys.push_back({weight, id});
        // The minimum becomes zero, so the OR marks all nonconstant digits.
        varying |= weight;
    }
    std::vector<Key> temporary(keys.size());
    while (varying != 0)
    {
        const int shift = std::countr_zero(varying) / kDigitBits * kDigitBits;
        varying &= ~(std::uint64_t{kDigitMask} << shift);
        std::array<std::size_t, kBuckets> count{};
        for (const auto &key : keys)
        {
            ++count[(key.weight >> shift) & kDigitMask];
        }
        std::size_t seen = 0;
        for (auto &bucket : count)
        {
            const auto frequency = bucket;
            bucket = seen;
            seen += frequency;
        }
        for (const auto &key : keys)
        {
            temporary[count[(key.weight >> shift) & kDigitMask]++] = key;
        }
        keys.swap(temporary);
    }
    for (std::size_t i = 0; i < keys.size(); ++i)
    {
        order[i] = keys[i].id;
    }
}
} // namespace detail

inline std::vector<std::size_t> minimum_spanning_forest(int n, std::span<const SpanningTreeEdge> edges)
{
#ifndef NDEBUG
    if (n < 0)
    {
        throw std::invalid_argument("minimum_spanning_forest: negative vertex count");
    }
#endif
    if (edges.empty())
    {
        return {};
    }

    constexpr std::size_t kRadixThreshold = 1024;
    const bool try_radix = edges.size() >= kRadixThreshold;
    auto minimum = edges.front().weight, maximum = minimum;
#ifdef NDEBUG
    if (try_radix)
#endif
    {
        for (const auto &[from, to, weight] : edges)
        {
#ifndef NDEBUG
            if (from < 0 || from >= n || to < 0 || to >= n)
            {
                throw std::out_of_range("minimum_spanning_forest: edge endpoint");
            }
#endif
            minimum = std::min(minimum, weight);
            maximum = std::max(maximum, weight);
        }
    }

    std::vector<std::size_t> result;
    if (n < 2)
    {
        return result;
    }
    std::vector<std::uint64_t> order(edges.size());
    auto id_mask = std::numeric_limits<std::uint64_t>::max();
    const auto unsigned_min = static_cast<std::uint64_t>(minimum);
    const auto weight_range = static_cast<std::uint64_t>(maximum) - unsigned_min;
    const int id_bits = std::bit_width(edges.size() - 1);
    const int weight_bits = std::bit_width(weight_range);
    const auto lighter = [](const auto &a, const auto &b) { return a.weight < b.weight; };
    if (try_radix && (weight_range == 0 || std::is_sorted(edges.begin(), edges.end(), lighter)))
    {
        std::iota(order.begin(), order.end(), std::uint64_t{0});
    }
    else if (try_radix && std::adjacent_find(edges.begin(), edges.end(),
                                             [](const auto &a, const auto &b)
                                             { return a.weight <= b.weight; }) == edges.end())
    {
        // 同じ重みの辺まで反転すると入力順が崩れるため、狭義降順だけを扱う。
        std::iota(order.rbegin(), order.rend(), std::uint64_t{0});
    }
    else if (try_radix && weight_bits <= 8)
    {
        // 1桁なら辺から直接数え、作業用のキー配列を省ける。
        std::array<std::size_t, 256> count{};
        for (const auto &edge : edges) ++count[static_cast<std::uint64_t>(edge.weight) - unsigned_min];
        std::partial_sum(count.begin(), count.end(), count.begin());
        for (std::size_t i = edges.size(); i-- > 0;)
        {
            const auto weight = static_cast<std::uint64_t>(edges[i].weight) - unsigned_min;
            order[--count[weight]] = i;
        }
    }
    else if (try_radix && weight_bits <= 64 - id_bits)
    {
        // 下位ビットに辺番号を載せ、上位の重みだけを安定に並べる。
        id_mask = (std::uint64_t{1} << id_bits) - 1;
        for (std::size_t i = 0; i < order.size(); ++i)
        {
            order[i] = ((static_cast<std::uint64_t>(edges[i].weight) - unsigned_min) << id_bits) | i;
        }
        detail::SortSpanningEdgeWeights(order, id_bits, weight_bits);
    }
    else if (try_radix)
    {
        detail::SortWideSpanningEdgeWeights(edges, unsigned_min, order);
    }
    else
    {
        std::iota(order.begin(), order.end(), std::uint64_t{0});
        std::sort(order.begin(), order.end(), [&](auto a, auto b)
                  {
                      const auto left = edges[static_cast<std::size_t>(a)].weight;
                      const auto right = edges[static_cast<std::size_t>(b)].weight;
                      return left == right ? a < b : left < right;
                  });
    }

    std::vector<int> components(n, -1);
    const auto root = [&components](int vertex)
    {
        while (components[vertex] >= 0)
        {
            const int parent = components[vertex];
            if (components[parent] < 0)
            {
                return parent;
            }
            vertex = components[vertex] = components[parent];
        }
        return vertex;
    };
    const auto limit = static_cast<std::size_t>(n - 1);
    result.reserve(std::min(limit, edges.size()));
    const auto scan = [&]<bool Prefetch>()
    {
        for (std::size_t i = 0; i < order.size(); ++i)
        {
            const auto key = order[i];
#if defined(__GNUC__) || defined(__clang__)
            // 重みが広く分布するときだけ、離れた位置の辺を先読みする。
            if constexpr (Prefetch)
            {
                if (i + 24 < order.size()) __builtin_prefetch(&edges[order[i + 24] & id_mask], 0, 1);
            }
#endif
            const auto id = static_cast<std::size_t>(key & id_mask);
            const auto &edge = edges[id];
            int a = root(edge.from), b = root(edge.to);
            if (a == b)
            {
                continue;
            }
            if (components[a] > components[b])
            {
                std::swap(a, b);
            }
            components[a] += components[b];
            components[b] = a;
            result.push_back(id);
            if (result.size() == limit)
            {
                break;
            }
        }
    };
    if (try_radix && weight_bits > 8) scan.template operator()<true>();
    else scan.template operator()<false>();
    return result;
}

#endif

#ifndef NEO_SPANNING_KRUSKAL_RECONSTRUCTION_TREE_DEFINED
#define NEO_SPANNING_KRUSKAL_RECONSTRUCTION_TREE_DEFINED

enum class KruskalOrder
{
    increasing,
    decreasing,
};

namespace detail
{
inline int kruskal_reconstruction_vertices(int n)
{
    if (n < 0 || n > std::numeric_limits<int>::max() / 2)
    {
        throw std::length_error("KruskalReconstructionTree: invalid vertex count");
    }
    return n;
}
} // namespace detail

class KruskalReconstructionTree
{
public:
    struct Node
    {
        int parent = -1;
        int left = -1;
        int right = -1;
        int vertex_count = 1;
        std::optional<std::int64_t> weight;
    };

    KruskalReconstructionTree(int n, std::span<const SpanningTreeEdge> edges,
                              KruskalOrder order = KruskalOrder::increasing)
        : n_(detail::kruskal_reconstruction_vertices(n)), order_(order), nodes_(n)
    {
        std::vector<SpanningTreeEdge> inverted;
        std::span<const SpanningTreeEdge> ordered = edges;
        if (order == KruskalOrder::decreasing)
        {
            inverted.assign(edges.begin(), edges.end());
            for (auto &edge : inverted)
            {
                edge.weight = ~edge.weight;
            }
            ordered = inverted;
        }
        const auto forest = minimum_spanning_forest(n, ordered);

        ::UnionFind sets(n);
        std::vector<int> representative(n);
        std::iota(representative.begin(), representative.end(), 0);
        nodes_.reserve(n + forest.size());
        for (const auto id : forest)
        {
            const auto &[u, v, weight] = edges[id];
            const int a = sets.find(u);
            const int b = sets.find(v);
            const int left = representative[a];
            const int right = representative[b];
            const int node = node_count();
            nodes_[left].parent = nodes_[right].parent = node;
            nodes_.push_back({-1, left, right, nodes_[left].vertex_count + nodes_[right].vertex_count, weight});
            sets.unite(a, b);
            representative[sets.find(a)] = node;
        }

        // The virtual root lets the public LCA use the top of every merge tree.
        const int virtual_root = node_count();
        std::vector<int> parent(virtual_root + 1);
        for (int v = 0; v < virtual_root; ++v)
        {
            parent[v] = nodes_[v].parent == -1 ? virtual_root : nodes_[v].parent;
        }
        parent[virtual_root] = -1;
        tree_ = ::Tree(parent);
        ancestor_ = std::make_shared<const ::LCA>(tree_);
    }

    [[nodiscard]] int size() const noexcept
    {
        return n_;
    }

    [[nodiscard]] int node_count() const noexcept
    {
        return static_cast<int>(nodes_.size());
    }

    [[nodiscard]] const Node &node(int index) const
    {
        check_index(index, node_count());
        return nodes_[index];
    }

    [[nodiscard]] int merge_node(int u, int v) const
    {
        check_index(u, n_);
        check_index(v, n_);
        const int at = (*ancestor_)(u, v);
        return at == node_count() ? -1 : at;
    }

    [[nodiscard]] std::optional<std::int64_t> merge_weight(int u, int v) const
    {
        const int at = merge_node(u, v);
        return at == -1 ? std::nullopt : nodes_[at].weight;
    }

    [[nodiscard]] int component_at(int v, std::int64_t threshold) const
    {
        check_index(v, n_);
        int first = 0;
        int last = tree_.depth(v);
        while (last - first > 1)
        {
            const int middle = first + (last - first) / 2;
            const int candidate = tree_.la(v, middle);
            const auto weight = nodes_[candidate].weight.value();
            const bool allowed = order_ == KruskalOrder::increasing ? weight <= threshold : weight >= threshold;
            if (allowed)
            {
                first = middle;
            }
            else
            {
                last = middle;
            }
        }
        return tree_.la(v, first);
    }

private:
    static void check_index(int index, int limit)
    {
#ifndef NDEBUG
        if (index < 0 || index >= limit)
        {
            throw std::out_of_range("KruskalReconstructionTree: invalid node");
        }
#else
        static_cast<void>(index);
        static_cast<void>(limit);
#endif
    }

    int n_;
    KruskalOrder order_;
    std::vector<Node> nodes_;
    ::Tree tree_;
    std::shared_ptr<const ::LCA> ancestor_;
};

#endif

} // namespace spanning_tree_internal

using spanning_tree_internal::KruskalOrder;
using spanning_tree_internal::KruskalReconstructionTree;
using spanning_tree_internal::SpanningTreeEdge;
