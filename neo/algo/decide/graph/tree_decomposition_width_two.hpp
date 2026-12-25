#pragma once
// 無向グラフの幅 2 以下の木分解を求める。木幅が 3 以上なら std::nullopt (速い版)。
//   tree_decomposition_width_two(n, edges)   // 答えは WidthTwoTreeDecomposition{bags, tree_edges, width}
// 多重辺と自己辺を許し、連結でなくても袋は 1 本の木にまとめる。O(n + m)。同じことをする tree_decomposition_width2.hpp と
// 並べて置いている (どちらを残すかは後で決める)。
// reinsirk の sirkit-cpp-library の Graph/Tree_Decomposition_Width_Two.cpp (CC0-1.0、
// https://github.com/reinsirk/sirkit-cpp-library) の写し。Library Checker の tree_decomposition_width_2 の 425827
// (2026-12-19、93 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は tree_decomposition_width_two_internal)、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Submission: https://judge.yosupo.jp/submission/424946

// Library: Graph/Tree_Decomposition_Width_Two.cpp
// SPDX-License-Identifier: CC0-1.0
// 木分解の定義: https://webspace.science.uu.nl/~bodla101/dyntw2.pdf
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/tree_decomposition_width_two.md
//
// API一覧
// tree_decomposition_width_two(n, edges): 0始まりの無向グラフを幅2以下で木分解する。木幅3以上ならnullopt。
// WidthTwoTreeDecomposition: bagsは袋の列、tree_edgesは袋番号（0始まり）による木の辺、widthは得られた分解の幅。
// WidthTwoBag: verticesの先頭size個（1～3個）が袋の頂点。空グラフでは袋も木の辺も空でwidthは0。
// 多重辺と自己辺を許す。非連結でも袋は1本の木にまとめる。O(n+m)時間・O(n+m)領域。

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

struct WidthTwoBag
{
    std::array<int, 3> vertices{};
    int size = 0;
};

struct WidthTwoTreeDecomposition
{
    std::vector<WidthTwoBag> bags;
    std::vector<std::pair<int, int>> tree_edges;
    int width = 0;
};

namespace tree_decomposition_width_two_internal
{
template <class Index>
class WidthTwoGraph
{
    static constexpr Index kNoArc = std::numeric_limits<Index>::max();
    struct Arc
    {
        Index next;
        int to;
    };

    // 消去できるのは異なる隣接点が2個以下のとき。3個あれば消去できないことが分かる。
    // それ以外の候補は、空きができたときにだけ確認する。
    struct Node
    {
        std::array<int, 3> local{-1, -1, -1};
        int degree = 0; // min(3, 現在の単純次数)。消去後は袋番号のビット反転。
        Index head = kNoArc;

        bool contains(int v) const
        {
            return (local[0] == v) | (local[1] == v) | (local[2] == v);
        }
    };
    std::vector<Node> nodes_;
    std::vector<Arc> arcs_;

    void defer(Node &node, int v)
    {
        arcs_.push_back({node.head, v});
        node.head = static_cast<Index>(arcs_.size() - 1);
    }

    // v を取り除き、必要なら補辺の相手を追加して、配列に異なる隣接点を3個まで保つ。
    void replace(int u, int v, int successor, std::vector<int> &ready)
    {
        auto &node = nodes_[u];
        auto &a = node.local;
        const int index = a[0] == v ? 0 : (a[1] == v ? 1 : 2);
        const bool link = successor >= 0 && !node.contains(successor);
        if (a[index] != v)
        {
            // v は保留中。3個の異なる隣接点はそのままなので、補辺も保留できる。
            if (link)
            {
                defer(node, successor);
            }
            return;
        }
        if (link)
        {
            a[index] = successor;
            return;
        }
        // 補辺で空きを埋められない場合だけ保留中のリストから1個探す。
        while (node.head != kNoArc)
        {
            const auto [next, to] = arcs_[node.head];
            node.head = next;
            if (nodes_[to].degree >= 0 && !node.contains(to))
            {
                a[index] = to;
                return;
            }
        }
        a[index] = a[--node.degree];
        a[node.degree] = -1;
        if (node.degree == 2)
        {
            ready.push_back(u);
        }
    }

public:
    WidthTwoGraph(int n, std::size_t m) : nodes_(n)
    {
        arcs_.reserve(std::min(m, static_cast<std::size_t>(n)));
    }

    int degree(int v) const
    {
        return nodes_[v].degree;
    }

    int position(int v) const
    {
        return ~nodes_[v].degree;
    }

    // 入力時にのみ呼ぶ。既存辺と重複しないと確定したときだけ true を返す。
    bool add(int u, int v)
    {
        auto &a = nodes_[u];
        auto &b = nodes_[v];
        if (a.contains(v) || (a.degree == 3 && b.contains(u)))
        {
            return false;
        }
        const auto link = [&](Node &node, int to)
        {
            if (node.degree < 3)
            {
                node.local[node.degree++] = to;
            }
            else
            {
                // 新しい相手を配列に入れ、直後の多重辺を定数回の比較で取り除く。
                defer(node, node.local[2]);
                node.local = {to, node.local[0], node.local[1]};
            }
        };
        const bool certainly_new = a.degree < 3 || b.degree < 3;
        link(a, v);
        link(b, u);
        return certainly_new;
    }

    WidthTwoBag pop(int v, int index, std::vector<int> &ready)
    {
        auto &node = nodes_[v];
        const int a = node.local[0], b = node.local[1];
        const int size = node.degree + 1;
        // 隣接点の更新より先に負数で消去を記録する。復元時には袋番号を取り出せる。
        node.degree = ~index;
        if (a >= 0)
        {
            replace(a, v, b, ready);
        }
        if (b >= 0)
        {
            replace(b, v, a, ready);
            return {{v, b, a}, size};
        }
        return {{v, a, 0}, size};
    }
};

template <class Index>
std::optional<WidthTwoTreeDecomposition> eliminate_width_two(int n, std::span<const std::pair<int, int>> edges)
{
    WidthTwoGraph<Index> graph(n, edges.size());
    // 幅2の消去順で後続の隣接点は高々2個、末尾の2頂点では1個、0個になる。
    const auto max_edges = n < 2 ? 0 : 2 * static_cast<std::size_t>(n) - 3;
    std::size_t lower_bound = 0;
    for (const auto &[u, v] : edges)
    {
        // 少なくとも片側に空きがあるときだけ単純辺数の下界を増やす。
        if (u != v && graph.add(u, v) && ++lower_bound > max_edges)
        {
            return std::nullopt;
        }
    }

    WidthTwoTreeDecomposition result;
    result.bags.reserve(n);
    std::vector<int> ready;
    ready.reserve(n);
    for (int v = 0; v < n; ++v)
    {
        const int degree = graph.degree(v);
        if (degree == 0)
        {
            result.bags.push_back({{v, 0, 0}, 1});
        }
        else if (degree <= 2)
        {
            ready.push_back(v);
        }
    }

    for (std::size_t i = 0; i < ready.size(); ++i)
    {
        const int v = ready[i];
        const auto bag = graph.pop(v, static_cast<int>(result.bags.size()), ready);
        result.bags.push_back(bag);
        result.width = std::max(result.width, bag.size - 1);
    }
    if (result.bags.size() != static_cast<std::size_t>(n))
    {
        return std::nullopt;
    }

    if (n > 0)
    {
        result.tree_edges.reserve(n - 1);
    }
    for (int i = 0; i < n - 1; ++i)
    {
        const auto &bag = result.bags[i];
        int parent = n - 1;
        // 残りの頂点を最初に消す袋に結ぶ。成分内で最後の袋は木全体の根に結ぶ。
        for (int j = 1; j < bag.size; ++j)
        {
            parent = std::min(parent, graph.position(bag.vertices[j]));
        }
        result.tree_edges.emplace_back(i, parent);
    }
    return result;
}

template <class Compact>
std::optional<WidthTwoTreeDecomposition> select_width_two_index(int n, std::span<const std::pair<int, int>> edges)
{
    // 入力辺ごとに2方向。補辺を作るたび単純辺が1本以上減るので、補辺も入力辺数以下。
    if (edges.size() <= std::numeric_limits<Compact>::max() / 4)
    {
        return eliminate_width_two<Compact>(n, edges);
    }
    return eliminate_width_two<std::size_t>(n, edges);
}
} // namespace tree_decomposition_width_two_internal

inline std::optional<WidthTwoTreeDecomposition> tree_decomposition_width_two(
    int n, std::span<const std::pair<int, int>> edges)
{
#ifndef NDEBUG
    if (n < 0)
    {
        throw std::length_error("tree_decomposition_width_two: negative vertex count");
    }
    for (const auto &[u, v] : edges)
    {
        if (u < 0 || u >= n || v < 0 || v >= n)
        {
            throw std::out_of_range("tree_decomposition_width_two: edge endpoint out of range");
        }
    }
#endif
    return tree_decomposition_width_two_internal::select_width_two_index<std::uint32_t>(n, edges);
}
