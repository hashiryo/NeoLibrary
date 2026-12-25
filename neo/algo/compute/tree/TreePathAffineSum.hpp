#pragma once
// 頂点に値、辺に両方向のアフィン写像を持つ木で、根 r を決めたときの「全頂点の値を、根までのパスに沿って写して足した和」を、
// 値と写像を変えながら求める (static top tree)。
//   TreePathAffineSum<T> tree(values, edges);   // edges は Edge{u, v, toward_u, toward_v} (Affine{mul, add} は x -> mul x + add)
//   tree.set_vertex(v, x)、tree.set_edge(i, f) / tree.set_edge(i, toward_u, toward_v)   // O(log n)
//   tree.sum_from(r)                            // 根 r での和。O(log n)
//   tree.all_prod()                             // 根 0 での和。O(1)
// 構築は O(n log n)。T は可換環の演算 (+、*) を持つ型 (ZMod など)。
// reinsirk の sirkit-cpp-library の Graph/Tree_Path_Affine_Sum.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。Library Checker の point_set_tree_path_composite_sum の 425805 (2026-12-19、214 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は tree_path_affine_sum_internal)、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Graph/Tree_Path_Affine_Sum.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考（静的Top Treeによる木の集約）: https://atcoder.jp/contests/abc351/editorial/9910
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/tree_path_affine_sum.md
//
// API一覧
// TreePathAffineSum: std::vectorを渡して要素型を推論できる。
// TreePathAffineSum<T>(values, edges): 頂点値と辺のアフィン写像を持つ無向木を構築する。
// Affine{mul, add}: x -> mul*x + add。Edge{u, v, toward_u, toward_v}: 両方向の写像を指定する辺。
// size(): 頂点数、O(1)。空の木も扱う。頂点・辺番号は0始まりで、辺番号は入力順。
// set_vertex(v, value): 頂点値を置き換える。set_edge(i, f) / set_edge(i, toward_u, toward_v): 辺の写像を置き換える。
// sum_from(root): 全頂点の値を各パスに沿ってrootへ写した総和。all_prod(): 根0での総和、空なら0。O(1)。
// 構築O(n log(n+1))時間・O(n)領域、更新と任意の根での取得O(log(n+1))時間。Tの演算はO(1)とする。

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace tree_path_affine_sum_internal
{
inline void check_tree_path_affine_capacity(std::size_t n)
{
    // 公開上限を保ち、2n-1個のクラスタ番号と2つの累積和の合計をintに収める。
    if (n > static_cast<std::size_t>(std::numeric_limits<int>::max() / 5))
    {
        throw std::length_error("TreePathAffineSum: too many vertices");
    }
}
}

template<class T>
class TreePathAffineSum
{
public:
    struct Affine
    {
        T mul{1};
        T add{0};
    };

    struct Edge
    {
        int u;
        int v;
        Affine toward_u;
        Affine toward_v;
    };

    TreePathAffineSum(std::span<const T> values, std::span<const Edge> edges)
    {
        const auto n = values.size();
        tree_path_affine_sum_internal::check_tree_path_affine_capacity(n);
#ifndef NDEBUG
        if (edges.size() != n - (n != 0))
        {
            throw std::invalid_argument("TreePathAffineSum: invalid edge count");
        }
#endif
        if (n == 0)
        {
            return;
        }

        // 0以外の葉を順に外す。残った辺番号と相手の頂点番号は
        // XOR から復元できるので、無向の隣接リストを別途作らずに済む。
        struct Vertex
        {
            int degree = 0, incoming = 0, neighbor = 0;
            int count = 1, heavy = -1, first = -1, next = -1, completed = -1;
        };
        std::vector<Vertex> vertices(n);
        for (int id = 0; id < static_cast<int>(edges.size()); ++id)
        {
            const auto &edge = edges[id];
#ifndef NDEBUG
            if (edge.u < 0 || static_cast<std::size_t>(edge.u) >= n || edge.v < 0 ||
                static_cast<std::size_t>(edge.v) >= n || edge.u == edge.v)
            {
                throw std::invalid_argument("TreePathAffineSum: invalid endpoint");
            }
#endif
            auto &u = vertices[edge.u];
            auto &v = vertices[edge.v];
            ++u.degree;
            ++v.degree;
            u.incoming ^= id;
            v.incoming ^= id;
            u.neighbor ^= edge.v;
            v.neighbor ^= edge.u;
        }
        std::vector<int> leaves, heads;
        leaves.reserve(n);
        for (int v = 1; v < static_cast<int>(n); ++v)
        {
            if (vertices[v].degree == 1)
            {
                leaves.push_back(v);
            }
        }
        for (std::size_t i = 0; i < leaves.size(); ++i)
        {
            const int v = leaves[i], p = vertices[v].neighbor;
#ifndef NDEBUG
            // 根のない連結成分では、最後の辺の両端が葉の列に入る。
            if (vertices[v].degree != 1)
            {
                throw std::invalid_argument("TreePathAffineSum: disconnected tree");
            }
#endif
            auto &parent = vertices[p];
            parent.incoming ^= vertices[v].incoming;
            parent.neighbor ^= v;
            if (--parent.degree == 1 && p != 0)
            {
                leaves.push_back(p);
            }
            parent.count += vertices[v].count;
            int light = v;
            if (parent.heavy == -1 || vertices[parent.heavy].count < vertices[v].count)
            {
                std::swap(light, parent.heavy);
            }
            if (light >= 0)
            {
                vertices[light].next = parent.first;
                parent.first = light;
                heads.push_back(light);
            }
        }
#ifndef NDEBUG
        if (leaves.size() != n - 1)
        {
            throw std::invalid_argument("TreePathAffineSum: not a tree");
        }
#endif
        // 軽い子を登録した時点で、その子孫はすべて処理済み。
        // この順に構築すれば、軽い子のパスの集計を親の側で使える。
        heads.push_back(0);
        clusters_.reserve(2 * n);
        vertex_leaf_.resize(n);
        edge_cluster_.resize(edges.size());
        edge_reversed_.resize(edges.size());
        std::vector<Part> complete, points, segments;
        complete.reserve(heads.size());
        std::vector<int> prefix;
        // 軽い辺に下るたびに新しいパスが始まる。最長のパスには
        // 他のパスの先頭を除いた頂点しか使わない。
        points.reserve(heads.size());
        segments.reserve(n - heads.size() + 1);
        prefix.reserve(n + 1);
        Builder builder{*this, values, edges};
        for (const int head : heads)
        {
            segments.clear();
            for (int v = head; v != -1; v = vertices[v].heavy)
            {
                Part segment{.vertex = v};
                if (vertices[v].first >= 0)
                {
                    points.clear();
                    points.push_back(segment);
                    for (int to = vertices[v].first; to != -1; to = vertices[to].next)
                    {
                        points.push_back(complete[vertices[to].completed]);
                    }
                    const int weight = vertices[v].count - vertices[vertices[v].heavy].count;
                    segment = builder.join_weighted(points, prefix, false, weight);
                }
                if (v != 0)
                {
                    const int id = vertices[v].incoming;
                    const auto &edge = edges[id];
                    edge_reversed_[id] = edge.u == v;
                    segment.edge = id;
                }
                segments.push_back(segment);
            }
            vertices[head].completed = static_cast<int>(complete.size());
            complete.push_back(builder.join_weighted(segments, prefix, true, vertices[head].count));
        }
        root_cluster_ = builder.store(complete.back());
    }

    TreePathAffineSum(const TreePathAffineSum &) = default;

    TreePathAffineSum(TreePathAffineSum &&other) noexcept
    {
        swap_storage(other);
    }

    TreePathAffineSum &operator=(TreePathAffineSum other) noexcept
    {
        swap_storage(other);
        return *this;
    }

    [[nodiscard]] int size() const noexcept
    {
        return static_cast<int>(vertex_leaf_.size());
    }

    void set_vertex(int v, const T &value)
    {
#ifndef NDEBUG
        check_vertex(v);
#endif
        const int index = vertex_leaf_[v];
        auto &leaf = clusters_[index];
        leaf.sum[1] = value;
        leaf.sum[0] = apply(leaf.affine[0], value, 1);
        refresh_ancestors<false>(index);
    }

    void set_edge(int id, const Affine &transform)
    {
        set_edge(id, transform, transform);
    }

    void set_edge(int id, const Affine &toward_u, const Affine &toward_v)
    {
#ifndef NDEBUG
        if (id < 0 || static_cast<std::size_t>(id) >= edge_cluster_.size())
        {
            throw std::out_of_range("TreePathAffineSum: edge index");
        }
#endif
        assign_edge(id, toward_u, toward_v);
        refresh_ancestors<true>(edge_cluster_[id]);
    }

    [[nodiscard]] T all_prod() const
    {
        return root_cluster_ == -1 ? T{0} : clusters_[root_cluster_].sum[0];
    }

    [[nodiscard]] T sum_from(int root) const
    {
#ifndef NDEBUG
        check_vertex(root);
#endif
        if (root == 0)
        {
            return all_prod();
        }
        // route[0], route[1] は現在のクラスタの上端、下端から照会先への写像。
        int index = vertex_leaf_[root];
        T answer = clusters_[index].sum[1];
        Affine route[2] = {clusters_[index].affine[1], {}};
        while (clusters_[index].parent != -1)
        {
            const int p = clusters_[index].parent;
            const auto &parent = clusters_[p];
            const auto &other = clusters_[index ^ 1];
            if (!parent.compress)
            {
                answer = answer + apply(route[0], other.sum[0], other.count);
                route[1] = route[0];
                if (parent.incoming)
                {
                    route[0] = compose(route[1], parent.affine[1]);
                }
            }
            else
            {
                const int side = index & 1;
                auto &via = route[side ^ 1];
                answer = answer + apply(via, other.sum[side], other.count);
                via = compose(via, other.affine[side]);
            }
            index = p;
        }
        return answer;
    }

private:
    struct Cluster
    {
        int parent = -1;
        unsigned count : 30 = 0;
        unsigned compress : 1 = false;
        unsigned incoming : 1 = false;
        // sum[0], sum[1] は上端、下端に集めた総和。affine[i] は反対側から端 i への写像。
        Affine affine[2];
        T sum[2] = {T{0}, T{0}};
    };

    static T apply(const Affine &f, const T &sum, int count)
    {
        return f.mul * sum + f.add * static_cast<T>(count);
    }

    static Affine compose(const Affine &outer, const Affine &inner)
    {
        return {outer.mul * inner.mul, outer.mul * inner.add + outer.add};
    }

    void swap_storage(TreePathAffineSum &other) noexcept
    {
        clusters_.swap(other.clusters_);
        vertex_leaf_.swap(other.vertex_leaf_);
        edge_cluster_.swap(other.edge_cluster_);
        edge_reversed_.swap(other.edge_reversed_);
        std::swap(root_cluster_, other.root_cluster_);
    }

#ifndef NDEBUG
    void check_vertex(int v) const
    {
        if (v < 0 || v >= size())
        {
            throw std::out_of_range("TreePathAffineSum: vertex index");
        }
    }
#endif

    void assign_edge(int id, const Affine &toward_u, const Affine &toward_v)
    {
        auto &cluster = clusters_[edge_cluster_[id]];
        const bool reversed = edge_reversed_[id] != 0;
        cluster.affine[0] = reversed ? toward_v : toward_u;
        cluster.affine[1] = reversed ? toward_u : toward_v;
        cluster.sum[0] = apply(cluster.affine[0], cluster.sum[1], cluster.count);
    }

    void pull(int index, int child, bool update_map)
    {
        auto &node = clusters_[index];
        const auto &left = clusters_[child];
        const auto &right = clusters_[child + 1];
        if (!node.compress)
        {
            // 同じ頂点で軽い子を束ねる。束の根だけが親への辺を持つ。
            node.sum[1] = left.sum[0] + right.sum[0];
            node.sum[0] = node.incoming ? apply(node.affine[0], node.sum[1], node.count) : node.sum[1];
            return;
        }
        node.sum[0] = left.sum[0] + apply(left.affine[0], right.sum[0], right.count);
        node.sum[1] = right.sum[1] + apply(right.affine[1], left.sum[1], left.count);
        if (update_map)
        {
            node.affine[0] = compose(left.affine[0], right.affine[0]);
            node.affine[1] = compose(right.affine[1], left.affine[1]);
        }
    }

    template<bool EdgeUpdate>
    void refresh_ancestors(int index)
    {
        // 変更した辺を含むパス内だけ、両端の間の写像も再計算する。
        bool update_map = EdgeUpdate;
        for (int p = clusters_[index].parent; p != -1; p = clusters_[p].parent)
        {
            pull(p, index & ~1, update_map);
            index = p;
            update_map = update_map && clusters_[p].compress;
        }
    }

    // 兄弟を連続した偶数番・奇数番に置くため、結合まで格納を遅らせる。
    struct Part
    {
        int vertex = -1, edge = -1, child = -1;
        unsigned count : 30 = 1;
        unsigned compress : 1 = false;
    };

    struct Builder
    {
        TreePathAffineSum &tree;
        std::span<const T> values;
        std::span<const Edge> edges;

        int store(const Part &part)
        {
            auto &clusters = tree.clusters_;
            int index = static_cast<int>(clusters.size());
            auto &node = clusters.emplace_back();
            node.count = part.count;
            node.compress = part.compress;
            if (part.vertex >= 0)
            {
                tree.vertex_leaf_[part.vertex] = index;
                node.sum[0] = node.sum[1] = values[part.vertex];
            }
            else
            {
                clusters[part.child].parent = clusters[part.child + 1].parent = index;
                tree.pull(index, part.child, true);
            }
            if (part.edge >= 0)
            {
                tree.edge_cluster_[part.edge] = index;
                node.incoming = true;
                const auto &edge = edges[part.edge];
                tree.assign_edge(part.edge, edge.toward_u, edge.toward_v);
            }
            return index;
        }

        Part join(const Part &left, const Part &right, bool compress)
        {
            const int child = store(left);
            store(right);
            const auto weight = static_cast<unsigned>(left.count + right.count);
            return Part{.child = child, .count = weight, .compress = compress};
        }

        Part join_interval(std::span<const Part> parts, std::span<const int> prefix, int first, int last, bool compress)
        {
            if (last - first == 1)
            {
                return parts[first];
            }
            if (last - first == 2)
            {
                return join(parts[first], parts[first + 1], compress);
            }
            // 両側の頂点数の差が最小になる境界を選ぶ。
            int cut;
            if (prefix.empty())
            {
                cut = first + (last - first + 1) / 2;
            }
            else
            {
                const int sum = prefix[first] + prefix[last];
                const auto it = std::lower_bound(prefix.begin() + first + 1, prefix.begin() + last, (sum + 1) / 2);
                cut = static_cast<int>(it - prefix.begin());
                if (cut == last || (cut > first + 1 && prefix[cut - 1] + prefix[cut] > sum))
                {
                    --cut;
                }
            }
            const auto left = join_interval(parts, prefix, first, cut, compress);
            const auto right = join_interval(parts, prefix, cut, last, compress);
            return join(left, right, compress);
        }

        Part join_weighted(std::span<const Part> parts, std::vector<int> &prefix, bool compress, int weight)
        {
            if (parts.size() == 1)
            {
                return parts.front();
            }
            if (parts.size() == 2)
            {
                return join(parts[0], parts[1], compress);
            }
            // 各要素は1頂点以上。すべて1なら累積和を作らず中央で切れる。
            if (static_cast<int>(parts.size()) == weight)
            {
                return join_interval(parts, {}, 0, static_cast<int>(parts.size()), compress);
            }
            prefix.clear();
            prefix.push_back(0);
            for (const auto &part : parts)
            {
                prefix.push_back(prefix.back() + part.count);
            }
            return join_interval(parts, prefix, 0, static_cast<int>(parts.size()), compress);
        }
    };

    std::vector<Cluster> clusters_;
    std::vector<int> vertex_leaf_, edge_cluster_;
    std::vector<unsigned char> edge_reversed_;
    int root_cluster_ = -1;
};

template <class T, class Allocator>
TreePathAffineSum(const std::vector<T, Allocator> &, std::span<const typename TreePathAffineSum<T>::Edge>)
    -> TreePathAffineSum<T>;
