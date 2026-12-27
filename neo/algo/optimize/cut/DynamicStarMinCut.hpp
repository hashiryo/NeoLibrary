#pragma once
// 無向グラフに頂点 n を足し、各頂点 v と重み star[v] の辺で結んだグラフ (星を足したグラフ) の全域最小カットを、星の辺の重みを
// 変えながら求める。
//   DynamicStarMinCut cut(n, edges, star);    // edges は DynamicStarCutEdge{u, v, weight} の列、star は長さ n (空なら全部 0)
//   cut.set_star_weight(v, w)                 // 辺 (v, n) の重みを w にし、全域最小カットの重みを返す。O(log n)
//   cut.minimum_cut()、cut.star_weight(v)、cut.size()   // 今の全域最小カット、辺 (v, n) の重み、元の頂点数。O(1)
// 構築の時間と、平行辺や自己辺の扱いは、下の元のコメントのとおり。
// reinsirk の sirkit-cpp-library の Graph/Dynamic_Star_Min_Cut.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。Library Checker の global_minimum_cut_of_dynamic_star_augmented_graph の 425815 (2026-12-19、43 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は dynamic_star_min_cut_internal)、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Graph/Dynamic_Star_Min_Cut.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考（極点集合）: https://doi.org/10.1007/978-3-540-77120-3_4
// 参考（スターの辺を更新する最小カット）: https://doi.org/10.1093/ietisy/e90-d.2.428
// 参考（最小次数順の再利用と木の平衡化）: https://judge.yosupo.jp/submission/419482
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/dynamic_star_min_cut.md
//
// API一覧
// DynamicStarMinCut(n,edges,star={}): 無向グラフに頂点nを加え、各頂点vと重みstar[v]の辺で結ぶ。
// DynamicStarCutEdge{u,v,weight}: 元の無向辺。平行辺は合算し、自己辺を無視する。starが空なら全部0。
// n>=1、元の辺（自己辺を除く）とスターの重み合計はstd::uint64_tに収まること。
// set_star_weight(v,weight): スターの辺(v,n)を更新し、全域最小カットの重みを返す。O(log(n+1))。
// minimum_cut()/star_weight(v)/size(): 最小カットの重み/スターの辺重み/元の頂点数。各O(1)。
// 自己辺と重み0を除き平行辺をまとめた辺数をr、k=min(n,2r)、D=max(2,r/max(1,k))とする。
// 構築はO(m+n log(n+1)+kr(1+log_D(k+1)))時間。森ならO(m+n log(n+1))時間。
// 一時領域O(n+m)、保持領域O(n)。
// コピーはO(n)で重みを独立に保持する。ムーブ構築はO(1)。

#include <algorithm>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

struct DynamicStarCutEdge
{
    int u;
    int v;
    std::uint64_t weight;
};

namespace dynamic_star_min_cut_internal
{
inline int star_cut_vertex_count(int n)
{
    if (n <= 0 || n > std::numeric_limits<int>::max() / 2)
    {
        throw std::length_error("DynamicStarMinCut: vertex count");
    }
    return n;
}

inline std::uint64_t star_cut_checked_add(std::uint64_t sum, std::uint64_t weight)
{
    if (weight > std::numeric_limits<std::uint64_t>::max() - sum)
    {
        throw std::overflow_error("DynamicStarMinCut: total edge weight out of range");
    }
    return sum + weight;
}

class StarCutDegreeHeap
{
public:
    StarCutDegreeHeap(int n, std::size_t edges) : position_(n, -1), key_(n)
    {
        // D分ヒープ。親の位置をシフトで求められるよう、分岐数を2の累乗に丸める。
        const auto active = std::min<std::size_t>(n, 2 * edges);
        vertices_.reserve(active);
        const auto ratio = edges / std::max<std::size_t>(active, 1);
        shift_ = static_cast<int>(std::bit_width(std::max<std::size_t>(ratio, 2)) - 1);
    }

    [[nodiscard]] bool contains(int v) const noexcept
    {
        return position_[v] >= 0;
    }

    void insert(int v, std::uint64_t weight)
    {
        position_[v] = static_cast<int>(vertices_.size());
        vertices_.push_back(v);
        key_[v] = weight;
        subtract_weight(v, 0);
    }

    [[nodiscard]] bool empty() const noexcept
    {
        return vertices_.empty();
    }

    int remove_minimum()
    {
        const int removed = vertices_.front();
        position_[removed] = -1;
        vertices_.front() = vertices_.back();
        vertices_.pop_back();
        if (!vertices_.empty())
        {
            sift_down(0);
        }
        return removed;
    }

    void subtract_weight(int vertex, std::uint64_t weight)
    {
        const int position = position_[vertex];
        key_[vertex] -= weight;
        auto i = static_cast<std::size_t>(position);
        while (i != 0)
        {
            const auto parent = (i - 1) >> shift_;
            if (key_[vertices_[parent]] <= key_[vertex])
            {
                break;
            }
            place(i, vertices_[parent]);
            i = parent;
        }
        place(i, vertex);
    }

    [[nodiscard]] std::uint64_t minimum_degree() const noexcept
    {
        return key_[vertices_.front()];
    }

private:
    void place(std::size_t i, int vertex) noexcept
    {
        vertices_[i] = vertex;
        position_[vertex] = static_cast<int>(i);
    }

    void sift_down(std::size_t i)
    {
        const int vertex = vertices_[i];
        const auto arity = std::uint64_t{1} << shift_;
        for (auto start = arity * i + 1; start < vertices_.size(); start = arity * i + 1)
        {
            auto child = static_cast<std::size_t>(start);
            const auto end = std::min<std::uint64_t>(start + arity, vertices_.size());
            for (auto j = child + 1; j < end; ++j)
            {
                if (key_[vertices_[j]] < key_[vertices_[child]])
                {
                    child = j;
                }
            }
            if (key_[vertex] <= key_[vertices_[child]])
            {
                break;
            }
            place(i, vertices_[child]);
            i = child;
        }
        place(i, vertex);
    }

    int shift_;
    std::vector<int> vertices_, position_;
    std::vector<std::uint64_t> key_;
};

struct StarCutTreeNode
{
    int left = -1;
    int right = -1;
    std::uint64_t boundary = 0;
};

// order_ は消去順、removed_[v] は v を消したときの次数。
// 縮約のたびに全頂点を並べ直さず、順序が変わり得る末尾だけを作り直す。
class StarCutOrder
{
public:
    StarCutOrder(int n, const std::vector<DynamicStarCutEdge> &links,
                 const std::vector<std::vector<std::size_t>> &adjacency)
        : links_(links), adjacency_(adjacency), rank_(n), pending_(n), removed_(n), prefix_(n + 1),
          heap_(n, links.size())
    {
    }

    void insert(int v, std::uint64_t degree)
    {
        rank_[v] = static_cast<int>(order_.size());
        order_.push_back(v);
        heap_.insert(v, degree);
    }

    [[nodiscard]] bool empty() const noexcept
    {
        return order_.empty();
    }

    std::pair<int, int> last_pair()
    {
        const int end = static_cast<int>(order_.size()) - 1;
        std::copy(order_.begin() + start_, order_.end(), pending_.begin() + start_);
        int head = start_;
        for (int i = start_; i <= end; ++i)
        {
            while (rank_[pending_[head]] < start_)
            {
                ++head;
            }
            // 旧順の先頭と、先に消した頂点の影響を受けた頂点の最小値だけを比べる。
            const int next = pending_[head];
            int v = next;
            if (!heap_.empty() && (heap_.contains(next) || heap_.minimum_degree() < removed_[next]))
            {
                const auto degree = heap_.minimum_degree();
                v = heap_.remove_minimum();
                removed_[v] = degree;
            }
            if (v != next)
            {
                activate_neighbors(v);
            }
            // 平行辺があっても、次数の初期化を終えてから各辺を1度ずつ引く。
            rank_[v] = -1;
            order_[i] = v;
            prefix_[i + 1] = std::max(prefix_[i], removed_[v]);
            if (!heap_.empty())
            {
                for (const auto id : adjacency_[v])
                {
                    const auto &[a, b, w] = links_[id];
                    // v に接続する辺の反対側。縮約済みの自己辺なら v 自身になる。
                    const int u = a ^ b ^ v;
                    if (heap_.contains(u))
                    {
                        heap_.subtract_weight(u, w);
                    }
                }
            }
        }
        for (int i = start_; i <= end; ++i)
        {
            rank_[order_[i]] = i;
        }
        return {order_[end - 1], order_[end]};
    }

    void replace_pair(int a, bool closed)
    {
        const int end = static_cast<int>(order_.size()) - 1;
        order_.pop_back();
        order_.back() = a;
        rank_[a] = end - 1;
        if (closed)
        {
            order_.pop_back();
            start_ = static_cast<int>(order_.size());
            return;
        }
        // 縮約後の次数を末尾から復元し、旧順が初めて崩れる位置を求める。
        std::uint64_t sum = 0;
        start_ = end - 1;
        std::uint64_t first_key = 0;
        for (int i = end - 2; i >= 0 && sum < prefix_[i + 1]; --i)
        {
            for (const auto id : adjacency_[order_[i]])
            {
                const auto &[x, y, w] = links_[id];
                if ((x ^ y ^ order_[i]) == a)
                {
                    sum += w;
                }
            }
            if (sum < removed_[order_[i]])
            {
                start_ = i;
                first_key = sum;
            }
        }
        if (start_ == end - 1)
        {
            removed_[a] = 0;
            prefix_[start_ + 1] = prefix_[start_];
            ++start_;
        }
        else
        {
            heap_.insert(a, first_key);
        }
    }

private:
    void activate_neighbors(int v)
    {
        for (const auto id : adjacency_[v])
        {
            const auto &[a, b, w] = links_[id];
            const int u = a ^ b ^ v;
            if (u != v && !heap_.contains(u) && rank_[u] >= start_)
            {
                std::uint64_t weight = 0;
                for (const auto j : adjacency_[u])
                {
                    const auto &[x, y, z] = links_[j];
                    if (x != y && rank_[x ^ y ^ u] >= start_)
                    {
                        weight += z;
                    }
                }
                heap_.insert(u, weight);
            }
        }
    }

    const std::vector<DynamicStarCutEdge> &links_;
    const std::vector<std::vector<std::size_t>> &adjacency_;
    std::vector<int> order_, rank_, pending_;
    std::vector<std::uint64_t> removed_, prefix_;
    StarCutDegreeHeap heap_;
    int start_ = 0;
};

inline std::vector<StarCutTreeNode> make_star_cut_tree(int n, std::span<const DynamicStarCutEdge> edges)
{
    std::vector<StarCutTreeNode> tree(n);
    tree.reserve(2 * n - 1);
    std::vector<int> label(n);
    std::iota(label.begin(), label.end(), 0);
    std::vector<DynamicStarCutEdge> links;
    {
        // 小さい方の端点で分け、同じ行にある平行辺を1回の走査でまとめる。
        std::vector<std::vector<std::pair<int, std::uint64_t>>> rows(n);
        for (auto [u, v, w] : edges)
        {
            if (u != v && w != 0)
            {
                tree[u].boundary += w;
                tree[v].boundary += w;
                rows[std::min(u, v)].emplace_back(std::max(u, v), w);
            }
        }
        std::vector<std::size_t> last(n);
        for (int u = 0; u < n; ++u)
        {
            const auto start = links.size();
            for (const auto &[v, w] : rows[u])
            {
                if (last[v] <= start)
                {
                    links.push_back({u, v, w});
                    last[v] = links.size();
                }
                else
                {
                    links[last[v] - 1].weight += w;
                }
            }
        }
    }
    const auto merge = [&](int a, int b, std::uint64_t common)
    {
        const auto x = label[a], y = label[b];
        const auto boundary = (tree[x].boundary - common) + (tree[y].boundary - common);
        label[a] = static_cast<int>(tree.size());
        tree.push_back({x, y, boundary});
    };
    if (links.size() <= static_cast<std::size_t>(2 * n))
    {
        std::sort(links.begin(), links.end(), [](const auto &a, const auto &b) { return a.weight > b.weight; });
    }
    if (links.size() < static_cast<std::size_t>(n))
    {
        // 森なら重い辺から順に縮約できる。閉路を見つけたら縮約を取り消す。
        std::vector<int> owner(n, -1);
        const auto find = [&](int v)
        {
            while (owner[v] >= 0)
            {
                v = owner[v];
            }
            return v;
        };
        bool forest = true;
        for (const auto &[u, v, w] : links)
        {
            int a = find(u), b = find(v);
            if (a == b)
            {
                forest = false;
                break;
            }
            if (owner[b] < owner[a])
            {
                std::swap(a, b);
            }
            owner[a] += owner[b];
            owner[b] = a;
            tree.push_back({label[a], label[b], w});
            label[a] = static_cast<int>(tree.size() - 1);
        }
        if (forest)
        {
            for (std::size_t i = n; i < tree.size(); ++i)
            {
                auto &[a, b, w] = tree[i];
                w = (tree[a].boundary - w) + (tree[b].boundary - w);
            }
            const int root = find(0);
            for (int i = 0; i < n; ++i)
            {
                if (owner[i] < 0 && root != i)
                {
                    merge(root, i, 0);
                }
            }
            return tree;
        }
        tree.resize(n);
        std::iota(label.begin(), label.end(), 0);
    }

    std::vector<std::vector<std::size_t>> adjacency(n);
    for (std::size_t i = 0; i < links.size(); ++i)
    {
        adjacency[links[i].u].push_back(i);
        adjacency[links[i].v].push_back(i);
    }
    std::vector<std::size_t> stale(n);
    const auto contract = [&](int a, int b)
    {
        if (adjacency[a].size() < adjacency[b].size())
        {
            std::swap(a, b);
        }
        std::uint64_t common = 0;
        for (const auto id : adjacency[b])
        {
            auto &[x, y, w] = links[id];
            if (x == y)
            {
                continue;
            }
            (x == b ? x : y) = a;
            if (x == y)
            {
                ++stale[a];
                common += w;
            }
            else
            {
                adjacency[a].push_back(id);
            }
        }
        // 大きな次数を持つ頂点への縮約が続いても、毎回すべての辺を詰め直さない。
        if (2 * stale[a] >= adjacency[a].size())
        {
            std::erase_if(adjacency[a], [&](auto id) { return links[id].u == links[id].v; });
            stale[a] = 0;
        }
        merge(a, b, common);
        label[b] = -1;
        std::vector<std::size_t>().swap(adjacency[b]);
        return a;
    };
    // 両端で残りの重みの和以上なら、極点集合を失わずにすぐ縮約できる。
    for (const auto &[x, y, w] : links)
    {
        if (x != y && w >= std::max(tree[label[x]].boundary, tree[label[y]].boundary) - w)
        {
            contract(x, y);
        }
    }
    StarCutOrder order(n, links, adjacency);
    int complete = -1;
    const auto finish = [&](int a)
    {
        if (complete != -1)
        {
            merge(a, complete, 0);
        }
        complete = a;
    };
    for (int v = 0; v < n; ++v)
    {
        if (label[v] == -1)
        {
            continue;
        }
        if (tree[label[v]].boundary == 0)
        {
            finish(v);
            continue;
        }
        order.insert(v, tree[label[v]].boundary);
    }
    // 正の辺が残っている間は、その両端が消去順に残る。
    while (!order.empty())
    {
        const auto [u, v] = order.last_pair();
        const int a = contract(u, v);
        const bool closed = tree[label[a]].boundary == 0;
        if (closed)
        {
            finish(a);
        }
        order.replace_pair(a, closed);
    }
    return tree;
}
}

class DynamicStarMinCut
{
public:
    DynamicStarMinCut(int n, std::span<const DynamicStarCutEdge> edges,
                      std::span<const std::uint64_t> star = {})
        : star_(dynamic_star_min_cut_internal::star_cut_vertex_count(n))
    {
#ifndef NDEBUG
        if (!star.empty() && star.size() != star_.size())
        {
            throw std::invalid_argument("DynamicStarMinCut: star weight count");
        }
#endif
        for (const auto &[u, v, weight] : edges)
        {
#ifndef NDEBUG
            if (u < 0 || u >= n || v < 0 || v >= n)
            {
                throw std::out_of_range("DynamicStarMinCut: edge endpoint");
            }
#endif
            if (u != v)
            {
                base_total_ = dynamic_star_min_cut_internal::star_cut_checked_add(base_total_, weight);
            }
        }
        if (!star.empty())
        {
            std::copy(star.begin(), star.end(), star_.begin());
        }
        for (const auto weight : star_)
        {
            star_total_ = dynamic_star_min_cut_internal::star_cut_checked_add(star_total_, weight);
        }
        static_cast<void>(dynamic_star_min_cut_internal::star_cut_checked_add(base_total_, star_total_));
        build_paths(dynamic_star_min_cut_internal::make_star_cut_tree(n, edges));
    }

    // 星の重みの列は、整数の列なら型を問わない (vector<int>、vector<long long> など。値は 0 以上)。
    template <std::ranges::input_range Star>
        requires(std::integral<std::ranges::range_value_t<Star>> && !std::convertible_to<const Star &, std::span<const std::uint64_t>>)
    DynamicStarMinCut(int n, std::span<const DynamicStarCutEdge> edges, const Star &star)
        : DynamicStarMinCut(n, edges, std::span<const std::uint64_t>(std::vector<std::uint64_t>(std::ranges::begin(star), std::ranges::end(star))))
    {
    }

    DynamicStarMinCut(const DynamicStarMinCut &) = default;
    DynamicStarMinCut(DynamicStarMinCut &&) noexcept = default;

    DynamicStarMinCut &operator=(DynamicStarMinCut other) noexcept
    {
        star_.swap(other.star_);
        segment_.swap(other.segment_);
        boundary_.swap(other.boundary_);
        std::swap(base_total_, other.base_total_);
        std::swap(star_total_, other.star_total_);
        return *this;
    }

    [[nodiscard]] std::size_t size() const noexcept
    {
        return star_.size();
    }

    [[nodiscard]] std::uint64_t star_weight(int v) const
    {
        check_vertex(v);
        return star_[v];
    }

    [[nodiscard]] std::uint64_t minimum_cut() const noexcept
    {
        if (segment_.empty())
        {
            return boundary_.empty() ? 0 : std::min(star_total_, boundary_[1]);
        }
        return std::min(segment_.back().path, segment_.back().off);
    }

    std::uint64_t set_star_weight(int v, std::uint64_t weight)
    {
        check_vertex(v);
        const auto old = star_[v];
        if (old == weight)
        {
            return minimum_cut();
        }
        const auto remaining = star_total_ - old;
        static_cast<void>(dynamic_star_min_cut_internal::star_cut_checked_add(base_total_ + remaining, weight));
        star_[v] = weight;
        star_total_ = remaining + weight;
        if (segment_.empty())
        {
            std::size_t i = size() + v;
            boundary_[i] = boundary_[i] - old + weight;
            while (i > 1)
            {
                const auto best = std::min(boundary_[i], boundary_[i ^ 1]);
                i /= 2;
                if (best == boundary_[i])
                {
                    break;
                }
                boundary_[i] = best;
            }
            return minimum_cut();
        }
        for (; v != -1; v = segment_[v].parent)
        {
            pull(v);
        }
        return minimum_cut();
    }

private:
    void check_vertex(int v) const
    {
#ifndef NDEBUG
        if (v < 0 || static_cast<std::size_t>(v) >= size())
        {
            throw std::out_of_range("DynamicStarMinCut: star vertex");
        }
#else
        static_cast<void>(v);
#endif
    }

    // 重い道の一部。下から来る重みが s なら、道上の最小値は path+s、道の外は off。
    struct Segment
    {
        std::uint64_t sum = 0, path = 0, off = 0;
        std::uint64_t boundary = 0;
        int lower = -1, upper = -1, parent = -1;
        bool light = false;
    };

    void pull(int id) noexcept
    {
        auto &x = segment_[id];
        if (x.lower == -1)
        {
            x.sum = star_[id];
            x.path = x.sum + boundary_[id];
            x.off = std::numeric_limits<std::uint64_t>::max();
        }
        else
        {
            const auto &a = segment_[x.lower];
            const auto &b = segment_[x.upper];
            x.sum = a.sum + b.sum;
            x.path = std::min(a.path, a.sum + b.path);
            x.off = std::min(a.off, b.off);
        }
        if (x.light)
        {
            x.off = std::min(x.path, x.off);
            x.path = x.boundary + x.sum;
        }
    }

    void build_paths(std::vector<dynamic_star_min_cut_internal::StarCutTreeNode> tree)
    {
        const auto n = size();
        boundary_.resize(2 * n);
        for (std::size_t i = 0; i < n; ++i)
        {
            boundary_[i] = tree[i].boundary;
        }
        // 根以外の全候補がいずれかの単頂点に負けるなら、単頂点の最小値と総和で足りる。
        bool flat = true;
        for (std::size_t i = n; i + 1 < tree.size(); ++i)
        {
            boundary_[i] = std::min(boundary_[tree[i].left], boundary_[tree[i].right]);
            if (tree[i].boundary < boundary_[i])
            {
                flat = false;
                break;
            }
        }
        if (flat)
        {
            for (std::size_t i = 0; i < n; ++i)
            {
                boundary_[n + i] = tree[i].boundary + star_[i];
            }
            for (std::size_t i = n - 1; i; --i)
            {
                boundary_[i] = std::min(boundary_[2 * i], boundary_[2 * i + 1]);
            }
            return;
        }
        boundary_.resize(n);
        std::vector<int> leaves(tree.size(), 1);
        std::vector<int> parts(tree.size());
        segment_.reserve(tree.size());
        segment_.resize(n);
        for (std::size_t i = 0; i < n; ++i)
        {
            boundary_[i] = tree[i].boundary;
            pull(static_cast<int>(i));
            parts[i] = static_cast<int>(i);
        }
        for (auto i = n; i < tree.size(); ++i)
        {
            auto &[a, b, w] = tree[i];
            if (leaves[a] < leaves[b])
            {
                std::swap(a, b);
            }
            leaves[i] = leaves[a] + leaves[b];
        }
        const auto merge = [&](int a, int b)
        {
            const int k = static_cast<int>(segment_.size());
            segment_[a].parent = segment_[b].parent = k;
            segment_.emplace_back();
            segment_[k].lower = a;
            segment_[k].upper = b;
            pull(k);
            return k;
        };
        std::vector<int> path;
        // 軽い部分木に含まれる葉の数で重みを付け、中央値の上下をそれぞれ平衡化する。
        const auto build = [&](auto &self, int l, int r) -> int
        {
            if (r - l == 1)
            {
                return parts[path[l]];
            }
            const int floor = r == static_cast<int>(path.size()) ? 0 : leaves[path[r]];
            const int half = floor + (leaves[path[l]] - floor) / 2;
            int m = l;
            while (m + 1 < r && leaves[path[m + 1]] > half)
            {
                ++m;
            }
            int x = parts[path[m]];
            if (m + 1 < r)
            {
                x = merge(self(self, m + 1, r), x);
            }
            if (m > l)
            {
                x = merge(x, self(self, l, m));
            }
            return x;
        };
        // 軽い辺を上ると道全体が新しい道の外に移る。親のカットを新しい道上の候補にする。
        const auto chain = [&](auto &self, int root) -> int
        {
            const auto start = static_cast<int>(path.size());
            int v = root;
            for (; tree[v].left != -1; v = tree[v].left)
            {
                const int k = self(self, tree[v].right);
                auto &x = segment_[k];
                x.light = true;
                x.boundary = tree[v].boundary;
                pull(k);
                parts[v] = k;
                path.push_back(v);
            }
            path.push_back(v);
            const int result = build(build, start, static_cast<int>(path.size()));
            path.resize(start);
            return result;
        };
        chain(chain, static_cast<int>(tree.size() - 1));
    }

    std::vector<std::uint64_t> star_;
    // 通常は元の各頂点の次数。単頂点と全体だけで足りる場合は単頂点の最小値を持つ木。
    std::vector<std::uint64_t> boundary_;
    std::uint64_t base_total_ = 0, star_total_ = 0;
    std::vector<Segment> segment_;
};
