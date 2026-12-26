#pragma once
// 頂点 0..n-1 で j < i の辺 j -> i を持つ DAG の、頂点 0 からの最短路を、辺の重みが Monge のときに O(n) で求める (LARSCH)。
//   monge_shortest_paths(n, cost[, initial])   // cost(j, i) は辺 j -> i の重み。答えは distances と predecessors を持つ組
// 前提は cost(a, c) + cost(b, d) <= cost(a, d) + cost(b, c) (a < b < c < d)。cost(j, i) は j の距離が確定したあとだけ呼ぶ
// (i の順は単調とは限らない)。値の型は足し算と比べ算が正確にできれば何でもよい (Alien DP の (値, 辺の数) の組なども)。
// 選べない辺を一律の大きい値で表すと前提が崩れる (足りない長さや超えた長さに比例する値なら崩れない)。
// w の計算が軽いときは、評価が O(n log n) 回の larsch_dp (larsch_dp.hpp) のほうが速い。
// reinsirk の sirkit-cpp-library の Algorithm/Monge_Shortest_Paths.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。AtCoder ABC355 G の提出 (98 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は monge_shortest_paths_internal)、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Algorithm/Monge_Shortest_Paths.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考（Larmore・Schieberのオンライン行列探索）: https://web.cs.unlv.edu/larmore/Research/ltol.02.pdf
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/monge_shortest_paths.md
//
// API一覧
// monge_shortest_paths(n,cost,initial={}): 0..n-1の頂点でj<iの辺j→iを持つDAGの頂点0からの最短路。
// cost(a,c)+cost(b,d)<=cost(a,d)+cost(b,c)（a<b<c<d）が必要。
// cost(j,i)はj<iかつjの距離を確定したあとだけ呼ぶ。iの呼び出し順は単調とは限らない。
// distances[i]は最短距離、predecessors[i]は同値のとき最小の直前頂点。始点の直前頂点は-1。
// cost・加算・比較がO(1)なら時間・領域ともO(n+1)。加算と比較は正確に行えること。

#include <cstddef>
#include <functional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

template<class T>
struct MongeShortestPathResult
{
    std::vector<T> distances;
    std::vector<int> predecessors;
};

namespace monge_shortest_paths_internal
{
template<class T, class Cost>
class OnlineMongeRows
{
public:
    OnlineMongeRows(int rows, const std::vector<T> &distance, Cost &cost)
        : distance_(distance), cost_(cost)
    {
        int stride = 1;
        for (;;)
        {
            levels_.emplace_back(rows, stride);
            if (rows < 2)
            {
                break;
            }
            rows /= 2;
            stride *= 2;
        }
    }

    T evaluate(int from, int to) const
    {
        return distance_[from] + std::invoke(cost_, from, to);
    }

    int next()
    {
        return NextRow(0);
    }

private:
    struct Column
    {
        int local;
        int original;
    };

    struct Level
    {
        int rows;
        int stride;
        int next_row = 0;
        int previous = 0;
        int pending = 0;
        std::vector<Column> reduced;

        Level(int row_count, int row_stride) : rows(row_count), stride(row_stride)
        {
            reduced.reserve(rows / 2);
        }
    };

    const std::vector<T> &distance_;
    Cost &cost_;
    std::vector<Level> levels_;

    int OriginalColumn(int level, int column) const
    {
        return level == 0 ? column : levels_[level - 1].reduced[column].original;
    }

    bool Better(int level, int row, int current, int candidate) const
    {
        const int to = (row + 1) * levels_[level].stride;
        return evaluate(OriginalColumn(level, candidate), to) <
               evaluate(OriginalColumn(level, current), to);
    }

    void ReduceColumns(int level, int row)
    {
        auto &state = levels_[level];
        const int first = row == 0 ? 0 : row - 1;
        for (int candidate = first; candidate <= row; ++candidate)
        {
            while (!state.reduced.empty())
            {
                const int k = static_cast<int>(state.reduced.size()) - 1;
                // 下位のk行は元の2k+1行で、2k列までを使う。
                // 新しい列が範囲外なら、それまでに確定した列を取り除かない。
                if (candidate > 2 * k || !Better(level, 2 * k + 1, state.reduced.back().local, candidate))
                {
                    break;
                }
                state.reduced.pop_back();
            }
            if (state.reduced.size() < static_cast<std::size_t>(state.rows / 2))
            {
                state.reduced.push_back({candidate, OriginalColumn(level, candidate)});
            }
        }
    }

    int NextRow(int level)
    {
        auto &state = levels_[level];
        const int row = state.next_row++;
        if (row % 2 != 0)
        {
            // 直前の処理では未確定だった最後の列だけを比べる。
            state.previous = Better(level, row, state.pending, row) ? row : state.pending;
            return state.previous;
        }

        int upper = row;
        if (row + 1 < state.rows)
        {
            ReduceColumns(level, row);
            const int reduced = NextRow(level + 1);
            upper = state.reduced[reduced].local;
        }
        state.pending = upper;
        // 前の行と、現在の列だけを使った次の行の答えが探索範囲を挟む。
        // 各段でこの範囲を左から右へ詰めるため、走査の合計は行数に比例する。
        int best = state.previous;
        for (int column = best + 1; column <= upper; ++column)
        {
            if (Better(level, row, best, column))
            {
                best = column;
            }
        }
        state.previous = best;
        return best;
    }
};
} // namespace monge_shortest_paths_internal

template<class Cost, class T = std::remove_cvref_t<std::invoke_result_t<Cost &, int, int>>>
MongeShortestPathResult<T> monge_shortest_paths(int n, Cost cost, std::type_identity_t<T> initial = {})
{
#ifndef NDEBUG
    if (n < 0)
    {
        throw std::invalid_argument("monge_shortest_paths: negative size");
    }
#endif
    MongeShortestPathResult<T> result;
    if (n == 0)
    {
        return result;
    }
    result.distances.reserve(n);
    result.predecessors.reserve(n);
    result.distances.push_back(std::move(initial));
    result.predecessors.push_back(-1);
    monge_shortest_paths_internal::OnlineMongeRows<T, Cost> rows(n - 1, result.distances, cost);
    for (int to = 1; to < n; ++to)
    {
        const int from = rows.next();
        result.predecessors.push_back(from);
        result.distances.push_back(rows.evaluate(from, to));
    }
    return result;
}
