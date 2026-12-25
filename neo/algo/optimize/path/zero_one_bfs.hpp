#pragma once
// 0/1 の重みを持つ有向グラフで、始点 1 つからの最短距離を求める (0-1 BFS)。
//   zero_one_bfs(n, source, neighbors)   // 答えは ZeroOnePaths{distance, parent}
// neighbors(vertex, visit) は vertex から出る辺ごとに visit(to, weight) を呼ぶ。weight は 0 か 1。O(n + m)。
// 頂点は 0 から n - 1 の番号。distance は最短距離 (到達できない頂点は -1)、parent は前の頂点 (始点は始点自身)。
// n < 0 と、NDEBUG でないときの範囲外の頂点は例外で止まる。
// reinsirk の sirkit-cpp-library の Graph/Zero_One_BFS.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。AtCoder ABC176 D の提出が使う。
// 変えた所: 名前空間 sirkit を外し、入力の検査は NDEBUG のときに省く。中のコメントと書式は元のまま。
// Library: Graph/Zero_One_BFS.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/zero_one_bfs.md
//
// API一覧
// zero_one_bfs(n,source,neighbors): 0/1の重みを持つグラフで始点からの最短路を求める。
// neighbors(v,visit)は各有向辺にvisit(to,weight)を呼ぶ。呼び出し中に処理を完結する。
// ZeroOnePaths{distance,parent}: 最短距離と前の頂点。到達不能は双方-1。始点の親は始点自身。
// 頂点番号は[0,n)。1頂点の辺列を次数に比例する時間で得られるときO(n+m)時間・領域。

#include <deque>
#include <stdexcept>
#include <utility>
#include <vector>

struct ZeroOnePaths
{
    std::vector<int> distance;
    std::vector<int> parent;
};

template <class Neighbors>
ZeroOnePaths zero_one_bfs(int n, int source, Neighbors &&neighbors)
{
    if (n < 0)
    {
        throw std::length_error("zero_one_bfs: negative vertex count");
    }
#ifndef NDEBUG
    if (source < 0 || source >= n)
    {
        throw std::out_of_range("zero_one_bfs: source out of range");
    }
#endif
    ZeroOnePaths result{std::vector<int>(n, -1), std::vector<int>(n, -1)};
    result.distance[source] = 0;
    result.parent[source] = source;
    std::deque<std::pair<int, int>> queue{{source, 0}};
    while (!queue.empty())
    {
        const auto [vertex, distance] = queue.front();
        queue.pop_front();
        if (result.distance[vertex] != distance)
        {
            continue;
        }
        neighbors(vertex, [&](int to, int weight)
                  {
#ifndef NDEBUG
                      if (to < 0 || to >= n)
                      {
                          throw std::out_of_range("zero_one_bfs: vertex out of range");
                      }
                      if (weight != 0 && weight != 1)
                      {
                          throw std::invalid_argument("zero_one_bfs: weight is not 0 or 1");
                      }
#endif
                      const auto next = distance + weight;
                      if (result.distance[to] == -1 || next < result.distance[to])
                      {
                          result.distance[to] = next;
                          result.parent[to] = vertex;
                          if (weight == 0)
                          {
                              queue.emplace_front(to, next);
                          }
                          else
                          {
                              queue.emplace_back(to, next);
                          }
                      }
                  });
    }
    return result;
}
