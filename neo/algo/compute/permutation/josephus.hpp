#pragma once
// ヨセフス問題。n 人を輪に並べ、番号 0 の人を 1 人目として数え、step 人目を除いて直後から数え直すことを繰り返す。
//   josephus_survivor(n, step)   // 最後に残る番号 (0 始まり)。step が 1 か 2 なら O(1)、一般に O(min(n, step log n))
//   josephus_order(n, step)      // 除く順 (std::vector<int>、末尾が最後に残る番号)。O(n log n)
// n と step は正 (josephus_order の n は 0 でもよい)。
// reinsirk の sirkit-cpp-library の Algorithm/Josephus.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) の写し。
// 同梱されていた Fenwick 木は公開の Fenwick に替え、lower_bound は max_right で書いた。AOJ 0085 の提出が使う。
// 変えた所: 名前空間 sirkit を josephus_internal に改名し、外には上の 2 つを using で出す。入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: Algorithm/Josephus.cpp
// SPDX-License-Identifier: CC0-1.0
// 参考（円環の除去規則とVerify問題）: https://onlinejudge.u-aizu.ac.jp/problems/0085
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/josephus.md
//
// API一覧
// josephus_survivor(n, step): 番号0を1番目として数え、step番目を除く。直後から再開し、最後に残る番号を返す。n,stepは正のuint64_t。
//   stepが1か2ならO(1)。一般にO(min(n,step log(n+1)))時間。領域は高速化した漸化式でO(step log(n+1))、通常の漸化式でO(1)。
// josephus_order(n, step): 同じ規則の除去順をvector<int>で返し、末尾が最後の番号。nは非負のint、n=0なら空。
//   O(1+n log(n+1))時間、O(1+n)領域。番号はどちらも0始まり。step=0はinvalid_argument。

#include <bit>
#include <cstdint>
#include <stdexcept>
#include <vector>
#include "neo/base/core/algebra/monoid/Sum.hpp"
#include "neo/base/ds/range/Fenwick.hpp"

namespace josephus_internal {

#ifndef NEO_JOSEPHUS_JOSEPHUS_DEFINED
#define NEO_JOSEPHUS_JOSEPHUS_DEFINED

namespace detail
{
[[nodiscard]] constexpr std::uint64_t josephus_survivor_linear(std::uint64_t count, std::uint64_t step)
{
    std::uint64_t result = 0;
    for (std::uint64_t size = 1; size < count;)
    {
        ++size;
        const auto shift = step % size;
        // result+shiftがuint64_tの範囲外になる場合を先に処理する。
        result = result >= size - shift ? result - (size - shift) : result + shift;
    }
    return result;
}
} // namespace josephus_internal::detail

[[nodiscard]] inline std::uint64_t josephus_survivor(std::uint64_t count, std::uint64_t step)
{
    if (count == 0 || step == 0)
    {
        throw std::invalid_argument("josephus_survivor: positive size and step required");
    }
    if (step == 1)
    {
        return count - 1;
    }
    if (step == 2)
    {
        return 2 * (count - std::bit_floor(count));
    }
    if (step > count / std::bit_width(count))
    {
        return detail::josephus_survivor_linear(count, step);
    }
    std::vector<std::uint64_t> sizes;
    while (count >= step)
    {
        sizes.push_back(count);
        count -= count / step;
    }
    auto result = detail::josephus_survivor_linear(count, step);
    for (auto it = sizes.rbegin(); it != sizes.rend(); ++it)
    {
        // 1周で等間隔に除いた番号を元へ戻す。数え直しの起点は残りtail個の直前。
        const auto tail = *it % step;
        if (result < tail)
        {
            result += *it - tail;
        }
        else
        {
            result -= tail;
            result += result / (step - 1);
        }
    }
    return result;
}

[[nodiscard]] inline std::vector<int> josephus_order(int count, std::uint64_t step)
{
    if (count < 0 || step == 0)
    {
        throw std::invalid_argument("josephus_order: nonnegative size and positive step required");
    }
    Fenwick<monoid::Sum<int>> alive(std::vector<int>(static_cast<std::size_t>(count), 1));
    std::vector<int> result;
    result.reserve(static_cast<std::size_t>(count));
    std::uint64_t rank = 0;
    for (int remaining = count; remaining != 0; --remaining)
    {
        rank = (rank + (step - 1) % static_cast<std::uint64_t>(remaining)) % static_cast<std::uint64_t>(remaining);
        const int target = static_cast<int>(rank) + 1;
        const int person = alive.max_right([target](int sum) { return sum < target; });
        result.push_back(person);
        alive.add(person, -1);
    }
    return result;
}
#endif

} // namespace josephus_internal

using josephus_internal::josephus_order;
using josephus_internal::josephus_survivor;
