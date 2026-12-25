#pragma once
// 2 次元の長方形への加算をすべて終えたあとの、長方形の和をまとめて求める (オフライン、速い版)。
//   static_rectangle_add_rectangle_sum<Mod>(additions, queries)   // StaticRectangleAdd{left, bottom, right, top, weight} と
//                                                                 // StaticRectangleSumQuery{left, bottom, right, top} の並び
// 長方形は半開 [left, right) × [bottom, top)。答えは照会の順に Mod (既定は 998244353、素数でなくてよい) で返す。
// O((n + q) log (n + q))。同じことをする RectangleAddRectangleSum と並べて置いている (どちらを残すかは後で決める)。
// reinsirk の sirkit-cpp-library の DataStructure/Static_Rectangle_Add_Rectangle_Sum.cpp (CC0-1.0、
// https://github.com/reinsirk/sirkit-cpp-library) の写し。Library Checker の static_rectangle_add_rectangle_sum の 425803
// (2026-12-19、140 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は static_rectangle_add_rectangle_sum_internal)、入力の検査は NDEBUG のときに
// 省く。中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Submission: https://judge.yosupo.jp/submission/424958

// Library: DataStructure/Static_Rectangle_Add_Rectangle_Sum.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/static_rectangle_add_rectangle_sum.md
//
// API一覧
// StaticRectangleAdd{left,bottom,right,top,weight}: 半開長方形内の各格子点へ重みを加える。
// StaticRectangleSumQuery{left,bottom,right,top}: 半開長方形内の格子点の総和を照会する。
// static_rectangle_add_rectangle_sum<Mod>(additions,queries): 全追加後の和を照会順に返す。
// 座標と重みは符号付き64ビット。幅・高さ0の追加は無視し、幅・高さ0の照会は0。
// 合計はModでの非負剰余。Mod既定値は998244353。素数でなくてよい。
// 追加n件・照会q件についてO((n+q)log(n+q+1))時間、O(n+q)領域。

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

struct StaticRectangleAdd
{
    std::int64_t left, bottom, right, top, weight;
};

struct StaticRectangleSumQuery
{
    std::int64_t left, bottom, right, top;
};

namespace static_rectangle_add_rectangle_sum_internal
{
inline std::size_t CheckedStaticRectangleAreaDoubleCount(std::size_t count, std::size_t limit)
{
    if (count > limit / 2)
    {
        throw std::length_error("static_rectangle_add_rectangle_sum: too many events");
    }
    return 2 * count;
}

template <std::uint32_t Mod>
struct StaticRectangleAreaArithmetic
{
    static_assert(Mod > 0);

    static std::uint32_t Normalize(std::int64_t value)
    {
        const auto residue = value % static_cast<std::int64_t>(Mod);
        return static_cast<std::uint32_t>(residue < 0 ? residue + Mod : residue);
    }

    static std::uint32_t Add(std::uint32_t a, std::uint32_t b)
    {
        // 和が32ビットに収まるとき、Mod未満なら引き算が一周して和より大きくなる。
        if constexpr (Mod <= (std::uint32_t{1} << 31))
        {
            const std::uint32_t sum = a + b;
            return std::min(sum, static_cast<std::uint32_t>(sum - Mod));
        }
        else
        {
            const auto sum = static_cast<std::uint64_t>(a) + b;
            return static_cast<std::uint32_t>(sum >= Mod ? sum - Mod : sum);
        }
    }

    static std::uint32_t Subtract(std::uint32_t a, std::uint32_t b)
    {
        if constexpr (Mod <= (std::uint32_t{1} << 31))
        {
            const std::uint32_t diff = a - b;
            return std::min(diff, std::uint32_t(diff + Mod));
        }
        else
        {
            return a >= b ? a - b : a + (Mod - b);
        }
    }

    static std::uint32_t Multiply(std::uint32_t a, std::uint32_t b)
    {
        return static_cast<std::uint32_t>((static_cast<std::uint64_t>(a) * b) % Mod);
    }
};
} // namespace reinsirk::detail

template <std::uint32_t Mod = 998244353>
std::vector<std::uint32_t> static_rectangle_add_rectangle_sum(
    std::span<const StaticRectangleAdd> additions, std::span<const StaticRectangleSumQuery> queries)
{
    using Arithmetic = ::static_rectangle_add_rectangle_sum_internal::StaticRectangleAreaArithmetic<Mod>;
    using Index = std::uint32_t;
    using Moments = std::array<std::uint32_t, 4>;

    struct AddEvent
    {
        std::int64_t x;
        Index bottom, top;
        std::uint32_t weight;
    };

    struct QueryEvent
    {
        std::int64_t x;
        std::size_t encoded_query;
    };

    struct QueryY
    {
        Index bottom, top;
        std::uint32_t bottom_mod, top_mod;
    };

#ifndef NDEBUG
    const auto check = [](const auto &rectangle)
    {
        if (rectangle.left > rectangle.right || rectangle.bottom > rectangle.top)
        {
            throw std::invalid_argument("static_rectangle_add_rectangle_sum: reversed rectangle");
        }
    };
#endif

    // 最小座標との差を符号なしで求め、座標の幅に必要な桁だけを整列する。
    const auto sort_by_coordinate = []<class T>(std::vector<T> &items, auto coordinate)
    {
        if (items.size() < 4096)
        {
            std::ranges::sort(items, {}, coordinate);
            return;
        }
        if (std::ranges::is_sorted(items, {}, coordinate))
        {
            return;
        }
        std::int64_t low = coordinate(items.front()), high = low;
        for (const auto &item : items)
        {
            const auto value = coordinate(item);
            low = std::min(low, value);
            high = std::max(high, value);
        }
        const auto key = [&](const T &item)
        {
            return static_cast<std::uint64_t>(coordinate(item)) - std::uint64_t(low);
        };
        auto varying = std::uint64_t(high) - std::uint64_t(low);
        std::vector<T> buffer(items.size());
        constexpr unsigned bits = 8;
        constexpr unsigned radix = 1 << bits;
        for (unsigned shift = 0; varying != 0; shift += bits, varying >>= bits)
        {
            const auto digit = [&](const T &item) { return (key(item) >> shift) & (radix - 1); };
            std::array<std::size_t, radix> offsets{};
            for (const auto &item : items)
            {
                ++offsets[digit(item)];
            }
            std::size_t total = 0;
            for (auto &offset : offsets)
            {
                const auto count = offset;
                offset = total;
                total += count;
            }
            for (const auto &item : items)
            {
                buffer[offsets[digit(item)]++] = item;
            }
            items.swap(buffer);
        }
    };

    std::vector<std::int64_t> ys;
    ys.reserve(::static_rectangle_add_rectangle_sum_internal::CheckedStaticRectangleAreaDoubleCount(
        additions.size(), std::min<std::size_t>(std::numeric_limits<Index>::max(), ys.max_size())));
    auto ymin = std::numeric_limits<std::int64_t>::max();
    auto ymax = std::numeric_limits<std::int64_t>::min();
    for (const auto &rectangle : additions)
    {
#ifndef NDEBUG
        check(rectangle);
#endif
        if (rectangle.left != rectangle.right && rectangle.bottom != rectangle.top &&
            Arithmetic::Normalize(rectangle.weight) != 0)
        {
            ymin = std::min(ymin, rectangle.bottom);
            ymax = std::max(ymax, rectangle.top);
            ys.push_back(rectangle.bottom);
            ys.push_back(rectangle.top);
        }
    }
    if (ys.empty())
    {
#ifndef NDEBUG
        for (const auto &rectangle : queries)
        {
            check(rectangle);
        }
#endif
        return std::vector<std::uint32_t>(queries.size());
    }
    // 幅が端点数より小さければ、出現フラグから整列済みの座標列を作る。
    const auto range = std::uint64_t(ymax) - std::uint64_t(ymin);
    if (range < ys.size())
    {
        std::vector<unsigned char> present(range + 1);
        for (auto y : ys)
        {
            present[std::size_t(y - ymin)] = 1;
        }
        ys.clear();
        for (std::size_t i = 0; i < present.size(); ++i)
        {
            if (present[i])
            {
                ys.push_back(ymin + static_cast<std::int64_t>(i));
            }
        }
    }
    else
    {
        sort_by_coordinate(ys, [](std::int64_t y) { return y; });
        ys.erase(std::unique(ys.begin(), ys.end()), ys.end());
    }

    // 両端の外れ値を先頭・末尾の区画に含め、中央の座標の上位ビットで区切る。
    const auto margin = ys.size() / 64;
    const auto start = ys[margin];
    const auto span = std::uint64_t(ys[ys.size() - 1 - margin]) - std::uint64_t(start);
    // 小さい入力では表の初期化が支配しないよう、区画数を端点数の半分以下にする。
    const int bits = std::min(16, static_cast<int>(std::bit_width(ys.size() / 4)));
    const int shift = std::max(0, static_cast<int>(std::bit_width(span)) - bits);
    const auto block = [&](std::int64_t y)
    {
        const auto offset = std::uint64_t(std::max(y, start)) - std::uint64_t(start);
        return static_cast<Index>(std::min(offset, span) >> shift);
    };
    const auto size = static_cast<Index>(ys.size());
    const bool contiguous = range == size - 1;
    std::vector<Index> table;
    if (size >= 64 && !contiguous)
    {
        const auto count = block(ymax) + 1;
        table.resize(count + 1);
        Index pos = 0;
        for (Index r = 0; r < size; ++r)
        {
            const auto bucket = block(ys[r]);
            while (pos <= bucket)
            {
                table[pos++] = r;
            }
        }
        table[count] = size;
    }
    const auto ranks = [&](std::int64_t bottom, std::int64_t top)
    {
        if (contiguous)
        {
            const auto rank = [&](std::int64_t y)
            {
                const auto delta = std::uint64_t(std::max(y, ymin)) - std::uint64_t(ymin);
                return static_cast<Index>(std::min<std::uint64_t>(delta, size));
            };
            return std::array{rank(bottom), rank(top)};
        }
        Index lo = 0, hi = 0, width = size;
        if (!table.empty())
        {
            const auto a = block(bottom), b = block(top);
            // 二つの区画を同じ幅まで広げ、末尾を超える分だけ開始位置を戻す。
            width = std::max(table[a + 1] - table[a], table[b + 1] - table[b]);
            lo = std::min(table[a], size - width);
            hi = std::min(table[b], size - width);
        }
        for (; width != 0; width /= 2)
        {
            const Index step = width - width / 2;
            lo += ys[lo + step - 1] < bottom ? step : 0;
            hi += ys[hi + step - 1] < top ? step : 0;
        }
        return std::array{lo, hi};
    };

    std::vector<QueryEvent> query_events;
    query_events.reserve(::static_rectangle_add_rectangle_sum_internal::CheckedStaticRectangleAreaDoubleCount(queries.size(), query_events.max_size()));
    std::vector<QueryY> query_ys(queries.size());
    for (std::size_t id = 0; id < queries.size(); ++id)
    {
        const auto &rectangle = queries[id];
#ifndef NDEBUG
        check(rectangle);
#endif
        if (rectangle.left == rectangle.right || rectangle.bottom == rectangle.top)
        {
            continue;
        }
        const auto [bottom, top] = ranks(rectangle.bottom, rectangle.top);
        query_ys[id] = {bottom, top,
                        Arithmetic::Normalize(rectangle.bottom), Arithmetic::Normalize(rectangle.top)};
        // 偶数は左辺で減算、奇数は右辺で加算する。
        query_events.push_back({rectangle.left, 2 * id});
        query_events.push_back({rectangle.right, 2 * id + 1});
    }

    std::vector<std::uint32_t> result(queries.size());
    if (query_events.empty())
    {
        return result;
    }

    std::vector<AddEvent> add_events;
    add_events.reserve(::static_rectangle_add_rectangle_sum_internal::CheckedStaticRectangleAreaDoubleCount(additions.size(), add_events.max_size()));
    for (const auto &rectangle : additions)
    {
        const auto weight = Arithmetic::Normalize(rectangle.weight);
        if (rectangle.left == rectangle.right || rectangle.bottom == rectangle.top || weight == 0)
        {
            continue;
        }
        const auto [bottom, top] = ranks(rectangle.bottom, rectangle.top);
        add_events.push_back({rectangle.left, bottom, top, weight});
        add_events.push_back({rectangle.right, bottom, top, Arithmetic::Subtract(0, weight)});
    }
    sort_by_coordinate(add_events, [](const AddEvent &event) { return event.x; });
    sort_by_coordinate(query_events, [](const QueryEvent &event) { return event.x; });

    std::vector<std::uint32_t> ys_mod(ys.size());
    std::transform(ys.begin(), ys.end(), ys_mod.begin(), Arithmetic::Normalize);
    // 2のべき乗の間隔で参照する節点が同じキャッシュセットに集中しないようにする。
    const auto slot = [](std::size_t i) { return i + (i >> 10); };
    std::vector<Moments> fenwick(slot(ys.size()));
    const auto update = [&](std::size_t index, std::uint32_t weight, std::uint32_t weight_x)
    {
        const Moments delta{weight, weight_x, Arithmetic::Multiply(weight, ys_mod[index]),
                            Arithmetic::Multiply(weight_x, ys_mod[index])};
        for (; index < ys.size(); index |= index + 1)
        {
            auto &node = fenwick[slot(index)];
            for (std::size_t i = 0; i < node.size(); ++i)
            {
                node[i] = Arithmetic::Add(node[i], delta[i]);
            }
        }
    };
    const auto prefix_area = [&](std::size_t count, std::uint32_t x, std::uint32_t y)
    {
        Moments sum{};
        while (count != 0)
        {
            const auto &node = fenwick[slot(count - 1)];
            for (std::size_t i = 0; i < node.size(); ++i)
            {
                sum[i] = Arithmetic::Add(sum[i], node[i]);
            }
            count &= count - 1;
        }
        // 左下の角(x0,y0)からの寄与w(x-x0)(y-y0)を4項に展開する。
        // a, b, c は Mod 未満なので、a*b + Mod - c は64ビット符号なし整数に収まる。
        const auto mul_sub = [](std::uint32_t a, std::uint32_t b, std::uint32_t c)
        {
            return static_cast<std::uint32_t>((std::uint64_t(a) * b + Mod - c) % Mod);
        };
        const auto first = mul_sub(sum[0], x, sum[1]);
        const auto second = mul_sub(sum[2], x, sum[3]);
        return mul_sub(first, y, second);
    };

    std::size_t next = 0;
    for (std::size_t i = 0; i < query_events.size(); ++i)
    {
        const auto &event = query_events[i];
#if defined(__GNUC__) || defined(__clang__)
        // 大きな木では照会先の情報を先に読み、その後で木の最初の節点を先読みする。
        if (size > 65536 && query_events.size() - i > 32)
        {
            const auto id = query_events[i + 32].encoded_query / 2;
            __builtin_prefetch(&query_ys[id]);
            __builtin_prefetch(&result[id], 1);
        }
        if (size > 65536 && query_events.size() - i > 16)
        {
            const auto &y = query_ys[query_events[i + 16].encoded_query / 2];
            for (std::size_t count : {y.bottom, y.top})
            {
                __builtin_prefetch(&fenwick[slot(count - (count != 0))]);
            }
        }
#endif
        while (next < add_events.size() && add_events[next].x < event.x)
        {
#if defined(__GNUC__) || defined(__clang__)
            if (size > 65536 && add_events.size() - next > 16)
            {
                const auto &ahead = add_events[next + 16];
                __builtin_prefetch(&fenwick[slot(ahead.bottom)], 1);
                __builtin_prefetch(&fenwick[slot(ahead.top)], 1);
                __builtin_prefetch(&ys_mod[ahead.bottom]);
                __builtin_prefetch(&ys_mod[ahead.top]);
            }
#endif
            // 連続する同じ縦辺は重みをまとめて1回だけ反映する。
            auto addition = add_events[next++];
            while (next < add_events.size() && add_events[next].x == addition.x &&
                   add_events[next].bottom == addition.bottom && add_events[next].top == addition.top)
            {
                addition.weight = Arithmetic::Add(addition.weight, add_events[next].weight);
                ++next;
            }
            const auto weight_x = Arithmetic::Multiply(addition.weight, Arithmetic::Normalize(addition.x));
            update(addition.bottom, addition.weight, weight_x);
            update(addition.top, Arithmetic::Subtract(0, addition.weight), Arithmetic::Subtract(0, weight_x));
        }

        const auto id = event.encoded_query / 2;
        const auto &y = query_ys[id];
        const auto x = Arithmetic::Normalize(event.x);
        const auto slice = Arithmetic::Subtract(prefix_area(y.top, x, y.top_mod),
                                                prefix_area(y.bottom, x, y.bottom_mod));
        if (event.encoded_query % 2 == 0)
        {
            result[id] = Arithmetic::Subtract(result[id], slice);
        }
        else
        {
            result[id] = Arithmetic::Add(result[id], slice);
        }
    }
    return result;
}
