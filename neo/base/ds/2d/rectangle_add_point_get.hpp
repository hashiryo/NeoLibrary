#pragma once
// 長方形への加算と点の値の取得を、全部の操作を先に受け取って時刻の順に答える (オフライン、速い版)。
//   offline_rectangle_add_point_get(initial, operations)   // initial は最初の RectangleAdd の並び、operations は
//                                                          // RectangleAdd{left, bottom, right, top, weight} か
//                                                          // RectanglePointGet{x, y} の std::variant の並び
// 長方形は半開 [left, right) × [bottom, top)。答えは取得の順に、2^64 を法とした値を std::int64_t で返す。
// O((n + q) log^2 (n + q))。同じことをする OfflineRectangleAddPointGet と並べて置いている (どちらを残すかは後で決める)。
// reinsirk の sirkit-cpp-library の DataStructure/Offline_Rectangle_Add_Point_Get.cpp (CC0-1.0、
// https://github.com/reinsirk/sirkit-cpp-library) の写し。Library Checker の rectangle_add_point_get の 425314
// (2026-12-18、47 ms) が使う。
// 変えた所: 名前空間 sirkit と detail を外し (内部は rectangle_add_point_get_internal)、入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
// Library: DataStructure/Offline_Rectangle_Add_Point_Get.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/offline_rectangle_add_point_get.md
//
// API一覧
// RectangleAdd{left,bottom,right,top,weight}: 半開長方形[left,right)×[bottom,top)へ重みを加える。
// RectanglePointGet{x,y}: 点を含む長方形の重みの和を問い合わせる。
// RectangleAddPointGetOperation: 上の2操作を保持するstd::variant。
// offline_rectangle_add_point_get(initial,operations): 初期長方形を置いて操作を順に適用し、照会の答えを照会順に返す。
// 座標と重みは符号付き64ビット。幅または高さ0の長方形は無視する。同じ長方形を重ねて追加できる。
// 累積値は2^64を法とし、符号付き64ビットへ対応付けて返す。検査有効時、逆順の境界はinvalid_argument。
// 初期長方形数n・操作数qに対しO((n+q)log²(n+q+2))時間・O(n+q)領域。

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <variant>
#include <vector>
#if !defined(SIRKIT_DISABLE_SIMD) && (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
#include <immintrin.h>
#endif

struct RectangleAdd
{
    std::int64_t left, bottom, right, top, weight;
};

struct RectanglePointGet
{
    std::int64_t x, y;
};

using RectangleAddPointGetOperation = std::variant<RectangleAdd, RectanglePointGet>;

namespace rectangle_add_point_get_internal
{
inline std::size_t CheckedRectangleAddPointGetEventCount(std::size_t initial, std::size_t updates,
                                                         std::size_t queries, std::size_t limit)
{
    if (queries > limit)
    {
        throw std::length_error("offline_rectangle_add_point_get: too many queries");
    }
    const auto rectangle_limit = (limit - queries) / 2;
    if (initial > rectangle_limit || updates > rectangle_limit - initial)
    {
        throw std::length_error("offline_rectangle_add_point_get: too many rectangles");
    }
    return 2 * (initial + updates) + queries;
}
} // namespace rectangle_add_point_get_internal

inline std::vector<std::int64_t> offline_rectangle_add_point_get(
    std::span<const RectangleAdd> initial, std::span<const RectangleAddPointGetOperation> operations)
{
    using Index = std::uint32_t;
    struct Event
    {
        std::int64_t x;
        std::uint64_t weight;
        Index begin, end_or_answer;
    };

#ifndef NDEBUG
    const auto check = [](const RectangleAdd &rectangle)
    {
        if (rectangle.left > rectangle.right || rectangle.bottom > rectangle.top)
        {
            throw std::invalid_argument("offline_rectangle_add_point_get: reversed rectangle");
        }
    };
    for (const auto &rectangle : initial)
    {
        check(rectangle);
    }
#endif

    std::int64_t xmin = std::numeric_limits<std::int64_t>::max();
    std::int64_t xmax = std::numeric_limits<std::int64_t>::min();
    auto ymin = xmin, ymax = xmax;
    std::vector<std::int64_t> ys;
    for (const auto &operation : operations)
    {
        if (const auto *point = std::get_if<RectanglePointGet>(&operation))
        {
            xmin = std::min(xmin, point->x);
            xmax = std::max(xmax, point->x);
            ymin = std::min(ymin, point->y);
            ymax = std::max(ymax, point->y);
            ys.push_back(point->y);
        }
#ifndef NDEBUG
        else
        {
            check(std::get<RectangleAdd>(operation));
        }
#endif
    }
    const auto queries = ys.size();
    if (queries == 0)
    {
        return {};
    }

    std::vector<Event> events;
    const auto capacity = std::min<std::size_t>(std::numeric_limits<Index>::max(), events.max_size());
    const auto count_limit = rectangle_add_point_get_internal::CheckedRectangleAddPointGetEventCount(
        initial.size(), operations.size() - queries, queries, capacity);
    events.reserve(count_limit);
    // 符号ビットを反転して符号付き順を保つ。10ビットずつの安定な基数ソート。
    // 3桁分を一度に数え、全要素が同じ桁では並べ替えを省く。
    const auto sort_ids = [](std::vector<Index> &ids, std::vector<Index> &buffer, const auto &coordinate)
    {
        const auto key = [&](Index id)
        {
            return static_cast<std::uint64_t>(coordinate(id)) ^ (std::uint64_t{1} << 63);
        };
        // ごく短い列は度数表の初期化を避ける。
        if (ids.size() <= 32)
        {
            ids[0] = 0;
            for (std::size_t i = 1; i < ids.size(); ++i)
            {
                const auto id = static_cast<Index>(i);
                auto j = i;
                while (j != 0 && coordinate(ids[j - 1]) > coordinate(id))
                {
                    ids[j] = ids[j - 1];
                    --j;
                }
                ids[j] = id;
            }
            return;
        }
        // 最初の度数集計で、番号の初期化と桁の違いの検出も済ませる。
        std::uint64_t diff = 0;
        const auto prefix = key(0);
        for (unsigned shift = 0; shift == 0 || diff != 0; shift += 30, diff >>= 30)
        {
            Index counts[3][1024]{};
            for (std::size_t i = 0; i < ids.size(); ++i)
            {
                const auto k = key(static_cast<Index>(i)) >> shift;
                if (shift == 0)
                {
                    ids[i] = static_cast<Index>(i);
                    diff |= k ^ prefix;
                }
                ++counts[0][k & 1023];
                ++counts[1][(k >> 10) & 1023];
                ++counts[2][(k >> 20) & 1023];
            }
            for (unsigned j = 0; j < 30; j += 10)
            {
                if (((diff >> j) & 1023) == 0)
                {
                    continue;
                }
                auto &row = counts[j / 10];
                Index start = 0;
                for (auto &offset : row)
                {
                    const auto count = offset;
                    offset = start;
                    start += count;
                }
                for (auto id : ids)
                {
                    buffer[row[(key(id) >> (shift + j)) & 1023]++] = id;
                }
                ids.swap(buffer);
            }
        }
    };

    std::vector<Index> order, scratch;
    std::size_t initial_events = 0;
    const auto prepare = [&](const auto &rank, const auto &point_rank)
    {
        const auto append = [&](const RectangleAdd &rectangle)
        {
            const auto [left, bottom, right, top, weight] = rectangle;
            if (weight == 0 || left == right || left > xmax || right <= xmin)
            {
                return;
            }
            const auto begin = rank(bottom);
            const auto end = rank(top);
            if (begin == end)
            {
                return;
            }
            const auto delta = static_cast<std::uint64_t>(weight);
            events.push_back({left, delta, begin, end});
            events.push_back({right, std::uint64_t{0} - delta, begin, end});
        };
        for (const auto &rectangle : initial)
        {
            append(rectangle);
        }
        initial_events = events.size();
        Index query_id = 0;
        for (const auto &operation : operations)
        {
            if (const auto *point = std::get_if<RectanglePointGet>(&operation))
            {
                // 重み0の追加は登録しないので、weight=0を照会の印にできる。
                events.push_back({point->x, 0, point_rank(*point, query_id), query_id});
                ++query_id;
            }
            else
            {
                append(std::get<RectangleAdd>(operation));
            }
        }
    };

    // y の値域が狭ければ、最小値からの差をそのまま木の添字にできる。
    std::size_t size;
    const auto origin = static_cast<std::uint64_t>(ymin);
    const auto span = static_cast<std::uint64_t>(ymax) - origin;
    if (span < std::min<std::size_t>(2 * queries, std::numeric_limits<Index>::max()))
    {
        size = span + 1;
        const auto rank = [&](std::int64_t y)
        {
            if (y < ymin)
            {
                return Index{0};
            }
            return y > ymax ? static_cast<Index>(size) : static_cast<Index>(y - ymin);
        };
        prepare(rank, [&](const RectanglePointGet &point, Index) { return static_cast<Index>(point.y - ymin); });
    }
    else
    {
        // 照会の y 順から順位を直接書き戻し、点ごとの再探索を省く。
        order.resize(queries);
        scratch.resize(queries);
        sort_ids(order, scratch, [&](Index id) { return ys[id]; });
        {
            std::vector<std::int64_t> unique;
            unique.reserve(queries + 4);
            for (auto id : order)
            {
                if (unique.empty() || unique.back() != ys[id])
                {
                    unique.push_back(ys[id]);
                }
                scratch[id] = static_cast<Index>(unique.size() - 1);
            }
            ys.swap(unique);
        }

        // 上位ビットで候補を狭める。偏った入力でも各バケット内は二分探索する。
        // 両端の外れ値で幅が広がるのを防ぐ。端の座標も先頭・末尾のバケットで検索する。
        const auto margin = ys.size() / 64;
        const auto low = ys[margin], high = ys[ys.size() - margin - 1];
        const auto first = static_cast<std::uint64_t>(low);
        const auto bits = std::bit_width(static_cast<std::uint64_t>(high) - first);
        const auto used = std::min<std::size_t>(bits, std::min<std::size_t>(17, std::bit_width(ys.size()) + 1));
        const auto bucket = [&](std::int64_t y)
        {
            return (static_cast<std::uint64_t>(std::clamp(y, low, high)) - first) >> (bits - used);
        };
        std::vector<Index> buckets((1u << used) + 1);
        for (auto y : ys)
        {
            ++buckets[bucket(y) + 1];
        }
        for (std::size_t i = 1; i < buckets.size(); ++i)
        {
            buckets[i] += buckets[i - 1];
        }
        // バケットの直後は必ず探索値以上。末尾にも番兵を置き、残り4個を一括比較する。
        size = ys.size();
        ys.resize(size + 4, std::numeric_limits<std::int64_t>::max());
        const auto rank = [&](std::int64_t ordinate)
        {
            const auto id = bucket(ordinate);
            std::size_t start = buckets[id];
            auto count = buckets[id + 1] - buckets[id];
            while (count > 4)
            {
                const auto half = count / 2;
                start += ys[start + half - 1] < ordinate ? half : 0;
                count -= half;
            }
            Index answer = static_cast<Index>(start);
            for (unsigned j = 0; j < 4; ++j)
            {
                answer += ys[start + j] < ordinate;
            }
            return answer;
        };

        prepare(rank, [&](const RectanglePointGet &, Index id) { return scratch[id]; });
    }

    // 全入力の検査を終えた後、どの照会にも影響しない末尾の辺を除く。
    while (events.back().weight != 0)
    {
        events.pop_back();
    }
    std::vector<std::int64_t> result(queries);
    if (events.size() == queries)
    {
        return result;
    }

    constexpr std::size_t max_rectangles = 256;
#if !defined(SIRKIT_DISABLE_SIMD) && (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    const bool use_avx2 = __builtin_cpu_supports("avx2");
    // 各境界を連続して置き、同じ点と複数の長方形の比較を自動ベクトル化する。
    const auto direct_avx2 = [&](std::size_t first, std::size_t last) __attribute__((target("avx2")))
    {
        std::int64_t x0[max_rectangles], x1[max_rectangles], y0[max_rectangles], y1[max_rectangles];
        std::uint64_t weights[max_rectangles];
        unsigned count = 0;
        for (auto i = first; i < last; ++i)
        {
            const auto &q = events[i];
            if (q.weight != 0)
            {
                x0[count] = q.x;
                x1[count] = events[++i].x;
                y0[count] = q.begin;
                y1[count] = q.end_or_answer;
                weights[count++] = q.weight;
                continue;
            }
            std::uint64_t sum = 0;
            for (unsigned j = 0; j < count; ++j)
            {
                const auto inside = unsigned(x0[j] <= q.x) & unsigned(q.x < x1[j]) &
                                    unsigned(y0[j] <= q.begin) & unsigned(q.begin < y1[j]);
                sum += weights[j] & -std::uint64_t{inside};
            }
            auto &answer = result[q.end_or_answer];
            answer = std::bit_cast<std::int64_t>(std::bit_cast<std::uint64_t>(answer) + sum);
        }
    };
    const std::size_t sparse_limit = use_avx2 ? max_rectangles : 32;
#else
    constexpr std::size_t sparse_limit = 32;
#endif
    const auto direct = [&](std::size_t left, std::size_t last)
    {
#if !defined(SIRKIT_DISABLE_SIMD) && (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
        if (use_avx2 && last - left > 64)
        {
            direct_avx2(left, last);
            return;
        }
#endif
        const Event *rectangles[max_rectangles];
        unsigned count = 0;
        for (auto i = left; i < last; ++i)
        {
            const auto &q = events[i];
            if (q.weight != 0)
            {
                rectangles[count++] = &q;
                ++i;
                continue;
            }
            std::uint64_t sum = 0;
            for (unsigned j = 0; j < count; ++j)
            {
                const auto *e = rectangles[j];
                const auto in_x = unsigned(e[0].x <= q.x) & unsigned(q.x < e[1].x);
                const auto in_y = unsigned(q.begin - e->begin < e->end_or_answer - e->begin);
                sum += e->weight & -std::uint64_t{in_x & in_y};
            }
            auto &answer = result[q.end_or_answer];
            answer = std::bit_cast<std::int64_t>(std::bit_cast<std::uint64_t>(answer) + sum);
        }
    };
    // 初期分を含めて追加が少なければ、横座標の整列と木の構築も不要。
    if ((events.size() - queries) / 2 <= sparse_limit)
    {
        direct(0, events.size());
        return result;
    }

    // 標準経路は4要素ずつ、AVX2では一度に複数のベクトルを読んで段数を減らす。
    // 32ビット添字では4分木でも高々16段。
#if !defined(SIRKIT_DISABLE_SIMD) && (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    // 更新が照会の2倍以上なら、1段で読む量よりも更新の段数を優先する。
    const bool wide = (events.size() - queries) / 2 >= 2 * queries;
    const unsigned shift = use_avx2 ? (wide ? 4 : 3) : 2;
#else
    constexpr unsigned shift = 2;
#endif
    const auto fanout = std::size_t{1} << shift;
    std::size_t offsets[16], storage = 0, levels = 0;
    for (auto width = size; width != 0; width >>= shift)
    {
        offsets[levels++] = storage;
        storage += (width + fanout) & ~(fanout - 1);
    }
    std::vector<std::uint64_t> tree(storage + 7);
    // 各段の先頭を64バイト境界にそろえる。
    const auto pad = (0 - reinterpret_cast<std::uintptr_t>(tree.data()) / sizeof(std::uint64_t)) & 7;
    std::uint64_t *layers[16];
    for (std::size_t j = 0; j < levels; ++j)
    {
        layers[j] = tree.data() + pad + offsets[j];
    }
    const auto add = [&](const Event &event, std::uint64_t delta)
    {
        auto a = event.begin, b = event.end_or_answer;
        auto **layer = layers;
        do
        {
            auto *p = *layer++;
            p[a] += delta;
            p[b] -= delta;
            a >>= shift;
            b >>= shift;
        } while (a != b);
    };
#if !defined(SIRKIT_DISABLE_SIMD) && (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    const auto get_avx2 = [&]<unsigned Bits>(std::size_t end) __attribute__((target("avx2")))
    {
        constexpr unsigned width = 1u << Bits;
        // 先頭から端数だけ残す。最後の要素は次の段で数える。
        alignas(32) static constexpr auto masks = []
        {
            std::array<std::array<std::int64_t, width>, width> table{};
            for (unsigned i = 0; i < width; ++i)
            {
                std::fill_n(table[i].begin(), i, -1);
            }
            return table;
        }();
        auto sum = _mm256_setzero_si256();
        for (std::size_t j = 0; j < levels; ++j)
        {
            const auto *p = layers[j] + (end & ~std::size_t{width - 1});
            const auto *mask = masks[end & (width - 1)].data();
            for (unsigned k = 0; k < width; k += 4)
            {
                const auto v = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(p + k));
                const auto m = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(mask + k));
                sum = _mm256_add_epi64(sum, _mm256_and_si256(v, m));
            }
            end >>= Bits;
        }
        alignas(32) std::uint64_t lanes[4];
        _mm256_store_si256(reinterpret_cast<__m256i *>(lanes), sum);
        return lanes[0] + lanes[1] + lanes[2] + lanes[3];
    };
#endif
    const auto get = [&](std::size_t index)
    {
        if (size == 1)
        {
            return layers[0][0];
        }
#if !defined(SIRKIT_DISABLE_SIMD) && (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
        if (use_avx2)
        {
            return wide ? get_avx2.template operator()<4>(index + 1) : get_avx2.template operator()<3>(index + 1);
        }
#endif
        std::uint64_t value = 0;
        auto end = index + 1;
        for (std::size_t j = 0; j < levels; ++j)
        {
            const auto *p = layers[j] + (end & ~std::size_t{3});
            const auto len = end & 3;
            value += p[0] & -std::uint64_t{len != 0};
            value += p[1] & -std::uint64_t{len >= 2};
            value += p[2] & -std::uint64_t{len == 3};
            end >>= 2;
        }
        return value;
    };

    // 照会点の範囲に入る左右の辺で x 軸を最大8帯に分けられる場合、
    // 同じ帯の点はどの長方形に対しても x 方向の内外が一致する。
    constexpr unsigned max_bands = 8;
    std::int64_t cuts[max_bands]{xmin};
    unsigned bands = 1;
    for (const auto &event : events)
    {
        if (event.weight == 0 || event.x <= xmin || event.x > xmax)
        {
            continue;
        }
        if (std::find(cuts, cuts + bands, event.x) == cuts + bands)
        {
            if (bands == max_bands)
            {
                ++bands;
                break;
            }
            cuts[bands++] = event.x;
        }
    }
    if (bands <= max_bands)
    {
        std::sort(cuts, cuts + bands);
        for (unsigned k = 0; k < bands; ++k)
        {
            if (k != 0)
            {
                std::fill(tree.begin(), tree.end(), 0);
            }
            const auto x = cuts[k];
            for (std::size_t i = 0; i < events.size(); ++i)
            {
                const auto &event = events[i];
                if (event.weight != 0)
                {
                    const auto right = events[++i].x;
                    if (event.x <= x && x < right)
                    {
                        add(event, event.weight);
                    }
                }
                else if (event.x >= x && (k + 1 == bands || event.x < cuts[k + 1]))
                {
                    result[event.end_or_answer] = std::bit_cast<std::int64_t>(get(event.begin));
                }
            }
        }
        return result;
    }

    // 最初の照会以前の辺が多ければ、1回の走査で全照会に反映する。
    while (events[initial_events].weight != 0)
    {
        initial_events += 2;
    }
    if (initial_events < events.size() / 4)
    {
        initial_events = 0;
    }
    // 同じ x なら過去の辺が照会より先に来る。
    order.resize(events.size());
    scratch.resize(events.size());
    sort_ids(order, scratch, [&](Index id) { return events[id].x; });

    // ids は時刻 [left,right) のイベントを x 順に保持する。
    const auto divide = [&](auto &&self, Index *ids, Index *buffer, std::size_t left, std::size_t right) -> void
    {
        const bool root = left == 0 && initial_events != 0;
        auto middle = root ? initial_events : left + (right - left) / 2;
        if (!root)
        {
            // 最初と最後の照会番号から、区間内の照会数と追加数を求める。
            // 最後の照会より後の辺はこの区間内では使わない。
            auto first = left, last = right;
            while (first < last && events[first].weight != 0)
            {
                first += 2;
            }
            if (first == last)
            {
                return;
            }
            while (events[last - 1].weight != 0)
            {
                last -= 2;
            }
            const auto points = events[last - 1].end_or_answer - events[first].end_or_answer + 1;
            const auto rectangles = (last - left - points) / 2;
            if (rectangles == 0)
            {
                return;
            }
            if (last - left <= 2 * max_rectangles || rectangles <= sparse_limit)
            {
                direct(left, last);
                return;
            }

            // 先頭の照会だけの部分を除き、中央に近い「追加→照会」の境を選ぶ。
            auto begin = left;
            while (events[begin].weight == 0)
            {
                ++begin;
            }
            const auto length = last - begin;
            middle = begin + length / 2;
            auto cut = middle;
            if (events[cut].weight != 0)
            {
                while (events[cut].weight != 0)
                {
                    ++cut;
                }
            }
            else
            {
                while (events[cut - 1].weight == 0)
                {
                    --cut;
                }
            }
            // 一括追加の後に照会だけが続くなら、この分割だけで内部の寄与が確定する。
            const bool single_batch = cut - begin == 2 * rectangles &&
                                      events[cut].end_or_answer - events[first].end_or_answer == begin - left;
            if (single_batch || (cut - begin >= length / 4 && last - cut >= length / 4))
            {
                middle = cut;
            }
            else
            {
                // 偏る場合は中央で分け、左右の辺が別々にならないよう補正する。
                auto j = middle;
                while (j > begin && events[j - 1].weight != 0)
                {
                    --j;
                }
                middle += (middle - j) & 1;
            }
        }
        auto before = buffer;
        auto after = buffer + (middle - left);
        for (std::size_t j = 0; j < right - left; ++j)
        {
#if defined(__GNUC__) || defined(__clang__)
            if (j + 16 < right - left)
            {
                __builtin_prefetch(&events[ids[j + 16]]);
            }
#endif
            const auto id = ids[j];
            const auto &event = events[id];
            const bool early = id < middle;
            *(early ? before : after) = id;
            before += early;
            after += !early;
            if (early)
            {
                if (event.weight != 0)
                {
                    add(event, event.weight);
                }
            }
            else if (event.weight == 0)
            {
                auto &answer = result[event.end_or_answer];
                answer = std::bit_cast<std::int64_t>(std::bit_cast<std::uint64_t>(answer) + get(event.begin));
            }
        }
        // 小区間ごとに木全体を消すと二乗時間になるため、疎な場合は逆更新する。
        if (middle - left >= tree.size() / 128)
        {
            std::fill(tree.begin(), tree.end(), 0);
        }
        else
        {
            for (auto it = buffer; it != before; ++it)
            {
                const auto &event = events[*it];
                if (event.weight != 0)
                {
                    add(event, std::uint64_t{0} - event.weight);
                }
            }
        }
        if (!root)
        {
            self(self, buffer, ids, left, middle);
        }
        self(self, before, ids + (middle - left), middle, right);
    };
    divide(divide, order.data(), scratch.data(), 0, events.size());
    return result;
}
