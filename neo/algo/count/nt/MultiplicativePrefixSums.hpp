#pragma once
// 乗法的関数の累積和と、素数の上の重みの累積和を、商の列 Q_n = { ⌊n/i⌋ } の上で求める。
//   MultiplicativePrefixSums s(n);        // n >= 1。√n 以下の素数を O(√n log log n) で求める
//   s.n()、s.size()                       // n と、Q_n の要素の数
//   s.quotient(j)                         // Q_n を昇順に並べた j 番目 (0 始まり)
//   s.index_of(x)                         // x が Q_n にあればその添字、なければ nullopt
//   s.prime_counts()                      // 各 x ∈ Q_n 以下の素数の個数 (昇順の vector<u64>)
//   s.prime_prefix_sums(weight, prefix)   // 各 x ∈ Q_n で Σ_{p ≤ x} weight(p)。weight は完全乗法的で、prefix(x) = Σ_{i ≤ x} weight(i)
//   s.prefix_sums(prime_sums, prime_power)  // f(1) = 1 の乗法的な f の、各 x ∈ Q_n での Σ_{i ≤ x} f(i)
//   s.prefix_sum(prime_sums, prime_power)   // 同じ f の Σ_{i ≤ n} f(i) を 1 つだけ返す
// prime_sums は各 x ∈ Q_n 以下の素数での f の和 (昇順)、prime_power(p, e) は f(p^e)。値の型 T は +、-、* と T{1} を持つこと
// (素数の個数と和の 2 本は、下の PrimePowerSums<T, 2> で 1 回の篩にまとめられる)。集計はどれも O(n^{3/4} / log n)、作業領域は O(√n)。
// reinsirk の sirkit-cpp-library の Math/Multiplicative_Prefix_Sums.cpp (CC0-1.0、
// https://github.com/reinsirk/sirkit-cpp-library) の写し。Library Checker の sum_of_multiplicative_function_large の
// 426913 (2026-12-24、1355 ms) が使う。方式は Lucy の篩と簡略化した min_25 の篩 (https://atcoder.jp/contests/abc370/editorial/10906)
// で、小さい素因数を切り離して総和を求める (https://judge.yosupo.jp/submission/420132)。
// 変えた所: 名前空間 sirkit を外し、入力の検査を例外から assert にした。√n 以下の素数は enumerate_primes で求め、大きい表には huge page を頼む。
// 元の提出のとおり、gcc ではこのヘッダの中だけ -O3 にする。
// 中のコメントは元のまま英語で、書式も元のまま (整えるのは後に回す)。
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/nt/enumerate_primes.hpp"
#include "neo/base/core/util/populate.hpp"
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("O3")
#endif
class MultiplicativePrefixSums
{
    using u32 = std::uint32_t;
    using u64 = std::uint64_t;

    u64 n_;
    u64 small_;
    u64 large_;
    std::vector<u32> primes_;

    static u64 square_root(u64 value) noexcept
    {
        u64 upper = u64{1} << ((std::bit_width(value) + 1) / 2);
        for (u64 next = (upper + value / upper) / 2; next < upper; next = (upper + value / upper) / 2)
        {
            upper = next;
        }
        return upper;
    }

    [[nodiscard]] u64 coordinate(u64 index) const noexcept
    {
        return index < small_ ? index + 1 : n_ / (size() - index);
    }

    // Tables of about sqrt(n) values. Ask for huge pages before touching them.
    template <class T>
    static std::vector<T> table(std::size_t length)
    {
        std::vector<T> values;
        values.reserve(length);
        populate_internal::advise_huge(values.data(), length * sizeof(T));
        values.resize(length);
        return values;
    }

    void check_prime_table_size(std::size_t length) const
    {
        assert(length == size());
        (void)length;
    }

    template <class T>
    static T difference(const T &a, const T &b)
    {
        return static_cast<T>(a - b);
    }

    template <class T>
    static T multiply(const T &a, const T &b)
    {
        // Promote narrow unsigned integers to unsigned arithmetic before
        // multiplication. The default promotion to int can overflow.
        if constexpr (std::is_unsigned_v<T> && sizeof(T) < sizeof(unsigned))
        {
            return static_cast<T>(static_cast<unsigned>(a) * static_cast<unsigned>(b));
        }
        else
        {
            return a * b;
        }
    }

    template <class T>
    static void add(T &target, const T &amount)
    {
        if constexpr (requires { target += amount; })
        {
            target += amount;
        }
        else
        {
            target -= difference(T{}, amount);
        }
    }

    template <bool Remove, class T>
    static void adjust(T &target, const T &amount)
    {
        if constexpr (Remove)
        {
            target -= amount;
        }
        else
        {
            add(target, amount);
        }
    }

    // In these loops the divisor is fixed and >= 2, and x=floor(n/q)
    // with q >= 2. Rounding up adds less than 1/divisor to x/divisor:
    // x < 2^63 and 2^shift < divisor <= 2^(shift+1).
    class FixedDivisor
    {
#if defined(__SIZEOF_INT128__) && !defined(SIRKIT_FORCE_STANDARD_ARITHMETIC)
        unsigned shift_;
        u64 multiplier_;

    public:
        explicit FixedDivisor(u64 divisor) noexcept
            : shift_(static_cast<unsigned>(std::bit_width(divisor - 1) - 1)),
              multiplier_(static_cast<u64>(((__uint128_t{1} << (64 + shift_)) - 1) / divisor) + 1)
        {
        }

        u64 operator()(u64 x) const noexcept
        {
            return static_cast<u64>((static_cast<__uint128_t>(x) * multiplier_) >> 64) >> shift_;
        }
#else
        u64 divisor_;

    public:
        explicit FixedDivisor(u64 divisor) noexcept : divisor_(divisor)
        {
        }

        u64 operator()(u64 x) const noexcept
        {
            return x / divisor_;
        }
#endif
    };

    [[nodiscard]] std::size_t split_index() const
    {
        // Once p > floor(sqrt(small_)), p^4 > n. Keeping a few
        // more small primes reduces the number of triples to evaluate.
        const auto cutoff = 3 * square_root(small_) / 2;
        return static_cast<std::size_t>(std::upper_bound(primes_.begin(), primes_.end(), cutoff) - primes_.begin());
    }

    template <bool Remove, class T, class Power>
    void large_primes(std::span<const T> low, std::span<T> high, const std::vector<T> &weights,
                      std::size_t first, const Power &power) const
    {
        // Here small_ >= 32 and the cutoff is <= small_/2.
        // Bertrand's postulate ensures at least one larger prime.
        struct Row
        {
            u64 p;
            u64 dividend;
            T first;
            T second;
        };
        std::vector<Row> rows;
        rows.reserve(primes_.size() - first);
        for (auto i = first; i < primes_.size(); ++i)
        {
            const u64 p = primes_[i];
            rows.push_back({p, n_ / p, weights[i], power(p, 2, weights[i], weights[i])});
        }

        // Pairs p<=q<=small_. Bucket short q ranges by their last
        // denominator. On the other side there are fewer d than q.
        const auto extent = rows.front().dividend / rows.front().p;
        const auto bound = square_root(rows.front().dividend);
        std::vector<u64> quotient(bound + 1);
        for (u64 d = 2; d <= bound; ++d)
        {
            quotient[d] = n_ / d;
        }
        std::vector<T> pairs(extent + 1), tail(bound + 1);
        for (std::size_t i = 0; i < rows.size(); ++i)
        {
            const auto &row = rows[i];
            const FixedDivisor divide(row.p);
            const auto split = 3 * square_root(row.dividend);
            auto j = i + 1;
            for (; j < rows.size() && rows[j].p <= split; ++j)
            {
                const auto &other = rows[j];
                add(pairs[divide(other.dividend)], multiply(row.first, other.first));
            }
            add(pairs[row.dividend / row.p], row.second);
            if (j == rows.size())
            {
                continue;
            }
            const auto full = row.dividend / small_;
            const auto end = row.dividend / rows[j].p;
            add(pairs[full], multiply(row.first, low.back()));
            pairs[end] = difference(pairs[end], multiply(row.first, low[rows[j].p - 2]));
            for (u64 d = full + 1; d <= end; ++d)
            {
                const auto upper = divide(quotient[d]);
                add(tail[d], multiply(row.first, low[upper - 1]));
            }
        }
        T suffix{};
        for (auto d = extent; d != 0; --d)
        {
            add(suffix, pairs[d]);
            pairs[d] = suffix;
        }
        for (u64 d = 1; d <= std::min(bound, extent); ++d)
        {
            add(pairs[d], tail[d]);
        }

        // In a triple with smallest factor p both remaining primes
        // are <= small_. Include q>p, or subtract q<=p from all pairs.
        std::vector<T> triples(extent / rows.front().p + 1);
        const auto limit = std::partition_point(rows.begin(), rows.end(), [&](const Row &row)
                                                {
                                                    return row.p <= bound;
                                                });
        const auto candidates = static_cast<std::size_t>(limit - rows.begin());
        std::vector<T> bias(candidates + 1);
        for (std::size_t i = 0; i < candidates; ++i)
        {
            const auto &row = rows[i];
            bias[i + 1] = difference(bias[i], multiply(row.first, low[row.p - 1]));
            add(bias[i + 1], row.second);
        }
        for (std::size_t i = 0; i < candidates; ++i)
        {
            const auto &row = rows[i];
            const auto end = row.dividend / (row.p * row.p);
            if (end == 0)
            {
                break;
            }
            const T cube = power(row.p, 3, row.first, row.second);
            auto j = static_cast<std::size_t>(std::partition_point(rows.begin(), limit, [&](const Row &x)
                                                                  {
                                                                      return x.p * x.p <= row.dividend;
                                                                  }) - rows.begin());
            for (u64 d = 1; d <= end; ++d)
            {
                const auto v = row.dividend / d;
                while (rows[j - 1].p * rows[j - 1].p > v)
                {
                    --j;
                }
                const auto start = i + 1;
                const bool exclude = start < j - start;
                const auto lo = exclude ? 0 : start;
                const auto hi = exclude ? start : j;
                T selected = difference(bias[hi], bias[lo]);
                const FixedDivisor divide(d * row.p);
                for (auto k = lo; k < hi; ++k)
                {
                    const auto &q = rows[k];
                    add(selected, multiply(q.first, low[divide(q.dividend) - 1]));
                }
                if (exclude)
                {
                    selected = difference(pairs[d * row.p], selected);
                }
                add(triples[d], multiply(row.first, selected));
                add(triples[d], multiply(row.second, difference(low[v / row.p - 1], low[row.p - 1])));
                add(triples[d], cube);
            }
        }

        // Pairs with q>small_ use the prime sum at d*p. Visit the
        // source before removing, or after restoring, the target.
        for (u64 step = 1; step <= extent; ++step)
        {
            const auto d = Remove ? extent + 1 - step : step;
            auto value = pairs[d];
            if (d < triples.size())
            {
                add(value, triples[d]);
            }
            const auto max_prime = large_ / d;
            for (const auto &row : rows)
            {
                if (row.p > max_prime)
                {
                    break;
                }
                add(value, multiply(row.first, difference(high[large_ - d * row.p], low.back())));
            }
            adjust<Remove>(high[large_ - d], value);
        }
    }

    // An endpoint at r contributes to d=1..r. During a prime step,
    // queries are in increasing order q=m,2m,... . Cross whole blocks
    // once and compute only the unfinished part for each query.
    template <class T>
    struct Endpoints
    {
        static constexpr u64 kWidth = 8;
        static constexpr u64 kLookahead = 16;
        std::vector<T> cells;
        std::vector<T> blocks;
        std::vector<T> groups;
        T sum{};

        explicit Endpoints(u64 length)
            : cells(table<T>(length + 1)), blocks(length / kWidth + 1), groups(length / (kWidth * kWidth) + 1)
        {
        }

        void append(u64 last, const T &term)
        {
            add(sum, term);
            add(cells[last], term);
            add(blocks[last / kWidth], term);
            add(groups[last / (kWidth * kWidth)], term);
        }

        template <class Visit>
        void scan(u64 stride, u64 count, const Visit &visit) const
        {
            T remaining = sum;
            u64 index = 0;
            for (u64 d = 1, q = stride; d <= count; ++d, q += stride)
            {
#if defined(__GNUC__) || defined(__clang__)
                if (d + kLookahead <= count)
                {
                    const auto ahead = q + stride * kLookahead;
                    __builtin_prefetch(cells.data() + ahead);
                    __builtin_prefetch(blocks.data() + ahead / kWidth);
                }
#endif
                T suffix{};
                if (stride < kWidth)
                {
                    for (; index < q; ++index)
                    {
                        remaining = difference(remaining, cells[index]);
                    }
                    suffix = remaining;
                }
                else if (stride < kWidth * kWidth)
                {
                    for (; index < q / kWidth; ++index)
                    {
                        remaining = difference(remaining, blocks[index]);
                    }
                    suffix = remaining;
                    for (u64 k = index * kWidth; k < q; ++k)
                    {
                        suffix = difference(suffix, cells[k]);
                    }
                }
                else
                {
                    for (; index < q / (kWidth * kWidth); ++index)
                    {
                        remaining = difference(remaining, groups[index]);
                    }
                    suffix = remaining;
                    for (u64 k = index * kWidth; k < q / kWidth; ++k)
                    {
                        suffix = difference(suffix, blocks[k]);
                    }
                    for (u64 k = q / kWidth * kWidth; k < q; ++k)
                    {
                        suffix = difference(suffix, cells[k]);
                    }
                }
                visit(d, q, suffix);
            }
        }
    };

    // Enumerate composites <=small_ with first prime primes_[i].
    // A prime is given its entire exponent before a larger one is chosen.
    template <class T, class Power, class Emit>
    void enumerate(std::size_t i, u64 x, const T &weight, const std::vector<T> &weights,
                   const Power &power, const Emit &emit) const
    {
        const auto limit = x == 1 ? i + 1
                                  : static_cast<std::size_t>(std::upper_bound(primes_.begin(), primes_.end(), small_ / x) - primes_.begin());
        for (; i < limit; ++i)
        {
            const u64 p = primes_[i];
            auto t = x * p;
            T f = weights[i];
            for (unsigned e = 1;;)
            {
                const auto term = multiply(weight, f);
                if (x > 1 || e > 1)
                {
                    emit(static_cast<u32>(t), term);
                }
                if (t * p > small_)
                {
                    break;
                }
                enumerate(i + 1, t, term, weights, power, emit);
                f = power(p, ++e, weights[i], f);
                t *= p;
            }
        }
    }

    template <bool Remove, class T, class Power>
    std::vector<T> small_primes(std::span<const T> low, std::span<T> high, const std::vector<T> &weights,
                                std::size_t begin, std::size_t end, const Power &power, T first_total = T{}) const
    {
        struct Product
        {
            u32 number;
            T weight;
        };
        std::vector<Product> products;
        products.reserve(small_ / std::clamp<std::size_t>(begin + 2, 3, 8));
        std::vector<std::size_t> length(end + 1);
        std::vector<T> sums(end + 1);
        sums[end] = low.back();
        // A cofactor can use the current prime during removal only.
        // The composites with first prime primes_[begin] are only
        // needed once. Emit them at the point of use in either order.
        constexpr std::size_t skip = static_cast<std::size_t>(!Remove);
        for (auto i = end; i > begin + 1;)
        {
            --i;
            sums[i] = sums[i + 1];
            enumerate(i, 1, T{1}, weights, power, [&](u32 number, const T &term)
                      {
                          products.push_back({number, term});
                          add(sums[i], term);
                      });
            length[i] = products.size();
        }

        if constexpr (Remove)
        {
            length[begin] = products.size();
            sums[begin] = first_total;
        }

        Endpoints<T> endpoints(small_);
        std::vector<T> extra;
        for (std::size_t step = 0; step < end - begin; ++step)
        {
            const auto i = Remove ? begin + step : end - step - 1;
            const u64 p = primes_[i];
            const auto active = length[i + skip];
            const T before = sums[i + skip];
            std::array<T, 64> powers;
            std::array<u64, 64> divisors;
            unsigned count = 1;
            powers[1] = weights[i];
            divisors[1] = p;
            if constexpr (!Remove)
            {
                while (divisors[count] <= n_ / p)
                {
                    divisors[count + 1] = divisors[count] * p;
                    powers[count + 1] = power(p, count + 1, weights[i], powers[count]);
                    ++count;
                }
                --count;
                extra.assign(large_ / (p * p) + 1, T{});
            }

            // Cofactors >small_ use the old value at d*p^e. Buffer
            // e>=2 until the last scan so all powers see the same row.
            for (unsigned e = count; e != 0; --e)
            {
                const auto m = divisors[e];
                if constexpr (Remove)
                {
                    // No endpoint contributions exist before the first
                    // prime. The only exponent during removal is one.
                    if (i == begin)
                    {
                        for (u64 d = 1; d <= large_ / m; ++d)
                        {
                            high[large_ - d] -= multiply(powers[1], difference(high[large_ - d * m], before));
                        }
                        break;
                    }
                }
                endpoints.scan(m, large_ / m, [&](u64 d, u64 q, const T &suffix)
                               {
#if defined(__GNUC__) || defined(__clang__)
                                   const auto ahead = q + m * Endpoints<T>::kLookahead;
                                   if (ahead <= large_)
                                   {
                                       __builtin_prefetch(high.data() + (large_ - ahead));
                                   }
#endif
                                   T source = high[large_ - q];
                                   adjust<Remove>(source, suffix);
                                   const auto term = multiply(powers[e], difference(source, before));
                                   if constexpr (Remove)
                                   {
                                       high[large_ - d] -= term;
                                   }
                                   else if (e > 1)
                                   {
                                       add(extra[d], term);
                                   }
                                   else
                                   {
                                       add(high[large_ - d], term);
                                       if (d < extra.size())
                                       {
                                           add(high[large_ - d], extra[d]);
                                       }
                                   }
                               });
            }

            // For smaller cofactors, all d through floor(n/(p^e*t))
            // get the same product. Group long prime ranges by d.
            for (unsigned e = 1; e <= count; ++e)
            {
                const u64 numerator = n_ / divisors[e];
                const auto f = powers[e];
                if constexpr (!Remove)
                {
                    endpoints.append(std::min(large_, numerator / p), powers[e + 1]);
                }
                for (std::size_t k = 0; k < active; ++k)
                {
                    const auto &z = products[k];
                    if (z.number <= numerator)
                    {
                        endpoints.append(std::min(large_, numerator / z.number), multiply(f, z.weight));
                    }
                }
                if constexpr (Remove)
                {
                    if (i == begin)
                    {
                        enumerate(i, 1, f, weights, power, [&](u32 number, const T &term)
                                  {
                                      endpoints.append(std::min(large_, numerator / number), term);
                                  });
                    }
                }
                const auto split = std::min(numerator, 3 * square_root(numerator));
                auto k = i + skip;
                for (; k < primes_.size() && primes_[k] <= split; ++k)
                {
                    endpoints.append(std::min(large_, numerator / primes_[k]), multiply(f, weights[k]));
                }
                if (k == primes_.size() || primes_[k] > numerator)
                {
                    continue;
                }
                const auto full = numerator / small_;
                if (full != 0)
                {
                    endpoints.append(full, multiply(f, low.back()));
                }
                const auto last = numerator / primes_[k];
                endpoints.append(last, difference(T{}, multiply(f, low[primes_[k] - 2])));
                for (u64 d = full + 1; d <= last; ++d)
                {
                    adjust<Remove>(high[large_ - d], multiply(f, low[numerator / d - 1]));
                }
            }
        }
        T running{};
        for (auto d = large_; d != 0; --d)
        {
            add(running, endpoints.cells[d]);
            adjust<Remove>(high[large_ - d], running);
        }
        if constexpr (!Remove)
        {
            // Reuse the endpoint buffer for the low cofactor sums.
            auto &result = endpoints.cells;
            std::fill(result.begin(), result.end(), T{});
            for (const auto &z : products)
            {
                result[z.number] = z.weight;
            }
            if (begin < end)
            {
                enumerate(begin, 1, T{1}, weights, power, [&](u32 number, const T &term)
                          {
                              result[number] = term;
                          });
            }
            running = T{};
            for (u64 t = 1; t <= small_; ++t)
            {
                add(running, result[t]);
                result[t] = low[t - 1];
                add(result[t], running);
            }
            return std::move(result);
        }
        else
        {
            return {};
        }
    }

    // For the smallest primes, convolve the old table G with p^e.
    // This avoids repeatedly scanning the many admissible cofactors.
    template <class T, class PrimePower>
    void restore_prime(std::span<T> low, std::span<T> high, std::span<T> scratch,
                       u64 p, const PrimePower &power) const
    {
        std::array<T, 64> powers;
        std::array<u64, 64> divisors;
        divisors[0] = 1;
        unsigned count = 0;
        while (divisors[count] <= n_ / p)
        {
            divisors[count + 1] = divisors[count] * p;
            powers[count + 1] = power(p, count + 1);
            ++count;
        }

        // floor(n/(d*p^e)) > small_. Read before overwriting.
        for (u64 d = 1; d <= large_; ++d)
        {
            auto &value = high[large_ - d];
            unsigned e = 1;
            for (u64 q = d * p; q <= large_; q *= p, ++e)
            {
                add(value, multiply(powers[e], high[large_ - q]));
            }
        }

        // For smaller quotients use G directly at short denominators.
        // For d>mid, a cofactor t contributes through floor(z/t).
        // Every even t has zero weight before restoring the prime 2.
        std::fill_n(scratch.begin(), large_, T{});
        for (unsigned e = 1; e <= count; ++e)
        {
            const auto z = n_ / divisors[e];
            // sqrt(z) < large_ because z <= n_/2 and small_ >= 32.
            const auto mid = square_root(z);
            for (u64 d = large_ / divisors[e] + 1; d <= mid; ++d)
            {
                add(high[large_ - d], multiply(powers[e], low[z / d]));
            }
            const auto upper = z / (mid + 1);
            const auto full = z / large_;
            add(scratch[large_ - 1], multiply(powers[e], low[full]));
            for (auto t = (full + 1) | 1; t <= upper; t += 2)
            {
                const auto term = multiply(powers[e], difference(low[t], low[t - 1]));
                add(scratch[z / t - 1], term);
            }
            scratch[mid - 1] = difference(scratch[mid - 1], multiply(powers[e], low[upper]));
        }
        T correction{};
        for (auto d = large_; d != 0; --d)
        {
            add(correction, scratch[d - 1]);
            add(high[large_ - d], correction);
        }

        // Low values use the unique decomposition into a prime power
        // and a cofactor with strictly larger prime factors.
        for (u64 t = 1; t <= small_; ++t)
        {
            scratch[t - 1] = difference(low[t], low[t - 1]);
        }
        for (unsigned e = 1; e <= count; ++e)
        {
            const auto end = small_ / divisors[e];
            for (u64 t = 1; t <= end; t += 2)
            {
                const auto term = multiply(powers[e], difference(low[t], low[t - 1]));
                add(scratch[divisors[e] * t - 1], term);
            }
        }
        T running{};
        for (u64 t = 1; t <= small_; ++t)
        {
            add(running, scratch[t - 1]);
            low[t] = running;
        }
    }

    // For n below 1025^2 the product of any dividend and any low
    // divisor fits in 32 bits. Round the reciprocal up once.
    static constexpr u64 kDenseLimit = 1024;
    static constexpr u64 kShortRoot = 32;

    static constexpr auto kInverse = []
    {
        std::array<u64, kDenseLimit + 1> table{};
        for (u64 i = 1; i < table.size(); ++i)
        {
            table[i] = ((u64{1} << 32) + i - 1) / i;
        }
        return table;
    }();

    // For n < 32^2 the exponent is at most 9. Direct restoration avoids the
    // product lists. When v stays above small_, q tracks its denominator.
    template <class T, class PrimePower>
    void dense_sums(std::vector<T> &values, const PrimePower &power) const
    {
        const auto total = size();
        for (auto it = primes_.rbegin(); it != primes_.rend(); ++it)
        {
            const u64 p = *it;
            const auto divide = [factor = kInverse[p]](u64 x)
            {
                return x * factor >> 32;
            };
            const auto lower = values[p - 1];
            std::array<T, std::bit_width(kShortRoot * kShortRoot - 1)> powers;
            powers[1] = difference(lower, values[p - 2]);
            unsigned count = 1;
            for (u64 x = p * p; x <= n_; x *= p)
            {
                ++count;
                powers[count] = power(p, count);
            }
            const auto end = p * p <= small_ ? total + 1 - p * p : divide(divide(n_));
            for (u64 d = 1; d <= end; ++d)
            {
                auto v = d <= large_ ? n_ * kInverse[d] >> 32 : total + 1 - d;
                auto q = d;
                unsigned e = 1;
                do
                {
                    v = divide(v);
                    q *= p;
                    const auto source = v <= small_ ? v - 1 : total - q;
                    add(values[total - d], multiply(powers[e], difference(values[source], lower)));
                    ++e;
                    add(values[total - d], powers[e]);
                } while (v >= p * p);
            }
        }
        for (auto &value : values)
        {
            add(value, T{1});
        }
    }

    template <class T, class Weight>
    void dense_primes(std::vector<T> &values, const Weight &weight) const
    {
        const auto total = size();
        for (const auto p : primes_)
        {
            const T lower = values[p - 2];
            const T w = weight(u64{p});
            const auto numerator = n_ * kInverse[p] >> 32;
            const auto middle = large_ * kInverse[p] >> 32;
            const auto end = std::min(large_, numerator * kInverse[p] >> 32);
            for (u64 d = 1; d <= middle; ++d)
            {
                values[total - d] -= multiply(w, difference(values[total - d * p], lower));
            }
            for (u64 d = middle + 1; d <= end; ++d)
            {
                const auto t = numerator * kInverse[d] >> 32;
                values[total - d] -= multiply(w, difference(values[t - 1], lower));
            }
            auto remaining = small_;
            for (u64 x = small_ * kInverse[p] >> 32; x >= p; --x)
            {
                const auto term = multiply(w, difference(values[x - 1], lower));
                for (; remaining >= x * p; --remaining)
                {
                    values[remaining - 1] -= term;
                }
            }
        }
    }

    // For n below 4097^2, x*p < 2^38 and x*ceil(2^38/p) fits in u64.
    // Stop the recursion at p^3 > x; then only pairs p*q remain.
    template <class T, class PrimePower>
    T direct_sum(const std::vector<T> &sums, const PrimePower &power) const
    {
        struct Row
        {
            u32 p;
            u32 square;
            T first;
            T second;
            T prefix;
            T bias;
            u64 inverse;
        };
        std::vector<Row> rows;
        rows.reserve(primes_.size() + 1);
        rows.push_back({0, 0, T{}, T{}, T{}, T{}, 0});
        for (const auto p : primes_)
        {
            const T prefix = sums[p - 1];
            const auto first = difference(prefix, sums[p - 2]);
            const T second = power(u64{p}, 2u);
            auto bias = rows.back().bias;
            add(bias, difference(second, multiply(first, prefix)));
            rows.push_back({p, p * p, first, second, prefix, bias, ((u64{1} << 38) + p - 1) / p});
        }
        const auto lookup = [&](u32 d, u32 x)
        {
            return sums[d <= large_ ? size() - d : x - 1];
        };
        const auto recurse = [&](auto &&self, u32 d, u32 x, std::size_t first) -> T
        {
            T answer = difference(lookup(d, x), rows[first - 1].prefix);
            auto i = first;
            for (; i < rows.size(); ++i)
            {
                const auto &row = rows[i];
                auto q = static_cast<u32>(x * row.inverse >> 38);
                if (q < row.square)
                {
                    break;
                }
                auto divisor = d * row.p;
                add(answer, multiply(row.first, self(self, divisor, q, i + 1)));
                add(answer, row.second);
                T f = row.second;
                for (unsigned e = 3;; ++e)
                {
                    q = static_cast<u32>(q * row.inverse >> 38);
                    divisor *= row.p;
                    const T next = power(u64{row.p}, e);
                    const T part = q < row.square ? difference(lookup(divisor, q), row.prefix) : self(self, divisor, q, i + 1);
                    add(answer, multiply(f, part));
                    add(answer, next);
                    if (q < row.square)
                    {
                        break;
                    }
                    f = next;
                }
            }
            const auto start = i;
            for (; i < rows.size() && rows[i].square <= x && d * rows[i].p <= large_; ++i)
            {
                add(answer, multiply(rows[i].first, sums[size() - d * rows[i].p]));
            }
            for (; i < rows.size() && rows[i].square <= x; ++i)
            {
                add(answer, multiply(rows[i].first, sums[(x * rows[i].inverse >> 38) - 1]));
            }
            add(answer, difference(rows[i - 1].bias, rows[start - 1].bias));
            return answer;
        };
        T answer{1};
        add(answer, recurse(recurse, 1, static_cast<u32>(n_), 1));
        return answer;
    }

    template <class T, class PrimePower>
    std::vector<T> restore(std::span<const T> low, std::span<T> high, std::size_t begin, const PrimePower &power) const
    {
        std::vector<T> weights;
        weights.reserve(primes_.size());
        for (const auto p : primes_)
        {
            weights.push_back(difference(low[p - 1], low[p - 2]));
        }
        const auto split = split_index();
        const auto next = [&](u64 p, unsigned e, const T &, const T &) -> T
        {
            return power(p, e);
        };
        large_primes<false, T>(low, high, weights, split, next);
        return small_primes<false, T>(low, high, weights, begin, split, next);
    }

public:
    explicit MultiplicativePrefixSums(u64 n) : n_(n)
    {
        assert(n >= 1);
        small_ = square_root(n);
        large_ = n / (small_ + 1);
        if constexpr (sizeof(std::size_t) < sizeof(u64))
        {
            if (size() >= std::numeric_limits<std::size_t>::max())
            {
                throw std::length_error("MultiplicativePrefixSums: table size");
            }
        }
        primes_ = enumerate_primes(static_cast<u32>(small_));
    }

    [[nodiscard]] u64 n() const noexcept
    {
        return n_;
    }

    [[nodiscard]] u64 size() const noexcept
    {
        return small_ + large_;
    }

    [[nodiscard]] u64 quotient(u64 index) const
    {
        assert(index < size());
        return coordinate(index);
    }

    [[nodiscard]] std::optional<u64> index_of(u64 x) const noexcept
    {
        if (x == 0 || x > n_)
        {
            return std::nullopt;
        }
        if (x <= small_)
        {
            return x - 1;
        }
        const auto d = n_ / x;
        if (n_ / d != x)
        {
            return std::nullopt;
        }
        return size() - d;
    }

    template <class Weight, class Prefix>
    [[nodiscard]] auto prime_prefix_sums(const Weight &weight, const Prefix &prefix) const
    {
        using T = std::remove_cvref_t<decltype(prefix(u64{1}))>;
        const auto total = size();
        auto values = table<T>(static_cast<std::size_t>(total));
        if (small_ <= kDenseLimit)
        {
            for (u64 index = 0; index < total; ++index)
            {
                values[index] = difference(prefix(coordinate(index)), T{1});
            }
            dense_primes(values, weight);
            return values;
        }

        std::vector<T> weights;
        weights.reserve(primes_.size());
        T running{};
        u64 next = 1;
        for (const u64 p : primes_)
        {
            for (; next < p; ++next)
            {
                values[next - 1] = running;
            }
            weights.push_back(weight(p));
            add(running, weights.back());
        }
        for (; next <= small_; ++next)
        {
            values[next - 1] = running;
        }

        // Remove even composites before storing odd low cofactors.
        for (u64 d = 1; d <= large_; ++d)
        {
            values[total - d] = difference(prefix(n_ / d), T{1});
        }
        for (u64 d = 1; d <= large_ / 2; ++d)
        {
            values[total - d] -= multiply(weights[0], values[total - 2 * d]);
        }
        for (u64 d = large_ / 2 + 1; d <= large_; ++d)
        {
            values[total - d] -= multiply(weights[0], difference(prefix((n_ / 2) / d), T{1}));
        }
        const auto low = std::span<const T>(values).first(small_);
        const auto high = std::span<T>(values).subspan(small_);
        const auto split = split_index();
        const auto next_power = [](u64, unsigned, const T &first, const T &previous)
        {
            return multiply(first, previous);
        };
        // Compute H(small_) after removing the even composites.
        const auto even = multiply(weights[0], difference(prefix(small_ / 2), T{1}));
        const auto first_total = difference(difference(prefix(small_), T{1}), even);
        small_primes<true, T>(low, high, weights, 1, split, next_power, first_total);
        large_primes<true, T>(low, high, weights, split, next_power);
        return values;
    }

    [[nodiscard]] std::vector<u64> prime_counts() const
    {
        return prime_prefix_sums([](u64)
                                 {
                                     return u64{1};
                                 },
                                 [](u64 x)
                                 {
                                     return x;
                                 });
    }

    template <class T, class PrimePower>
    [[nodiscard]] T prefix_sum(const std::vector<T> &prime_sums, const PrimePower &prime_power) const
    {
        check_prime_table_size(prime_sums.size());
        if (primes_.empty())
        {
            auto sum = prime_sums.back();
            add(sum, T{1});
            return sum;
        }
        if (small_ <= 4096)
        {
            return direct_sum(prime_sums, prime_power);
        }
        const auto source = std::span<const T>(prime_sums);
        const auto suffix = source.subspan(small_);
        return split_sum<T>(source.first(small_), std::vector<T>(suffix.begin(), suffix.end()), prime_power);
    }

    // The same sum when the table is already split: low[j] is at j+1, and
    // high[j] is at floor(n/(large-j)). Requires sqrt(n) > 4096.
    template <class T, class PrimePower>
    [[nodiscard]] T split_sum(std::span<const T> prime_low, std::vector<T> high, const PrimePower &prime_power) const
    {
        const u64 leave = std::min(u64{29}, square_root(square_root(small_)));
        const auto begin = static_cast<std::size_t>(std::upper_bound(primes_.begin(), primes_.end(), leave) - primes_.begin());
        const auto low = restore<T>(prime_low, high, begin, prime_power);

        // Split each integer uniquely into powers of primes <=leave
        // and a cofactor whose prime factors are all larger.
        struct Entry
        {
            u64 divisor;
            T weight;
        };
        std::vector<std::vector<Entry>> rows;
        rows.reserve(begin);
        for (std::size_t i = 0; i < begin; ++i)
        {
            const u64 p = primes_[i];
            auto &row = rows.emplace_back();
            u64 divisor = 1;
            for (unsigned e = 1; divisor <= n_ / p; ++e)
            {
                divisor *= p;
                row.push_back({divisor, prime_power(p, e)});
            }
        }
        const auto combine = [&](auto &&self, u64 d, u64 x, std::size_t first) -> T
        {
            T sum{1};
            if (x > leave)
            {
                add(sum, difference(x <= small_ ? low[x] : high[large_ - d], low[leave]));
            }
            for (auto i = first; i < rows.size() && primes_[i] <= x; ++i)
            {
                for (const auto &entry : rows[i])
                {
                    if (entry.divisor > x)
                    {
                        break;
                    }
                    add(sum, multiply(entry.weight, self(self, d * entry.divisor, x / entry.divisor, i + 1)));
                }
            }
            return sum;
        };
        return combine(combine, 1, n_, 0);
    }

    template <class T, class PrimePower>
    [[nodiscard]] std::vector<T> prefix_sums(std::vector<T> prime_sums, const PrimePower &prime_power) const
    {
        check_prime_table_size(prime_sums.size());
        if (small_ < kShortRoot)
        {
            dense_sums(prime_sums, prime_power);
            return prime_sums;
        }
        // For small_ >= 32 the cutoff is >= 7. Grouping the first four
        // primes avoids the longest cofactor lists.
        constexpr std::size_t begin = 4;
        const auto high = std::span<T>(prime_sums).subspan(small_);
        auto low = restore<T>(std::span<const T>(prime_sums).first(small_), high, begin, prime_power);

        // Keep 1 and the integers with all prime factors above leave.
        const auto leave = primes_[begin - 1];
        const auto base = difference(T{1}, low[leave]);
        std::fill_n(low.begin() + 1, leave, T{1});
        for (u64 t = leave + 1; t <= small_; ++t)
        {
            add(low[t], base);
        }
        for (auto &value : high)
        {
            add(value, base);
        }
        for (auto i = begin; i != 0; --i)
        {
            restore_prime<T>(low, high, std::span<T>(prime_sums).first(small_), primes_[i - 1], prime_power);
        }
        std::copy_n(low.begin() + 1, small_, prime_sums.begin());
        return prime_sums;
    }
};

// 続いた ND 個の次数の素数の累乗和をまとめて求めるときの値の型 (NeoLibrary で足した)。
// prime_prefix_sums の weight に (p^a, p^{a+1}, …)、prefix にその和を渡す。a = 0、ND = 2 なら素数の個数と和。
// 重みの先頭が 1 なら、その成分の掛け算を省く (元の提出の PrimeSums と同じ工夫で、CI の x64 で n = 10^13 が 2 割ほど速くなった)。
// ZMod で ND が 2 か 4 なら、足し引きを 1 つのベクタでまとめて計算する。
// クラスと同じ最適化の設定で定義して、gcc でもインライン展開されるようにする。
template <class T, std::size_t ND> struct PrimePowerSums {
 std::array<T, ND> v;
 PrimePowerSums()= default;
 PrimePowerSums(const std::array<T, ND>& a): v(a) {}
 explicit PrimePowerSums(std::uint64_t x) { v.fill(T(x)); }
private:
 static constexpr bool VEC= is_zmod_v<T> && (ND == 2 || ND == 4);
 using Lanes [[gnu::vector_size(ND == 4 ? 16 : 8)]]= std::uint32_t;
 // ZMod の値は法の 2 倍未満なので、足してはみ出した分と、引いて負になった分は、小さいほうを選べば直る。
 template <bool ADD> void merge(const PrimePowerSums& o) {
  if constexpr(VEC) {
   Lanes x, y;
   std::memcpy(&x, v.data(), sizeof x), std::memcpy(&y, o.v.data(), sizeof y);
   const std::uint32_t m= 2 * T::mod();
   x= ADD ? x + y : x - y, y= ADD ? x - m : x + m;
   x= x < y ? x : y;
   std::memcpy(static_cast<void*>(v.data()), &x, sizeof x);
  } else
   for(std::size_t i= 0; i < ND; ++i) ADD ? v[i]+= o.v[i] : v[i]-= o.v[i];
 }
public:
 PrimePowerSums& operator+=(const PrimePowerSums& o) { return merge<true>(o), *this; }
 PrimePowerSums& operator-=(const PrimePowerSums& o) { return merge<false>(o), *this; }
 friend PrimePowerSums operator+(PrimePowerSums x, const PrimePowerSums& y) { return x+= y, x; }
 friend PrimePowerSums operator-(PrimePowerSums x, const PrimePowerSums& y) { return x-= y, x; }
 friend PrimePowerSums operator*(const PrimePowerSums& x, const PrimePowerSums& y) {
  PrimePowerSums r;
  r.v[0]= x.v[0] == T(1) ? y.v[0] : x.v[0] * y.v[0];
  for(std::size_t i= 1; i < ND; ++i) r.v[i]= x.v[i] * y.v[i];
  return r;
 }
};

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
