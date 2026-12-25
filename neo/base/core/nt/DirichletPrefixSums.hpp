#pragma once
// Dirichlet 積の累積和を、商の列 Q_n = { ⌊n/i⌋ } の上だけで求める。入出力は Q_n を昇順に並べた累積和の表。
//   DirichletPrefixSums<T> d(n);         // 可換環 T。T{} が 0、T{1} が 1
//   DirichletPrefixSumsMod<Mod> d(n);    // 2 ≤ Mod ≤ 2^30 の剰余を 0 以上 Mod 未満の uint32_t で持つ形 (既定は 998244353)
//   d.n()、d.size()、d.quotient(j)、d.index_of(x)   // n、Q_n の要素の数、昇順の j 番目、x の添字 (なければ nullopt)
//   d.convolution(f, g)                  // f * g の累積和
//   d.divide(h, g[, inv_g1])             // h = f * g となる f の累積和 (g(1) の逆元 inv_g1 は Mod 版では省ける)
//   d.inverse(g[, inv_g1])               // g の Dirichlet 逆元の累積和
// 積、商、逆元はどれも O(n^{2/3}) 回の環の演算と O(√n) の作業領域。Mod 版は x86-64 の gcc と clang で AVX2 を使う。
// reinsirk の sirkit-cpp-library の Math/Dirichlet_Prefix_Sums.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library)
// の写し。Library Checker の dirichlet_inverse_and_prefix_sums の 426855 と dirichlet_convolution_and_prefix_sums の
// 426853 (2026-12-24) が使う。参考は積 xyz ≤ n の分割 (https://codeforces.com/blog/entry/117635?#comment-1041002)。
// 変えた所: 名前空間 sirkit と detail を外し (内部は dirichlet_prefix_sums_internal)、AVX2 の道を clang でも使うように
// した (元は gcc だけ。procon-judge の比較で clang も 505 → 261 ms)。入力の検査は NDEBUG のときに省く。
// 中のコメントは元のまま、書式も元のまま (整えるのは後に回す)。
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

#if !defined(SIRKIT_DISABLE_SIMD) && defined(__GNUC__) && defined(__x86_64__) &&      \
    !defined(__FAST_MATH__)
#include <immintrin.h>
#define SIRKIT_DIRICHLET_AVX2 1
#endif

#ifndef SIRKIT_DIRICHLET_PREFIX_SUMS_DEFINED
#define SIRKIT_DIRICHLET_PREFIX_SUMS_DEFINED
namespace dirichlet_prefix_sums_internal
{
enum class DirichletOperation
{
    convolution,
    divide,
    inverse
};

template <class T>
struct DirichletPair
{
    T first{}, second{};
};

inline std::uint64_t dirichlet_square_root(std::uint64_t value) noexcept
{
    using u64 = std::uint64_t;
#if !defined(__FAST_MATH__)
    if constexpr (std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits >= 53)
    {
        // 平方数の直前でも真の平方根と次の整数は2^-25より離れている。
        if (value <= (u64(1) << 48))
        {
            return static_cast<u64>(std::sqrt(static_cast<double>(value)));
        }
    }
#endif
    u64 upper = u64{1} << ((std::bit_width(value) + 1) / 2);
    for (u64 next = (upper + value / upper) / 2; next < upper; next = (upper + value / upper) / 2)
    {
        upper = next;
    }
    return upper;
}

// どの加算の直前も上位ビットは0。2項ずつの積は2^61未満。
// 引く数は2^62以上2^63以下のModの倍数で、下位32ビットは0。
template <std::uint32_t Mod>
inline constexpr std::uint64_t kDirichletCut = (((std::uint64_t{1} << 31) / Mod) * Mod) << 32;

#if defined(SIRKIT_DIRICHLET_AVX2)
template <std::uint32_t Mod>
struct DirichletAvx2
{
    using u32 = std::uint32_t;
    using u64 = std::uint64_t;
    using Pair = DirichletPair<u32>;
    static_assert(sizeof(Pair) == sizeof(u64));
    static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);

    static __attribute__((target("avx2"), always_inline)) inline __m256i reduce(__m256i x)
    {
        const auto correction = _mm256_set1_epi64x(static_cast<std::int64_t>(kDirichletCut<Mod>));
        return _mm256_sub_epi64(x, _mm256_and_si256(_mm256_srai_epi32(x, 31), correction));
    }
    static __attribute__((target("avx2"), always_inline)) inline __m256i dot(__m256i x, __m256i y)
    {
        return _mm256_add_epi64(_mm256_mul_epu32(x, y),
                                _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32)));
    }
    // b<=floor(sqrt(d))なので、連続するbでfloor(d/b)は必ず異なる。
    // 表を使える範囲ではd<2^49。丸め誤差の上限はrowを参照。
    template <bool Fold>
    static __attribute__((target("avx2"), always_inline)) inline __m256i step(
        __m256i sum, __m256d d, const double *inverse, __m256i a, __m256i swapped, const Pair *terms,
        const Pair *prefix, u64 *partial, u64 *expire)
    {
        const auto indices = _mm256_cvttpd_epi32(_mm256_mul_pd(d, _mm256_loadu_pd(inverse)));
        const u32 i = _mm_extract_epi32(indices, 0);
        const u32 j = _mm_extract_epi32(indices, 1);
        const u32 k = _mm_extract_epi32(indices, 2);
        const u32 l = _mm_extract_epi32(indices, 3);
        const auto p = _mm256_setr_epi64x(std::bit_cast<u64>(prefix[i]), std::bit_cast<u64>(prefix[j]),
                                          std::bit_cast<u64>(prefix[k]), std::bit_cast<u64>(prefix[l]));
        const auto x = _mm256_setr_epi64x(expire[i], expire[j], expire[k], expire[l]);
        __m256i b, r;
        std::memcpy(&b, terms, sizeof(b));
        std::memcpy(&r, partial, sizeof(r));
        r = reduce(_mm256_add_epi64(r, dot(a, p)));
        std::memcpy(partial, &r, sizeof(r));
        const auto y = reduce(_mm256_add_epi64(x, dot(swapped, b)));
        expire[i] = _mm256_extract_epi64(y, 0);
        expire[j] = _mm256_extract_epi64(y, 1);
        expire[k] = _mm256_extract_epi64(y, 2);
        expire[l] = _mm256_extract_epi64(y, 3);
        sum = _mm256_add_epi64(sum, dot(b, p));
        if constexpr (Fold)
        {
            return reduce(sum);
        }
        return sum;
    }
    static __attribute__((target("avx2"))) u64 run(std::size_t first, std::size_t last, double numerator,
                                                   const double *inverse, Pair term, const Pair *terms,
                                                   const Pair *prefix, u64 *partial, u64 *expire)
    {
        auto sum = _mm256_setzero_si256();
        const auto x = _mm256_set1_pd(numerator + 0.5);
        const auto a = _mm256_set1_epi64x(std::bit_cast<u64>(term));
        const auto swapped = _mm256_set1_epi64x(std::rotl(std::bit_cast<u64>(term), 32));
        // 1レーンに4積を足しても増分は2^62未満。
        for (auto b = first; b < last; b += 8)
        {
            sum = step<false>(sum, x, inverse + b, a, swapped, terms + b, prefix, partial + b, expire);
            sum = step<true>(sum, x, inverse + b + 4, a, swapped, terms + b + 4, prefix, partial + b + 4,
                             expire);
        }
        u64 lanes[4];
        std::memcpy(lanes, &sum, sizeof(sum));
        return lanes[0] % Mod + lanes[1] % Mod + lanes[2] % Mod + lanes[3] % Mod;
    }
};
#endif

// Mod=0ではTの演算をそのまま使う。それ以外では積の和を64ビットでためる。
template <class T, std::uint32_t Mod>
class DirichletWorkspace
{
    using u64 = std::uint64_t;
    using Pair = DirichletPair<T>;
    using Acc = std::conditional_t<Mod == 0, T, u64>;

    // 積和を遅延できる環では、各座標の全項を足した後でfinishを呼ぶ。
    // コピーできない積和型では、従来通りTで途中の値を保持する。
    template <class X, class = void>
    struct Accumulator
    {
        using Type = Acc;
    };
    template <class X>
    struct Accumulator<X, std::void_t<typename X::DirichletProductSum>>
    {
        using Candidate = typename X::DirichletProductSum;
        using Type = std::conditional_t<
            std::is_copy_constructible_v<Candidate> && std::is_copy_assignable_v<Candidate>, Candidate, Acc>;
    };
    using Sum = typename Accumulator<T>::Type;
    static constexpr bool kSeparate = !std::is_same_v<Sum, Acc>;
    static Acc read_sum(Sum &sum)
    {
        if constexpr (kSeparate)
        {
            return sum.finish();
        }
        else
        {
            return sum;
        }
    }
    static void add_term(Sum &sum, const Pair &a, const Pair &b)
    {
        if constexpr (kSeparate)
        {
            sum.add(a.first, b.first, a.second, b.second);
        }
        else
        {
            sum = reduce(sum + dot(a, b));
        }
    }
    static void add_single(Sum &sum, const Acc &term)
    {
        if constexpr (kSeparate)
        {
            sum.add(term, T{1}, T{}, T{});
        }
        else
        {
            sum = reduce(sum + term);
        }
    }

    using Operation = DirichletOperation;
    using Table = std::span<const T>;

    u64 n_;
    std::size_t small_, large_;
    // 項は(f,g)、累積和は(G,F)の順。内積で対称な2項をまとめる。
    std::vector<Pair> terms_, prefix_;
    std::vector<Sum> partial_, expire_;
    std::vector<double> reciprocals_;
    static T value(const Acc &x)
    {
        if constexpr (Mod != 0)
        {
            return static_cast<T>(x % Mod);
        }
        else
        {
            return x;
        }
    }
    static T add(const T &x, const T &y)
    {
        if constexpr (Mod != 0)
        {
            return std::min(x + y, x + y - Mod);
        }
        else
        {
            return x + y;
        }
    }
    static T subtract(const T &x, const T &y)
    {
        if constexpr (Mod != 0)
        {
            return std::min(x - y, x + Mod - y);
        }
        else
        {
            return x - y;
        }
    }
    static Acc reduce(Acc x)
    {
        if constexpr (Mod != 0)
        {
            return x >> 63 ? x - kDirichletCut<Mod> : x;
        }
        else
        {
            return x;
        }
    }
    static Acc diagonal(const Pair &x)
    {
        return Acc(x.first) * x.second;
    }
    static Acc dot(const Pair &a, const Pair &b)
    {
        if constexpr (Mod == 0 && requires { typename T::DirichletProductSum; })
        {
            typename T::DirichletProductSum result{};
            result.add(a.first, b.first, a.second, b.second);
            return result.finish();
        }
        else
        {
            return Acc(a.first) * b.first + Acc(a.second) * b.second;
        }
    }
    static Acc cross(const Pair &a, const Pair &b)
    {
        return dot(a, Pair{b.second, b.first});
    }

    template <Operation Op>
    void dense(Table f, Table g, const T &inv, T *out)
    {
        if constexpr (Op == Operation::convolution)
        {
            terms_[1] = {f[0], g[0]};
            prefix_[1] = {g[0], f[0]};
            out[0] = value(diagonal(terms_[1]));
        }
        else
        {
            if constexpr (Op == Operation::inverse)
            {
                out[0] = inv;
            }
            else
            {
                out[0] = value(Acc(inv) * g[0]);
            }
            terms_[1] = {f[0], out[0]};
            prefix_[1] = {out[0], f[0]};
        }
        // ブロックの切れ目で小さい因子を走査し直す。幅の上限をsqrt(small_)以上にして、
        // この走査を全ブロックでO(small_)に抑える。
        const auto block_size =
            std::max<std::size_t>(32768, std::size_t{1} << ((std::bit_width(small_) + 1) / 2));
        // [lo,hi)の積のうち、両因子が2以上ならどちらもlo未満。商も同じ順に解ける。
        for (std::size_t lo = 2; lo <= small_;)
        {
            const auto count = std::min<std::size_t>({lo, small_ + 1 - lo, block_size});
            const auto hi = lo + count;
            std::fill_n(expire_.begin(), count, Sum{});
            for (std::size_t a = 2; a * a < hi; ++a)
            {
                const auto u = terms_[a];
                if (a * a >= lo)
                {
                    auto &slot = expire_[a * a - lo];
                    add_single(slot, diagonal(u));
                }
                std::size_t b = std::max(a + 1, (lo + a - 1) / a);
                for (auto p = a * b; p < hi; p += a, ++b)
                {
                    auto &slot = expire_[p - lo];
                    add_term(slot, Pair{u.second, u.first}, terms_[b]);
                }
            }
            for (auto i = lo; i < hi; ++i)
            {
                auto &u = terms_[i];
                u.first = subtract(f[i - 1], f[i - 2]);
                const auto rest = read_sum(expire_[i - lo]);
                T inc{};
                if constexpr (Op == Operation::convolution)
                {
                    u.second = subtract(g[i - 1], g[i - 2]);
                    inc = value(rest + cross(terms_[1], u));
                    prefix_[i] = {g[i - 1], f[i - 1]};
                }
                else
                {
                    T product{};
                    if constexpr (Op == Operation::divide)
                    {
                        product = subtract(g[i - 1], g[i - 2]);
                    }
                    const auto known = value(rest + Acc(terms_[1].second) * u.first);
                    inc = value(Acc(subtract(product, known)) * inv);
                    u.second = inc;
                }
                out[i - 1] = add(out[i - 2], inc);
                if constexpr (Op != Operation::convolution)
                {
                    prefix_[i] = {out[i - 1], f[i - 1]};
                }
            }
            lo = hi;
        }
        std::fill_n(expire_.begin(), std::min<std::size_t>(small_, block_size), Sum{});
    }

    // a<b<=floor(sqrt(d)), d=floor(n/a)。商tを添字a、b、tの3か所で共有する。
    void row(std::size_t a, std::size_t first, std::size_t last, u64 d)
    {
        const auto u = terms_[a];
        Sum result = partial_[a];
#if defined(SIRKIT_DIRICHLET_AVX2)
        if constexpr (Mod != 0)
        {
            const auto hi = std::min(last, reciprocals_.size());
            if (first + 8 <= hi && small_ <= std::numeric_limits<std::int32_t>::max() &&
                __builtin_cpu_supports("avx2"))
            {
                const auto limit = first + (hi - first) / 8 * 8;
                result = reduce(result + DirichletAvx2<Mod>::run(
                                             first, limit, static_cast<double>(d), reciprocals_.data(), u,
                                             terms_.data(), prefix_.data(), partial_.data(), expire_.data()));
                first = limit;
            }
        }
#endif
        // t<=small_なのでd<b*(small_+1)。表を使うならd<2^49でd+1/2は正確。
        // 逆数と積の丸め誤差の合計は3*2^-52*(d+1/2)/b<1/(2b)。
        for (auto b = first; b < last; ++b)
        {
            const auto t = b < reciprocals_.size()
                               ? static_cast<std::size_t>((static_cast<double>(d) + 0.5) * reciprocals_[b])
                               : static_cast<std::size_t>(d / b);
            const auto &v = terms_[b];
            const auto &p = prefix_[t];
            add_term(result, v, p);
            add_term(partial_[b], u, p);
            add_term(expire_[t], Pair{u.second, u.first}, v);
        }
        partial_[a] = result;
    }

    void triples()
    {
#if !defined(__FAST_MATH__)
        if constexpr (std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits >= 53)
        {
            // 逆数の表は2 MiBまで。b*(small_+1)<=2^49となる添字だけを登録する。
            const auto limit = std::min<u64>({small_ + 1, 262144, (u64{1} << 49) / (small_ + 1)});
            reciprocals_.resize(static_cast<std::size_t>(limit));
            for (std::size_t i = 1; i < reciprocals_.size(); ++i)
            {
                reciprocals_[i] = 1.0 / static_cast<double>(i);
            }
        }
#endif
        // c=floor(cbrt(n))。小さな表では各行をその場で最後まで処理する。
        std::size_t c = 0;
        const auto single = small_ <= 32768;
        std::vector<std::size_t> root;
        if (!single)
        {
            root.reserve((std::size_t{1} << ((std::bit_width(n_) + 2) / 3)) + 1);
            root.push_back(0);
        }
        for (std::size_t a = 1; u64{a} * a <= n_ / a; ++a)
        {
            const auto d = n_ / a;
            const auto bound = static_cast<std::size_t>(dirichlet_square_root(d));
            ++c;
            if (u64{a} * a > large_)
            {
                const auto t = static_cast<std::size_t>(d / a);
                add_term(partial_[a], terms_[a], prefix_[t]);
                add_single(expire_[t], diagonal(terms_[a]));
            }
            if (single)
            {
                const auto first = std::max<std::size_t>(a, large_ / a) + 1;
                if (first <= bound)
                {
                    row(a, first, bound + 1, d);
                }
            }
            else
            {
                root.push_back(bound);
            }
            // z=a<=cの行は2方向から数えるので、重複する正方形を引く。
            if constexpr (Mod != 0)
            {
                partial_[a] = reduce(partial_[a] + u64{Mod} * Mod - diagonal(prefix_[bound]));
            }
            else
            {
                add_single(partial_[a], T{} - diagonal(prefix_[bound]));
            }
        }
        if (!single)
        {
            // 各帯で使うtを近づける。幅をc以上にして行の区切りを合計O(sqrt(n))に抑える。
            const auto width = std::max<std::size_t>(32768, c);
            for (auto lo = c; lo <= small_;)
            {
                const auto hi = std::min(small_ + 1, lo + width);
                for (std::size_t a = 1; a <= c; ++a)
                {
                    const auto d = n_ / a;
                    const auto first = std::max<u64>(a, d / hi) + 1;
                    const auto last = std::min<u64>(root[a], d / lo) + 1;
                    if (first < last)
                    {
                        row(a, static_cast<std::size_t>(first), static_cast<std::size_t>(last), d);
                    }
                }
                lo = hi;
            }
        }
        // z>cは両因子がz以下の部分を維持する。積が上限を越した項を先に除く。
        Acc inside = diagonal(prefix_[c]);
        for (std::size_t z = c + 1; z <= large_; ++z)
        {
            const auto v = static_cast<std::size_t>(n_ / (u64{z} * z));
            if constexpr (Mod != 0)
            {
                inside = reduce(inside + Mod - value(expire_[z - 1]) + dot(terms_[z], prefix_[v]));
                partial_[z] =
                    reduce(partial_[z] + value(inside) + 2 * u64{Mod} * Mod - cross(prefix_[z], prefix_[v]));
            }
            else
            {
                inside += dot(terms_[z], prefix_[v]) - read_sum(expire_[z - 1]);
                add_single(partial_[z], inside - cross(prefix_[z], prefix_[v]));
            }
        }
    }

    template <Operation Op>
    void finish(Table f, Table g, const T &inv, T *out)
    {
        // az<=large_なら大きい側の累積和を使う。a>=2なら添字azの値は既に決まっている。
        for (auto z = large_; z > 0; --z)
        {
            const auto idx = small_ + large_ - z;
            Sum buffer = partial_[z];
            if constexpr (Op == Operation::convolution)
            {
                add_term(buffer, terms_[1], Pair{g[idx], f[idx]});
            }
            else
            {
                add_single(buffer, Acc(terms_[1].second) * f[idx]);
            }
            const auto last = large_ / z;
            for (std::size_t a = 2; a <= last; ++a)
            {
                add_term(buffer, terms_[a], prefix_[z * a]);
            }
            const auto sum = read_sum(buffer);
            if constexpr (Op == Operation::convolution)
            {
                out[idx] = value(sum);
                prefix_[z] = {g[idx], f[idx]};
            }
            else
            {
                const auto product = Op == Operation::inverse ? T{1} : g[idx];
                out[idx] = value(Acc(subtract(product, value(sum))) * inv);
                prefix_[z] = {out[idx], f[idx]};
            }
        }
    }

public:
    DirichletWorkspace(u64 n, std::size_t small, std::size_t large)
        : n_(n), small_(small), large_(large), terms_(small + 1), prefix_(small + 1), partial_(small + 1),
          expire_(small + 1)
    {
    }

    template <Operation Op>
    std::vector<T> compute(Table f, Table g, const T &inv)
    {
        std::vector<T> out(small_ + large_);
        dense<Op>(f, g, inv, out.data());
        triples();
        finish<Op>(f, g, inv, out.data());
        return out;
    }
};

template <class T, std::uint32_t Mod>
class DirichletLayout
{
    using u64 = std::uint64_t;
    using Operation = DirichletOperation;
    using Table = std::span<const T>;

    u64 n_;
    u64 small_;
    u64 large_;

    void check_shape([[maybe_unused]] Table table) const
    {
#ifndef NDEBUG
        if (table.size() != size())
        {
            throw std::invalid_argument("DirichletPrefixSums: prefix table size");
        }
        if constexpr (Mod != 0)
        {
            for (auto x : table)
            {
                if (x >= Mod)
                {
                    throw std::invalid_argument("DirichletPrefixSumsMod: residue");
                }
            }
        }
#endif
    }
    static void check_unit([[maybe_unused]] T value, [[maybe_unused]] T inverse)
    {
#ifndef NDEBUG
        bool ok;
        if constexpr (Mod != 0)
        {
            ok = inverse < Mod && u64{value} * inverse % Mod == 1;
        }
        else if constexpr (std::is_integral_v<T> && std::is_signed_v<T>)
        {
            ok = (value == T{1} || value == T{-1}) && value == inverse;
        }
        else if constexpr (std::is_integral_v<T> && sizeof(T) < sizeof(std::uint32_t))
        {
            ok = static_cast<T>(std::uint32_t{value} * inverse) == T{1};
        }
        else
        {
            ok = value * inverse == T{1};
        }
        if (!ok)
        {
            throw std::invalid_argument("DirichletPrefixSums: invalid inverse_at_one");
        }
#endif
    }

    template <Operation Op>
    std::vector<T> compute(Table f, Table g, const T &inverse) const
    {
        if constexpr (sizeof(std::size_t) < sizeof(u64))
        {
            if (size() >= std::numeric_limits<std::size_t>::max())
            {
                throw std::length_error("DirichletPrefixSums: table size");
            }
        }
        check_shape(f);
        if constexpr (Op != Operation::inverse)
        {
            check_shape(g);
        }
        if constexpr (Op != Operation::convolution)
        {
            check_unit(f[0], inverse);
        }

        if constexpr (Mod != 0)
        {
            // 累積和が定数なら、第1項だけを持つ列と全座標で区別できない。
            // その列との積は定数倍だけで求まる。
            const auto constant = [](Table table)
            {
                return table.front() == table.back() && std::all_of(table.begin(), table.end(),
                                                                    [first = table.front()](T x)
                                                                    {
                                                                        return x == first;
                                                                    });
            };
            const auto scale = [](Table table, T k)
            {
                std::vector<T> result(table.size());
                for (std::size_t i = 0; i < table.size(); ++i)
                {
                    result[i] = static_cast<T>(u64{k} * table[i] % Mod);
                }
                return result;
            };
            if (constant(f))
            {
                if constexpr (Op == Operation::inverse)
                {
                    return std::vector<T>(f.size(), inverse);
                }
                else
                {
                    return scale(g, Op == Operation::convolution ? f[0] : inverse);
                }
            }
            if constexpr (Op == Operation::convolution)
            {
                if (constant(g))
                {
                    return scale(f, g[0]);
                }
            }
        }
        const auto small = static_cast<std::size_t>(small_);
        const auto large = static_cast<std::size_t>(large_);
        if constexpr (std::is_integral_v<T> && (std::is_signed_v<T> || sizeof(T) < sizeof(std::uint32_t)))
        {
            // 符号付きのオーバーフローと小整数型のintへの昇格を避ける。
            using Bits = std::make_unsigned_t<T>;
            using Word = std::conditional_t<(sizeof(T) < sizeof(std::uint32_t)), std::uint32_t, Bits>;
            std::vector<Word> a(f.begin(), f.end()), b;
            if constexpr (Op != Operation::inverse)
            {
                b.assign(g.begin(), g.end());
            }
            DirichletWorkspace<Word, 0> work(n_, small, large);
            const auto raw = work.template compute<Op>(a, b, static_cast<Word>(inverse));
            std::vector<T> answer;
            answer.reserve(raw.size());
            for (auto x : raw)
            {
                answer.push_back(std::bit_cast<T>(static_cast<Bits>(x)));
            }
            return answer;
        }
        else
        {
            DirichletWorkspace<T, Mod> work(n_, small, large);
            return work.template compute<Op>(f, g, inverse);
        }
    }

protected:
    T inverse_first(Table divisor) const
    {
#ifndef NDEBUG
        if (divisor.size() != size() || divisor.front() >= Mod)
        {
            throw std::invalid_argument("DirichletPrefixSumsMod: divisor");
        }
#endif
        std::int64_t a = Mod, b = divisor[0], x = 0, y = 1;
        while (b != 0)
        {
            const auto quotient = a / b;
            const auto next = a - quotient * b, coeff = x - quotient * y;
            a = b;
            b = next;
            x = y;
            y = coeff;
        }
        if (a != 1)
        {
            throw std::domain_error("DirichletPrefixSumsMod: first term has no inverse");
        }
        return static_cast<T>(x < 0 ? x + Mod : x);
    }

public:
    explicit DirichletLayout(u64 n) : n_(n)
    {
#ifndef NDEBUG
        if (n == 0)
        {
            throw std::invalid_argument("DirichletPrefixSums: positive n required");
        }
#endif
        small_ = dirichlet_square_root(n);
        large_ = n / (small_ + 1);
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
#ifndef NDEBUG
        if (index >= size())
        {
            throw std::out_of_range("DirichletPrefixSums: quotient index");
        }
#endif
        return index < small_ ? index + 1 : n_ / (size() - index);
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

    [[nodiscard]] std::vector<T> convolution(Table left, Table right) const
    {
        return compute<Operation::convolution>(left, right, T{});
    }
    [[nodiscard]] std::vector<T> divide(Table product, Table divisor, T inverse_at_one) const
    {
        return compute<Operation::divide>(divisor, product, inverse_at_one);
    }
    [[nodiscard]] std::vector<T> inverse(Table divisor, T inverse_at_one) const
    {
        return compute<Operation::inverse>(divisor, {}, inverse_at_one);
    }
};
} // namespace dirichlet_prefix_sums_internal

template <class T>
class DirichletPrefixSums : public dirichlet_prefix_sums_internal::DirichletLayout<T, 0>
{
public:
    explicit DirichletPrefixSums(std::uint64_t n) : dirichlet_prefix_sums_internal::DirichletLayout<T, 0>(n)
    {
    }
};

template <std::uint32_t Mod = 998244353>
class DirichletPrefixSumsMod : public dirichlet_prefix_sums_internal::DirichletLayout<std::uint32_t, Mod>
{
    static_assert(2 <= Mod && Mod <= (std::uint32_t{1} << 30));
    using Base = dirichlet_prefix_sums_internal::DirichletLayout<std::uint32_t, Mod>;
    using Table = std::span<const std::uint32_t>;

public:
    explicit DirichletPrefixSumsMod(std::uint64_t n) : Base(n)
    {
    }
    using Base::divide;
    using Base::inverse;

    [[nodiscard]] std::vector<std::uint32_t> divide(Table product, Table divisor) const
    {
        return Base::divide(product, divisor, this->inverse_first(divisor));
    }
    [[nodiscard]] std::vector<std::uint32_t> inverse(Table divisor) const
    {
        return Base::inverse(divisor, this->inverse_first(divisor));
    }
};
#endif

// SIRKIT_NAMESPACE_CLOSE_V1
#ifdef SIRKIT_DIRICHLET_AVX2
#undef SIRKIT_DIRICHLET_AVX2
#endif
// SIRKIT_NAMESPACE_END_V1
