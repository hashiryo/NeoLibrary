#pragma once
// ヨセフス問題。n 人を輪に並べ、番号 0 の人を 1 人目として数え、step 人目を除いて直後から数え直すことを繰り返す。
//   josephus_survivor(n, step)   // 最後に残る番号 (0 始まり)。step が 1 か 2 なら O(1)、一般に O(min(n, step log n))
//   josephus_order(n, step)      // 除く順 (std::vector<int>、末尾が最後に残る番号)。O(n log n)
// n と step は正 (josephus_order の n は 0 でもよい)。
// reinsirk の sirkit-cpp-library の Algorithm/Josephus.cpp (CC0-1.0、https://github.com/reinsirk/sirkit-cpp-library) の写し。
// AOJ 0085 の提出が使う。
// 変えた所: 同梱の Fenwick 木が別の二重読み込みの防ぎを持つので、名前空間 sirkit を josephus_internal に改名し、外には上の 2 つを
// using で出す。防ぎのマクロは NEO_JOSEPHUS_ を頭に付け直し、入力の検査は NDEBUG のときに省く。中のコメントは元のまま、書式も元のまま
// (整えるのは後に回す)。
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
//
// [同梱のFenwick木]
// [FenwickTree<T>]
// FenwickTree()/FenwickTree(int n)/FenwickTree(vector<T>): 空列/n要素の0/列から構築。O(n+1)時間・領域。
// add(int p,T x): 点加算。sum(int l,int r): 半開区間[l,r)の和をT値で返す。O(log(n+1))、空区間はT{}。
// 点添字は0<=p<size()、区間は0<=l<=r<=size()。
// ACL形式の公開APIをsirkit内に定義する。bool以外の整数は内部を符号なしにして型幅のmod 2^bitで計算する。
// その他のTはT{}が単位元の可換加法群とし、加減算・コピーをO(1)とする。要素数はintの範囲内。
// size()/empty(): 要素数/空か、O(1)。get(int p)/set(int p,T value): 点取得/代入、O(log(n+1))。
// lower_bound(target)/upper_bound(target): sum(0,i+1)>=target/>targetとなる最小int添字、なければsize()。O(log(n+1))。
// 境界探索は全要素が非負で、途中の和がTに収まり、加算と順序が整合すること。全要素の検査はしない。
// values(): 列を復元して返す。O(n+1)時間・追加O(n)。reset(int n)/reset(): n要素/現在の長さを0にする。O(旧n+n+1)。
// clear()/swap(other): 空にして容量保持/交換。O(旧n+1)/O(1)。コピーは独立、移動元は空として使える。
// 添字・区間は既定で検査しNDEBUGで除く。容量・添字のオーバーフロー対策は残す。

#include <algorithm>
#include <bit>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include <cstdint>

namespace josephus_internal {
#ifndef NEO_JOSEPHUS_HLD_FENWICK_ACCESS_FORWARD_DEFINED
#define NEO_JOSEPHUS_HLD_FENWICK_ACCESS_FORWARD_DEFINED
namespace detail { template<class Range> struct HldFenwickAccess; }
#endif

#ifndef NEO_JOSEPHUS_FENWICK_STORAGE_TYPE_DEFINED
#define NEO_JOSEPHUS_FENWICK_STORAGE_TYPE_DEFINED
namespace detail {
template<class T, bool = std::is_integral_v<T> && !std::is_same_v<T, bool>>
struct FenwickStorage { using type = T; };
template<class T>
struct FenwickStorage<T, true> { using type = std::make_unsigned_t<T>; };
#if defined(__SIZEOF_INT128__)
template<> struct FenwickStorage<__int128> { using type = unsigned __int128; };
template<> struct FenwickStorage<unsigned __int128> { using type = unsigned __int128; };
#endif
}
#endif

#ifndef NEO_JOSEPHUS_FENWICK_TREE_DEFINED
#define NEO_JOSEPHUS_FENWICK_TREE_DEFINED
namespace detail {
inline std::size_t CheckedFenwickStorageSize(std::size_t n, std::size_t limit) {
    if (n > static_cast<std::size_t>(std::numeric_limits<int>::max()) || n >= limit)
        throw std::length_error("FenwickTree: size");
    return n == 0 ? 0 : n + 1;
}
}

template<class T>
class FenwickTree {
    // HLD所有時の読取り専用接続。通常のFenwick操作には使わない。
    using HldFenwickTag = void;
    template<class> friend struct ::josephus_internal::detail::HldFenwickAccess;
    using Storage = typename ::josephus_internal::detail::FenwickStorage<T>::type;
    std::vector<Storage> tree_;
    static constexpr bool can_pad = sizeof(Storage) == 8 && std::is_integral_v<T>;
    struct SizeFromStorage {};
    using StoredSize = std::conditional_t<can_pad, int, SizeFromStorage>;
    [[no_unique_address]] StoredSize size_{};
    static constexpr StoredSize stored_size(int n) noexcept {
        if constexpr (can_pad) return n;
        else return {};
    }
    // 大きな64ビット整数木では、512要素ごとに1要素空ける。
    static constexpr bool uses_padding(std::size_t n) noexcept {
        return can_pad && n >= (std::size_t{1} << 20);
    }
    template<bool Padded>
    static constexpr std::size_t offset(std::size_t index) noexcept {
        if constexpr (Padded) return index + (index >> 9);
        else return index;
    }
    static decltype(auto) to_storage(const T& value) {
        if constexpr (std::is_same_v<T, Storage>) return (value);
        else return static_cast<Storage>(value);
    }
    static decltype(auto) from_storage(Storage& value) {
        if constexpr (std::is_same_v<T, Storage>) return (value);
        else return static_cast<T>(value);
    }
    static std::size_t checked_size(int n) {
#ifndef NDEBUG
        if (n < 0) throw std::invalid_argument("FenwickTree: negative size");
#endif
        return static_cast<std::size_t>(n);
    }
    static std::size_t storage_size(std::size_t n) {
        const auto limit = std::vector<Storage>{}.max_size();
        const auto ordinary = detail::CheckedFenwickStorageSize(n, limit);
        if (!uses_padding(n)) return ordinary;
        const auto extent = offset<true>(n);
        if (extent >= limit)
            throw std::length_error("FenwickTree: size");
        return extent + 1;
    }
    static std::size_t lowbit(std::size_t x) noexcept { return x & (~x + 1); }
    void check_index(int i) const {
#ifndef NDEBUG
        if (i < 0 || i >= size()) throw std::out_of_range("FenwickTree: index");
#else
        (void)i;
#endif
    }
    void check_range(int l, int r) const {
#ifndef NDEBUG
        if (l < 0 || l > r || r > size()) throw std::out_of_range("FenwickTree: range");
#else
        (void)l; (void)r;
#endif
    }
    template<bool Padded>
    Storage prefix(std::size_t r) const {
        Storage result{};
        for (; r; r -= lowbit(r)) result += tree_[offset<Padded>(r)];
        return result;
    }
    Storage prefix_unchecked(std::size_t r) const {
        if (uses_padding(static_cast<std::size_t>(size()))) return prefix<true>(r);
        return prefix<false>(r);
    }
    template<bool Padded>
    Storage get_node(std::size_t i) const {
        auto node = i + 1;
        Storage result = tree_[offset<Padded>(node)];
        const auto begin = node - lowbit(node);
        for (--node; node > begin; node -= lowbit(node)) result -= tree_[offset<Padded>(node)];
        return result;
    }
    Storage get_unchecked(std::size_t i) const {
        if (uses_padding(static_cast<std::size_t>(size()))) return get_node<true>(i);
        return get_node<false>(i);
    }
    template<bool Padded>
    void add_node(std::size_t i, std::size_t n, const Storage& delta) {
        for (++i;;) {
            tree_[offset<Padded>(i)] += delta;
            const auto step = lowbit(i);
            if (step > n - i) break;
            i += step;
        }
    }
    void add_unchecked(std::size_t i, const Storage& delta) {
        const auto n = static_cast<std::size_t>(size());
        if (uses_padding(n)) add_node<true>(i, n, delta);
        else add_node<false>(i, n, delta);
    }
    template<bool Padded>
    void build(const std::vector<T>& values) {
        const auto n = values.size();
        for (std::size_t i = 1; i <= n; ++i) {
            tree_[offset<Padded>(i)] += to_storage(values[i - 1]);
            const auto step = lowbit(i);
            if (step <= n - i) tree_[offset<Padded>(i + step)] += tree_[offset<Padded>(i)];
        }
    }
    template<bool Padded, class Skip>
    int find_boundary(std::size_t n, Skip skip) const {
        std::size_t index = 0;
        Storage current{};
        for (auto jump = std::bit_floor(n); jump; jump >>= 1) {
            if (jump <= n - index) {
                const auto next = index + jump;
                Storage candidate = current + tree_[offset<Padded>(next)];
                if (skip(candidate)) { current = std::move(candidate); index = next; }
            }
        }
        return static_cast<int>(index);
    }
    std::vector<T> copy_nodes(std::size_t n) const {
        if constexpr (can_pad) {
            if (uses_padding(n)) {
                std::vector<T> result;
                result.reserve(n);
                for (std::size_t i = 1; i <= n; ++i)
                    result.push_back(static_cast<T>(tree_[offset<true>(i)]));
                return result;
            }
        }
        return std::vector<T>(tree_.begin() + 1, tree_.end());
    }
public:
    FenwickTree() = default;
    explicit FenwickTree(int n) : tree_(storage_size(checked_size(n)), Storage{}), size_(stored_size(n)) {}
    template<class Values> requires std::is_same_v<Values, std::vector<T>>
    explicit FenwickTree(const Values& values) : tree_(storage_size(values.size()), Storage{}), size_(stored_size(static_cast<int>(values.size()))) {
        if (uses_padding(values.size())) build<true>(values);
        else build<false>(values);
    }
    FenwickTree(const FenwickTree&) = default;
    FenwickTree& operator=(const FenwickTree&) = default;
    FenwickTree(FenwickTree&& other) noexcept : tree_(std::move(other.tree_)), size_(std::exchange(other.size_, StoredSize{})) { other.tree_.clear(); }
    FenwickTree& operator=(FenwickTree&& other) noexcept {
        if (this != &other) { tree_ = std::move(other.tree_); size_ = std::exchange(other.size_, StoredSize{}); other.tree_.clear(); }
        return *this;
    }
    int size() const noexcept {
        if constexpr (can_pad) return size_;
        else return tree_.empty() ? 0 : static_cast<int>(tree_.size() - 1);
    }
    bool empty() const noexcept { return size() == 0; }
    void add(int i, T delta) {
        check_index(i);
        add_unchecked(static_cast<std::size_t>(i), to_storage(delta));
    }
    T get(int i) const { check_index(i); return static_cast<T>(get_unchecked(static_cast<std::size_t>(i))); }
    void set(int i, T value) {
        check_index(i);
        const Storage delta = to_storage(value) - get_unchecked(static_cast<std::size_t>(i));
        add_unchecked(static_cast<std::size_t>(i), delta);
    }
    T sum(int l, int r) {
        check_range(l, r);
        return static_cast<T>(prefix_unchecked(static_cast<std::size_t>(r)) - prefix_unchecked(static_cast<std::size_t>(l)));
    }
    int lower_bound(const T& target) const {
        if (!(T{} < target)) return 0;
        const auto n = static_cast<std::size_t>(size());
        auto skip = [&](Storage& candidate) { return from_storage(candidate) < target; };
        if (uses_padding(n)) return find_boundary<true>(n, skip);
        return find_boundary<false>(n, skip);
    }
    int upper_bound(const T& target) const {
        if (target < T{}) return 0;
        const auto n = static_cast<std::size_t>(size());
        auto skip = [&](Storage& candidate) { return !(target < from_storage(candidate)); };
        if (uses_padding(n)) return find_boundary<true>(n, skip);
        return find_boundary<false>(n, skip);
    }
    std::vector<T> values() const {
        if (tree_.empty()) return {};
        const auto n = static_cast<std::size_t>(size());
        auto result = copy_nodes(n);
        for (auto i = n; i; --i) {
            const auto step = lowbit(i);
            if (step <= n - i) {
                if constexpr (std::is_same_v<T, Storage>) result[i + step - 1] -= result[i - 1];
                else {
                    const Storage difference = static_cast<Storage>(result[i + step - 1]) - static_cast<Storage>(result[i - 1]);
                    result[i + step - 1] = static_cast<T>(difference);
                }
            }
        }
        return result;
    }
    void reset(int n) {
        std::vector<Storage> replacement(storage_size(checked_size(n)), Storage{});
        tree_.swap(replacement);
        size_ = stored_size(n);
    }
    void reset() { std::fill(tree_.begin(), tree_.end(), Storage{}); }
    void clear() noexcept { tree_.clear(); size_ = StoredSize{}; }
    void swap(FenwickTree& other) noexcept { tree_.swap(other.tree_); std::swap(size_, other.size_); }
};
#endif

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
    FenwickTree<int> alive(std::vector<int>(static_cast<std::size_t>(count), 1));
    std::vector<int> result;
    result.reserve(static_cast<std::size_t>(count));
    std::uint64_t rank = 0;
    for (int remaining = count; remaining != 0; --remaining)
    {
        rank = (rank + (step - 1) % static_cast<std::uint64_t>(remaining)) % static_cast<std::uint64_t>(remaining);
        const auto person = alive.lower_bound(static_cast<int>(rank) + 1);
        result.push_back(person);
        alive.add(person, -1);
    }
    return result;
}
#endif

} // namespace josephus_internal

using josephus_internal::josephus_order;
using josephus_internal::josephus_survivor;
