#pragma once
// 列への挿入、削除、反転、区間の 1 次関数の作用、区間の和を、葉に値の配列を持つ AVL 木で行う。
//   DynamicAffineSequence<Mod>(values)   // values は Mod 未満に正規化してから並べる。構築 O(n)
//   insert(pos, x) / erase(pos) / reverse(l, r) / apply(l, r, a, b) / sum(l, r)   // 半開区間 [l, r)
//   size() / empty() / reserve(n) / swap(other)
// 法は Mod (2 <= Mod < 2^30、既定 998244353) で、値は uint32_t で渡す。
// reinsirk の sirkit-cpp-library の DataStructure/Dynamic_Affine_Sequence.cpp (CC0-1.0) の写し。
// Library Checker の dynamic_sequence_range_affine_range_sum の 422769 (2026-12-10、495 ms) が使う。
// 変えた所: 名前空間 sirkit を外し、入力の検査は NDEBUG のときに省く。SIMD は simd.hpp の道 (x86 は immintrin、
// ほかは SIMDe) にし、値の和と、塊の一部への作用 (作用前の和も同時に返す) を 8 個ずつ AVX2 で行う。
// 中のコメントと書式は元のまま (整えるのは後に回す)。
// Library: DataStructure/Dynamic_Affine_Sequence.cpp
// SPDX-License-Identifier: CC0-1.0
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/dynamic_affine_sequence.md
//
// API一覧
// DynamicAffineSequence<Mod=998244353>(values={}): 0始まりの可変長列。2<=Mod<2^30。
// insert(pos,value)/erase(pos): 挿入/削除。reserve(n): n要素を想定して領域を予約。
// reverse(l,r)/apply(l,r,a,b): 半開区間の反転/各要素をa*x+bへ更新。値と係数は法Modで正規化。
// sum(l,r): 半開区間の和。空区間は0。size()/empty(): 要素数/空判定。
// 操作は償却O(1+log(n+1))時間、sum/applyはO(1+log(n+1))時間。
// 構築O(n+1)時間、領域O(最大要素数+予約数+1)。要素数はINT_MAX以下。

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>
#include "neo/base/core/util/simd.hpp"

template <std::uint32_t Mod = 998244353>
class DynamicAffineSequence
{
    static_assert(2 <= Mod && Mod < (std::uint32_t{1} << 30));
    using Value = std::uint32_t;
    using Wide = std::uint64_t;
    static constexpr int kWidth = 192;
    static constexpr int kShortReverse = 32;

    struct Affine
    {
        Value a = 1, b = 0;
        [[nodiscard]] Value apply(Value sum, int count = 1) const noexcept
        {
            return static_cast<Value>((Wide{a} * sum + Wide{b} * static_cast<Value>(count)) % Mod);
        }
        [[nodiscard]] Affine after(Affine earlier) const noexcept
        {
            return {static_cast<Value>(Wide{a} * earlier.a % Mod), apply(earlier.b)};
        }
    };

    static Value add(Value a, Value b) noexcept
    {
        const auto total = a + b;
        return std::min(total, total - Mod);
    }

    static Value sum_values(const Value *values, int count) noexcept
    {
        int i = 0;
        Value result = 0;
#if defined(NEO_SIMD)
        if (count >= 8)
        {
            const auto mod = _mm256_set1_epi32(Mod);
            auto accumulator = _mm256_setzero_si256();
            for (; i + 8 <= count; i += 8)
            {
                const auto x = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(values + i));
                accumulator = _mm256_add_epi32(accumulator, x);
                accumulator = _mm256_min_epu32(accumulator, _mm256_sub_epi32(accumulator, mod));
            }
            alignas(32) Value lanes[8];
            _mm256_store_si256(reinterpret_cast<__m256i *>(lanes), accumulator);
            for (int k = 0; k < 8; ++k)
            {
                result = add(result, lanes[k]);
            }
        }
#endif
        for (; i < count; ++i)
        {
            result = add(result, values[i]);
        }
        return result;
    }

#if defined(NEO_SIMD)
    static void change_values_avx2(Value *values, int count, Affine op) noexcept
    {
        const auto mod = _mm256_set1_epi32(Mod);
        const auto a = _mm256_set1_epi32(op.a);
        const auto b = _mm256_set1_epi32(op.b);
        // The quotient is low by at most one on canonical values. Adding b
        // leaves a value below 3*Mod, which two subtractions normalize.
        const auto factor = static_cast<Value>((Wide{op.a} << 32) / Mod);
        const auto shoup = _mm256_set1_epi32(factor);
        int i = 0;
        for (; i + 8 <= count; i += 8)
        {
            const auto x = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(values + i));
            const auto even = _mm256_srli_epi64(_mm256_mul_epu32(x, shoup), 32);
            const auto odd = _mm256_mul_epu32(_mm256_srli_epi64(x, 32), shoup);
            const auto quotient = _mm256_blend_epi32(even, odd, 0xaa);
            const auto product = _mm256_mullo_epi32(a, x);
            auto reduced = _mm256_add_epi32(_mm256_sub_epi32(product, _mm256_mullo_epi32(quotient, mod)), b);
            reduced = _mm256_min_epu32(reduced, _mm256_sub_epi32(reduced, mod));
            reduced = _mm256_min_epu32(reduced, _mm256_sub_epi32(reduced, mod));
            _mm256_storeu_si256(reinterpret_cast<__m256i *>(values + i), reduced);
        }
        for (; i < count; ++i)
        {
            values[i] = op.apply(values[i]);
        }
    }
#endif

    static void change_values(Value *values, int count, Affine op) noexcept
    {
#if defined(NEO_SIMD)
        if (count >= 8)
        {
            change_values_avx2(values, count, op);
            return;
        }
#endif
        for (int i = 0; i < count; ++i)
        {
            values[i] = op.apply(values[i]);
        }
    }

#if defined(NEO_SIMD)
    static void change_values_sum_avx2(Value *values, int count, Affine op, Value &old_sum) noexcept
    {
        const auto mod = _mm256_set1_epi32(Mod);
        const auto a = _mm256_set1_epi32(op.a);
        const auto b = _mm256_set1_epi32(op.b);
        const auto factor = static_cast<Value>((Wide{op.a} << 32) / Mod);
        const auto shoup = _mm256_set1_epi32(factor);
        auto accumulator = _mm256_setzero_si256();
        int i = 0;
        for (; i + 8 <= count; i += 8)
        {
            const auto x = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(values + i));
            accumulator = _mm256_add_epi32(accumulator, x);
            accumulator = _mm256_min_epu32(accumulator, _mm256_sub_epi32(accumulator, mod));
            const auto even = _mm256_srli_epi64(_mm256_mul_epu32(x, shoup), 32);
            const auto odd = _mm256_mul_epu32(_mm256_srli_epi64(x, 32), shoup);
            const auto quotient = _mm256_blend_epi32(even, odd, 0xaa);
            const auto product = _mm256_mullo_epi32(a, x);
            auto reduced = _mm256_add_epi32(_mm256_sub_epi32(product, _mm256_mullo_epi32(quotient, mod)), b);
            reduced = _mm256_min_epu32(reduced, _mm256_sub_epi32(reduced, mod));
            reduced = _mm256_min_epu32(reduced, _mm256_sub_epi32(reduced, mod));
            _mm256_storeu_si256(reinterpret_cast<__m256i *>(values + i), reduced);
        }
        alignas(32) Value lanes[8];
        _mm256_store_si256(reinterpret_cast<__m256i *>(lanes), accumulator);
        for (int k = 0; k < 8; ++k)
        {
            old_sum = add(old_sum, lanes[k]);
        }
        for (; i < count; ++i)
        {
            old_sum = add(old_sum, values[i]);
            values[i] = op.apply(values[i]);
        }
    }
#endif

    static void change_values_sum(Value *values, int count, Affine op, Value &old_sum) noexcept
    {
        old_sum = 0;
#if defined(NEO_SIMD)
        if (count >= 8)
        {
            change_values_sum_avx2(values, count, op, old_sum);
            return;
        }
#endif
        for (int i = 0; i < count; ++i)
        {
            old_sum = add(old_sum, values[i]);
            values[i] = op.apply(values[i]);
        }
    }

    // Positive references identify AVL branches. Negative references identify leaf blocks.
    struct Branch
    {
        std::array<int, 2> child{};
        int count = 0;
        Value sum = 0;
        Affine pending;
        int left_count = 0;
        std::uint8_t height = 0;
        bool mapped = false, reversed = false;
    };

    struct Leaf
    {
        int storage = 0, offset = 0;
        Affine pending;
        int count = 0;
        Value sum = 0;
        bool mapped = false, reversed = false;
    };

    struct Storage
    {
        std::array<Value, kWidth> values{};
        // 使用中は葉の参照数、解放後は空き領域の次の番号を持つ。
        int owners = 0;
    };

    std::vector<Value> buffer_;
    std::vector<Storage> storage_;
    int free_storage_ = -1;
    std::vector<Branch> branches_;
    std::vector<Leaf> leaves_;
    std::vector<int> free_branches_, free_leaves_;
    int root_ = 0;
    unsigned reversals_ = 0, point_changes_ = 0;
    int imbalance_ = 1;

    [[nodiscard]] int leaf_count(int ref) const { return leaves_[-ref].count; }

    [[nodiscard]] int size_of(int ref) const
    {
        if (ref == 0)
        {
            return 0;
        }
        return ref < 0 ? leaf_count(ref) : branches_[ref].count;
    }

    [[nodiscard]] Value sum_of(int ref) const
    {
        return ref < 0 ? leaves_[-ref].sum : branches_[ref].sum;
    }

    void pull(int ref)
    {
        auto &node = branches_[ref];
        const auto [left, right] = node.child;
        node.left_count = size_of(left);
        node.count = node.left_count + size_of(right);
        node.height = std::max(height(left), height(right)) + 1;
        node.sum = add(sum_of(left), sum_of(right));
    }

    template <class Node>
    static void set_action(Node &node, Affine operation)
    {
        node.sum = operation.apply(node.sum, node.count);
        node.pending = node.mapped ? operation.after(node.pending) : operation;
        node.mapped = true;
    }

    void apply_to(int ref, Affine operation)
    {
        if (ref < 0)
        {
            set_action(leaves_[-ref], operation);
        }
        else
        {
            set_action(branches_[ref], operation);
        }
    }

    void flip(int ref)
    {
        if (ref < 0)
        {
            auto &leaf = leaves_[-ref];
            leaf.reversed = !leaf.reversed;
        }
        else
        {
            auto &node = branches_[ref];
            node.reversed = !node.reversed;
            std::swap(node.child[0], node.child[1]);
            node.left_count = node.count - node.left_count;
        }
    }

    void push(int ref)
    {
        auto &node = branches_[ref];
        if (node.mapped)
        {
            apply_to(node.child[0], node.pending);
            apply_to(node.child[1], node.pending);
            node.mapped = false;
        }
        if (node.reversed)
        {
            flip(node.child[0]);
            flip(node.child[1]);
            node.reversed = false;
        }
    }

    Value *data(const Leaf &leaf) noexcept
    {
        return storage_[leaf.storage].values.data() + leaf.offset;
    }

    const Value *data(const Leaf &leaf) const noexcept
    {
        return storage_[leaf.storage].values.data() + leaf.offset;
    }

    void materialize(Leaf &leaf)
    {
        auto *values = data(leaf);
        if (leaf.mapped)
        {
            change_values(values, leaf.count, leaf.pending);
            leaf.mapped = false;
        }
        if (leaf.reversed)
        {
            std::reverse(values, values + leaf.count);
            leaf.reversed = false;
        }
    }

    int new_storage()
    {
        int slot;
        if (free_storage_ < 0)
        {
            slot = static_cast<int>(storage_.size());
            storage_.emplace_back();
        }
        else
        {
            slot = free_storage_;
            free_storage_ = storage_[slot].owners;
        }
        storage_[slot].owners = 1;
        return slot;
    }

    void release_leaf(int slot)
    {
        const auto storage = leaves_[slot].storage;
        if (--storage_[storage].owners == 0)
        {
            storage_[storage].owners = free_storage_;
            free_storage_ = storage;
        }
        free_leaves_.push_back(slot);
    }

    int leaf_handle(Leaf leaf)
    {
        int slot;
        if (free_leaves_.empty())
        {
            slot = static_cast<int>(leaves_.size());
            leaves_.emplace_back(leaf);
        }
        else
        {
            slot = free_leaves_.back();
            free_leaves_.pop_back();
            leaves_[slot] = leaf;
        }
        return -slot;
    }

    int make_leaf(std::span<const Value> values, bool align_right = false)
    {
        Leaf leaf;
        leaf.storage = new_storage();
        leaf.count = static_cast<int>(values.size());
        leaf.offset = align_right ? kWidth - leaf.count : 0;
        leaf.sum = sum_values(values.data(), leaf.count);
        std::copy(values.begin(), values.end(), data(leaf));
        return leaf_handle(leaf);
    }

    void make_room(Leaf &leaf)
    {
        // 分割でできた範囲は互いに重ならない。範囲を延ばす挿入でだけ、必要なら複製する。
        if (storage_[leaf.storage].owners != 1)
        {
            const auto previous = leaf.storage;
            const auto slot = new_storage();
            std::copy_n(data(leaf), leaf.count, storage_[slot].values.data());
            --storage_[previous].owners;
            leaf.storage = slot;
            leaf.offset = 0;
        }
        else if (leaf.offset + leaf.count == kWidth)
        {
            std::memmove(storage_[leaf.storage].values.data(), data(leaf), leaf.count * sizeof(Value));
            leaf.offset = 0;
        }
    }

    [[nodiscard]] int fresh_branch()
    {
        int slot;
        if (free_branches_.empty())
        {
            slot = static_cast<int>(branches_.size());
            branches_.emplace_back();
        }
        else
        {
            slot = free_branches_.back();
            free_branches_.pop_back();
        }
        auto &branch = branches_[slot];
        branch.mapped = branch.reversed = false;
        return slot;
    }

    [[nodiscard]] int height(int ref) const
    {
        return ref < 0 ? 1 : branches_[ref].height;
    }

    int pivot(int root, int direction)
    {
        const auto child = branches_[root].child[direction];
        push(child);
        branches_[root].child[direction] = branches_[child].child[direction ^ 1];
        branches_[child].child[direction ^ 1] = root;
        pull(root);
        pull(child);
        return child;
    }

    int balance(int root)
    {
        const auto [left, right] = branches_[root].child;
        const auto difference = height(left) - height(right);
        if (difference > imbalance_ || difference < -imbalance_)
        {
            const int direction = static_cast<int>(difference < 0);
            const auto child = branches_[root].child[direction];
            push(child);
            if (height(branches_[child].child[direction ^ 1]) > height(branches_[child].child[direction]))
            {
                branches_[root].child[direction] = pivot(child, direction ^ 1);
            }
            return pivot(root, direction);
        }
        pull(root);
        return root;
    }

    int join_at(int left, int right, int middle)
    {
        const auto difference = height(left) - height(right);
        if (difference > imbalance_)
        {
            push(left);
            branches_[left].child[1] = join_at(branches_[left].child[1], right, middle);
            return balance(left);
        }
        if (difference < -imbalance_)
        {
            push(right);
            branches_[right].child[0] = join_at(left, branches_[right].child[0], middle);
            return balance(right);
        }
        branches_[middle].child = {left, right};
        pull(middle);
        return middle;
    }

    int raw_join(int left, int right)
    {
        if (left == 0 || right == 0)
        {
            return left + right;
        }
        const int top = fresh_branch();
        return join_at(left, right, top);
    }

    std::pair<int, int> raw_split(int ref, int position)
    {
        if (position == 0)
        {
            return {0, ref};
        }
        if (position == size_of(ref))
        {
            return {ref, 0};
        }
        if (ref < 0)
        {
            auto &large = leaves_[-ref];
            // 葉を二つの範囲に分ける。元の値や遅延操作は複製せずに引き継ぐ。
            Leaf small = large;
            const int old_count = large.count;
            const bool first_is_small = position <= old_count - position;
            const bool small_at_start = first_is_small != large.reversed;
            small.count = std::min(position, old_count - position);
            if (!small_at_start)
            {
                small.offset += old_count - small.count;
            }
            small.sum = sum_values(data(small), small.count);
            if (small.mapped)
            {
                small.sum = small.pending.apply(small.sum, small.count);
            }
            if (small_at_start)
            {
                large.offset += small.count;
            }
            large.count -= small.count;
            large.sum = add(large.sum, Mod - small.sum);
            ++storage_[small.storage].owners;
            const int smaller = leaf_handle(small);
            return first_is_small ? std::pair{smaller, ref} : std::pair{ref, smaller};
        }
        push(ref);
        const auto [left, right] = branches_[ref].child;
        const int middle = branches_[ref].left_count;
        if (position < middle)
        {
            auto [first, after] = raw_split(left, position);
            return {first, join_at(after, right, ref)};
        }
        if (position > middle)
        {
            auto [before, last] = raw_split(right, position - middle);
            return {join_at(left, before, ref), last};
        }
        free_branches_.push_back(ref);
        return {left, right};
    }

    struct SplitRange
    {
        int left, inside, right;
    };

    // 二つの境界が同じ子に入る間は、一度の降下で分割する。
    SplitRange split_range(int root, int from, int to)
    {
        if (from == 0)
        {
            const auto [inside, right] = raw_split(root, to);
            return {0, inside, right};
        }
        if (to == size_of(root))
        {
            const auto [left, inside] = raw_split(root, from);
            return {left, inside, 0};
        }
        if (root < 0)
        {
            const auto [left, rest] = raw_split(root, from);
            const auto [inside, right] = raw_split(rest, to - from);
            return {left, inside, right};
        }
        push(root);
        const auto [left, right] = branches_[root].child;
        const auto boundary = branches_[root].left_count;
        if (to <= boundary)
        {
            const auto cut = split_range(left, from, to);
            if (cut.right == 0)
            {
                free_branches_.push_back(root);
                return {cut.left, cut.inside, right};
            }
            return {cut.left, cut.inside, join_at(cut.right, right, root)};
        }
        if (from >= boundary)
        {
            const auto cut = split_range(right, from - boundary, to - boundary);
            if (cut.left == 0)
            {
                free_branches_.push_back(root);
                return {left, cut.inside, cut.right};
            }
            return {join_at(left, cut.left, root), cut.inside, cut.right};
        }
        const auto [before, left_inside] = raw_split(left, from);
        const auto [right_inside, after] = raw_split(right, to - boundary);
        return {before, join_at(left_inside, right_inside, root), after};
    }

    Value leaf_sum(int ref, int from, int to) const
    {
        const auto &leaf = leaves_[-ref];
        if (leaf.reversed)
        {
            const int begin = leaf.count - to;
            to = leaf.count - from;
            from = begin;
        }
        const auto value = sum_values(data(leaf) + from, to - from);
        return leaf.mapped ? leaf.pending.apply(value, to - from) : value;
    }

    Value query(int ref, int from, int to) const
    {
        if (from == 0 && to == size_of(ref))
        {
            return sum_of(ref);
        }
        if (ref < 0)
        {
            return leaf_sum(ref, from, to);
        }
        const auto &node = branches_[ref];
        const auto [left, right] = node.child;
        const int split = node.left_count;
        const auto part = [&](int child, int l, int r)
        {
            if (node.reversed)
            {
                const auto n = size_of(child);
                return query(child, n - r, n - l);
            }
            return query(child, l, r);
        };
        Value result;
        if (to <= split)
        {
            result = part(left, from, to);
        }
        else if (from >= split)
        {
            result = part(right, from - split, to - split);
        }
        else
        {
            result = add(part(left, from, split), part(right, 0, to - split));
        }
        return node.mapped ? node.pending.apply(result, to - from) : result;
    }

    void update(int ref, int from, int to, Affine action)
    {
        if (from == 0 && to == size_of(ref))
        {
            apply_to(ref, action);
            return;
        }
        if (ref < 0)
        {
            auto &leaf = leaves_[-ref];
            materialize(leaf);
            const int count = to - from;
            auto *values = data(leaf) + from;
            Value before;
            change_values_sum(values, count, action, before);
            leaf.sum = add(add(leaf.sum, Mod - before), action.apply(before, count));
            return;
        }
        push(ref);
        const auto [left, right] = branches_[ref].child;
        const auto split = branches_[ref].left_count;
        if (from < split)
        {
            update(left, from, std::min(to, split), action);
        }
        if (to > split)
        {
            update(right, std::max(0, from - split), to - split, action);
        }
        branches_[ref].sum = add(sum_of(left), sum_of(right));
    }

    enum class InsertAt { interior, front, back, second };

    template <InsertAt Position>
    bool insert_inside(int ref, int pos, Value value)
    {
        if (ref < 0)
        {
            auto &leaf = leaves_[-ref];
            if (leaf.count == kWidth)
            {
                return false;
            }
            materialize(leaf);
            if constexpr (Position == InsertAt::front || Position == InsertAt::second)
            {
                if (leaf.offset != 0 && storage_[leaf.storage].owners == 1)
                {
                    // 前側に空きがあれば、先頭付近の要素だけを動かす。
                    if constexpr (Position == InsertAt::second)
                    {
                        auto *values = data(leaf);
                        values[-1] = values[0];
                    }
                    --leaf.offset;
                    data(leaf)[pos] = value;
                    ++leaf.count;
                    leaf.sum = add(leaf.sum, value);
                    return true;
                }
            }
            make_room(leaf);
            auto *values = data(leaf);
            if constexpr (Position != InsertAt::back)
            {
                std::copy_backward(values + pos, values + leaf.count, values + leaf.count + 1);
            }
            values[Position == InsertAt::back ? leaf.count : pos] = value;
            ++leaf.count;
            leaf.sum = add(leaf.sum, value);
            return true;
        }
        push(ref);
        auto &node = branches_[ref];
        const auto split = node.left_count;
        const bool first = Position != InsertAt::back && (Position == InsertAt::front || pos < split);
        bool inserted;
        if constexpr (Position == InsertAt::second)
        {
            inserted = first ? insert_inside<InsertAt::second>(node.child[0], 1, value)
                             : insert_inside<InsertAt::front>(node.child[1], 0, value);
        }
        else
        {
            inserted = insert_inside<Position>(node.child[!first], (Position == InsertAt::interior && !first) ? pos - split : pos, value);
        }
        if (!inserted)
        {
            return false;
        }
        node.left_count += first;
        ++node.count;
        node.sum = add(node.sum, value);
        return true;
    }

    bool erase_inside(int ref, int pos, Value &removed)
    {
        if (ref < 0)
        {
            auto &leaf = leaves_[-ref];
            if (leaf.count == 1)
            {
                return false;
            }
            materialize(leaf);
            auto *values = data(leaf);
            removed = values[pos];
            leaf.sum = add(leaf.sum, Mod - removed);
            std::move(values + pos + 1, values + leaf.count, values + pos);
            --leaf.count;
            return true;
        }
        push(ref);
        auto &node = branches_[ref];
        const auto split = node.left_count;
        const bool first = pos < split;
        if (!erase_inside(node.child[!first], pos - (first ? 0 : split), removed))
        {
            return false;
        }
        node.left_count -= first;
        --node.count;
        node.sum = add(node.sum, Mod - removed);
        return true;
    }

    void copy_out(int ref, int from, int to, Value *destination)
    {
        if (ref < 0)
        {
            auto &leaf = leaves_[-ref];
            materialize(leaf);
            std::copy_n(data(leaf) + from, to - from, destination);
            return;
        }
        push(ref);
        const auto [left, right] = branches_[ref].child;
        const auto split = branches_[ref].left_count;
        if (from < split)
        {
            copy_out(left, from, std::min(to, split), destination);
        }
        if (to > split)
        {
            copy_out(right, std::max(0, from - split), to - split, destination + std::max(0, split - from));
        }
    }

    void assign_range(int ref, int from, int to, const Value *source)
    {
        if (ref < 0)
        {
            auto &leaf = leaves_[-ref];
            std::copy_n(source, to - from, data(leaf) + from);
            leaf.sum = sum_values(data(leaf), leaf.count);
            return;
        }
        const auto [left, right] = branches_[ref].child;
        const auto split = branches_[ref].left_count;
        if (from < split)
        {
            assign_range(left, from, std::min(to, split), source);
        }
        if (to > split)
        {
            assign_range(right, std::max(0, from - split), to - split, source + std::max(0, split - from));
        }
        branches_[ref].sum = add(sum_of(left), sum_of(right));
    }

    void flatten(int ref, Value *target)
    {
        if (ref < 0)
        {
            auto &leaf = leaves_[-ref];
            materialize(leaf);
            std::copy_n(data(leaf), leaf.count, target);
            return;
        }
        push(ref);
        const auto [left, right] = branches_[ref].child;
        flatten(left, target);
        flatten(right, target + branches_[ref].left_count);
    }

    int build_balanced(std::span<const Value> values, std::size_t leaves)
    {
        if (leaves == 1)
        {
            return make_leaf(values);
        }
        const auto middle = leaves / 2;
        const auto offset = middle * kWidth;
        const auto left = build_balanced(values.first(offset), middle);
        const auto right = build_balanced(values.subspan(offset), leaves - middle);
        const int branch = fresh_branch();
        branches_[branch].child = {left, right};
        pull(branch);
        return branch;
    }

    void build(std::span<const Value> values)
    {
        root_ = values.empty() ? 0 : build_balanced(values, (values.size() - 1) / kWidth + 1);
    }

    static void check_capacity(std::size_t count)
    {
        if (count > static_cast<std::size_t>(std::numeric_limits<int>::max()))
        {
            throw std::length_error("DynamicAffineSequence: size");
        }
    }

    void reserve_blocks(std::size_t capacity)
    {
        storage_.reserve(capacity);
        branches_.reserve(capacity);
        leaves_.reserve(capacity);
        free_branches_.reserve(capacity);
        free_leaves_.reserve(capacity);
        if (branches_.empty())
        {
            branches_.emplace_back();
        }
        if (leaves_.empty())
        {
            leaves_.emplace_back();
        }
    }

    void prepare_structure()
    {
        const auto slots = std::max({branches_.size(), leaves_.size(), storage_.size()}) + 8;
        const auto capacity = std::min({branches_.capacity(), leaves_.capacity(),
                                        free_branches_.capacity(), free_leaves_.capacity(),
                                        storage_.capacity()});
        if (slots > capacity)
        {
            reserve_blocks(slots + slots / 2);
        }

        const auto count = size();
        const auto live_blocks = leaves_.size() - 1 - free_leaves_.size();
        if (live_blocks <= static_cast<std::size_t>((imbalance_ == 1 ? 3 : 4) * (count / kWidth) + 16))
        {
            return;
        }
        // Allocate the buffer before touching the current tree. A rebuild
        // uses fewer live blocks, so it fits in the already reserved slots.
        buffer_.resize(count);
        flatten(root_, buffer_.data());
        branches_.resize(1);
        leaves_.resize(1);
        free_branches_.clear();
        free_leaves_.clear();
        storage_.clear();
        free_storage_ = -1;
        build(buffer_);
    }

    void check_position(int position, bool at_end) const
    {
#ifndef NDEBUG
        if (position < 0 || position > size() || (!at_end && position == size()))
        {
            throw std::out_of_range("DynamicAffineSequence: position");
        }
#else
        (void)position;
        (void)at_end;
#endif
    }

    void check_range(int from, int to) const
    {
#ifndef NDEBUG
        if (from < 0 || from > to || to > size())
        {
            throw std::out_of_range("DynamicAffineSequence: range");
        }
#else
        (void)from;
        (void)to;
#endif
    }

public:
    DynamicAffineSequence() = default;

    explicit DynamicAffineSequence(std::span<const Value> values)
    {
        reserve(values.size());
        if (std::ranges::all_of(values, [](Value x) { return x < Mod; }))
        {
            build(values);
        }
        else
        {
            std::vector<Value> normal(values.size());
            std::ranges::transform(values, normal.begin(), [](Value x) { return x % Mod; });
            build(normal);
        }
    }

    DynamicAffineSequence(const DynamicAffineSequence &) = default;
    DynamicAffineSequence(DynamicAffineSequence &&other) noexcept { swap(other); }

    DynamicAffineSequence &operator=(DynamicAffineSequence other) noexcept
    {
        swap(other);
        return *this;
    }

    void swap(DynamicAffineSequence &other) noexcept
    {
        branches_.swap(other.branches_);
        leaves_.swap(other.leaves_);
        free_branches_.swap(other.free_branches_);
        free_leaves_.swap(other.free_leaves_);
        buffer_.swap(other.buffer_);
        storage_.swap(other.storage_);
        std::swap(free_storage_, other.free_storage_);
        std::swap(root_, other.root_);
        std::swap(reversals_, other.reversals_);
        std::swap(point_changes_, other.point_changes_);
        std::swap(imbalance_, other.imbalance_);
    }

    [[nodiscard]] int size() const noexcept { return size_of(root_); }
    [[nodiscard]] bool empty() const noexcept { return root_ == 0; }

    void reserve(std::size_t count)
    {
        check_capacity(count);
        reserve_blocks(3 * (count / kWidth) + 24);
    }

    void insert(int position, Value value)
    {
        check_position(position, true);
        const auto current_size = size();
        check_capacity(static_cast<std::size_t>(current_size) + 1);
        point_changes_ += point_changes_ != std::numeric_limits<unsigned>::max();
        value %= Mod;
        if (root_ != 0)
        {
            const bool inserted = position == 0 ? insert_inside<InsertAt::front>(root_, position, value)
                : position == current_size ? insert_inside<InsertAt::back>(root_, position, value)
                : position == 1 ? insert_inside<InsertAt::second>(root_, position, value)
                : insert_inside<InsertAt::interior>(root_, position, value);
            if (inserted)
            {
                return;
            }
        }
        prepare_structure();
        const auto [left, right] = raw_split(root_, position);
        root_ = raw_join(raw_join(left, make_leaf({&value, 1}, position <= 1)), right);
    }

    void erase(int position)
    {
        check_position(position, false);
        point_changes_ += point_changes_ != std::numeric_limits<unsigned>::max();
        prepare_structure();
        Value removed;
        if (erase_inside(root_, position, removed))
        {
            return;
        }
        const auto [left, tail] = raw_split(root_, position);
        const auto [one, right] = raw_split(tail, 1);
        release_leaf(-one);
        root_ = raw_join(left, right);
    }

    void reverse(int from, int to)
    {
        check_range(from, to);
        if (to - from <= 1)
        {
            return;
        }
        if (to - from <= kShortReverse)
        {
            std::array<Value, kShortReverse> values;
            copy_out(root_, from, to, values.data());
            std::reverse(values.begin(), values.begin() + (to - from));
            assign_range(root_, from, to, values.data());
            return;
        }
        if (imbalance_ == 1)
        {
            reversals_ += reversals_ != std::numeric_limits<unsigned>::max();
            // 長い反転が続くときは、許す高さの差を広げて再結合時の回転を減らす。
            if (reversals_ >= 256 && reversals_ >= point_changes_ / 2)
            {
                imbalance_ = 8;
            }
        }
        prepare_structure();
        const auto [left, middle, right] = split_range(root_, from, to);
        flip(middle);
        root_ = raw_join(raw_join(left, middle), right);
    }

    void apply(int from, int to, Value a, Value b)
    {
        check_range(from, to);
        if (from != to)
        {
            update(root_, from, to, {a % Mod, b % Mod});
        }
    }

    [[nodiscard]] Value sum(int from, int to) const
    {
        check_range(from, to);
        return from == to ? 0 : query(root_, from, to);
    }
};
