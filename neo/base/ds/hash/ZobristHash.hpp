#pragma once
// 集合や多重集合の指紋 (Zobrist ハッシュ)。鍵 (std::uint64_t) を 2 つの 64 bit 値の組 Value に写す。
//   ZobristHash hash;           // 乱数から種を選ぶ
//   ZobristHash hash(seed);     // 種を指定する (constexpr)
//   ZobristHash::Value h = hash(key);
// Value は ^ と + と - でまとめられる。集合では所属が切り替わるときに ^、多重集合では追加と削除に + と - を使う。
// 対応表は持たず、鍵ごとに 1 回の計算で値を出す。比べる 2 つの指紋は同じ対応で作ること。一致には衝突の可能性がある。
// reinsirk の sirkit-cpp-library の DataStructure/Zobrist_Hash.cpp (CC0-1.0) の写し。
// 変えた所: 名前空間 sirkit を外し、混ぜる式は base/core/util/splitmix64.hpp の mix、種は util/rng.hpp の rng() から作る。
// AtCoder ABC250 E の提出が使う。中のコメントと書式は元のまま。
// Library: DataStructure/Zobrist_Hash.cpp
// SPDX-License-Identifier: CC0-1.0 AND LicenseRef-SplitMix64-Public-Domain
// SplitMix64の最終混合: https://prng.di.unimi.it/splitmix64.c（LICENSES/LicenseRef-SplitMix64-Public-Domain.txt）
// 参考（集合の照合）: https://atcoder.jp/contests/abc250/editorial/3933
// ドキュメント: https://github.com/reinsirk/sirkit-cpp-library/blob/main/Document/zobrist_hash.md
//
// API一覧
// ZobristHash()/ZobristHash(seed): 乱数源から種を選ぶ／uint64_tの種を指定する。O(1)。
// operator()(key): uint64_tのキーに対応するZobristHash::Valueを返す。O(1)、対応表の保持は不要。
// ZobristHash::Value{first,second}: 2個の64ビット値。Value{}は空の指紋。
//   ^/^=は各成分のXOR、+/-/+=/-=は各成分の法2^64での加減算、==/!=は両成分の比較。各O(1)。
//   集合では所属が切り替わるときにXOR、多重集合では追加・削除のたびに加減算する。
//   照合では同じ対応を使う。指紋の一致には衝突の可能性がある。

#include <cstdint>
#include "neo/base/core/util/rng.hpp"
#include "neo/base/core/util/splitmix64.hpp"

class ZobristHash
{
public:
    struct Value
    {
        std::uint64_t first = 0;
        std::uint64_t second = 0;

        friend constexpr bool operator==(const Value &left, const Value &right) noexcept
        {
            return left.first == right.first && left.second == right.second;
        }

        constexpr Value &operator^=(Value other) noexcept
        {
            first ^= other.first;
            second ^= other.second;
            return *this;
        }

        constexpr Value &operator+=(Value other) noexcept
        {
            first += other.first;
            second += other.second;
            return *this;
        }

        constexpr Value &operator-=(Value other) noexcept
        {
            first -= other.first;
            second -= other.second;
            return *this;
        }

        friend constexpr Value operator^(Value left, Value right) noexcept
        {
            return left ^= right;
        }

        friend constexpr Value operator+(Value left, Value right) noexcept
        {
            return left += right;
        }

        friend constexpr Value operator-(Value left, Value right) noexcept
        {
            return left -= right;
        }
    };

    ZobristHash()
    {
        first_seed_ = rng();
        second_seed_ = rng();
    }

    explicit constexpr ZobristHash(std::uint64_t seed) noexcept
        : first_seed_(static_cast<std::uint64_t>(splitmix64_internal::mix(seed + kSeedStep))),
          second_seed_(static_cast<std::uint64_t>(splitmix64_internal::mix(seed + 2 * kSeedStep)))
    {}

    [[nodiscard]] constexpr Value operator()(std::uint64_t key) const noexcept
    {
        return {static_cast<std::uint64_t>(splitmix64_internal::mix(key + first_seed_)),
                static_cast<std::uint64_t>(splitmix64_internal::mix(key ^ second_seed_))};
    }

private:
    static constexpr std::uint64_t kSeedStep = 0x9e3779b97f4a7c15ULL;

    std::uint64_t first_seed_;
    std::uint64_t second_seed_;
};
