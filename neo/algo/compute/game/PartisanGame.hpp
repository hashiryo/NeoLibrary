#pragma once
#include <map>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/DyadicRational.hpp"
// 非不偏ゲーム (左と右で打てる手が違うゲーム) の値を、Conway の 2 進有理数 (DyadicRational) で求める型。
// Game はゲームの状態の型で、std::map の鍵にできること (operator< があること)。F は Game を受けて
// std::pair<std::vector<Game>, std::vector<Game>> (左が打てる手の並びと、右が打てる手の並び) を返すもの。
// eval(g) は g の値を返し、同じ状態を 2 回目からはメモした値を返す。値は {左の手の値 | 右の手の値} の
// いちばん簡単な 2 進有理数 (Conway の simplicity rule) で、DyadicRational のコンストラクタが計算する。
// 状態の数を S、1 つの状態から移れる手の数の最大を M とすると、メモの引きが O(log S)、値の計算が
// O(M) なので、全体で O(S M log S)。今の Library の game/PartisanGame.hpp と同じ口 (eval) で、同じ値を返す。
template <typename Game, typename F> class PartisanGame {
 std::map<Game, DyadicRational> mp;
 F f;  // : Game -> std::pair<std::vector<Game>, std::vector<Game>>
public:
 [[gnu::always_inline]] PartisanGame(const F& func): f(func) {}
 DyadicRational eval(Game g) {
  if(auto it= mp.find(g); it != mp.end()) return it->second;
  auto [left_games, right_games]= f(g);
  std::vector<DyadicRational> left, right;
  left.reserve(left_games.size());
  right.reserve(right_games.size());
  for(const auto& gl: left_games) left.emplace_back(eval(gl));
  for(const auto& gr: right_games) right.emplace_back(eval(gr));
  const DyadicRational ret(left, right);
  mp.emplace(g, ret);
  return ret;
 }
};
