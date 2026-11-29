#pragma once
#include <algorithm>
#include <cstddef>
#include <map>
#include <vector>
// 不偏ゲーム (左右どちらの手番でも打てる手が同じゲーム) の Grundy 数を、再帰とメモで求める型。
// Game はゲームの状態の型で、std::map の鍵にできること (operator< があること)。F は Game を受けて
// std::vector<Game> (そこから 1 手で移れる状態の並び) を返すもの。eval(g) は g の Grundy 数を返し、
// 同じ状態を 2 回目からはメモした値を返す。Grundy 数は、移れる状態の Grundy 数に現れない最小の非負整数 (mex)。
// 状態の数を S、1 つの状態から移れる手の数の最大を M とすると、メモの引きが O(log S)、mex が O(M log M) なので、
// 全体で O(S M (log S + log M))。今の Library の game/ImpartialGame.hpp と同じ口 (eval、mex) で、同じ値を返す。
template <typename Game, typename F> struct ImpartialGame {
 std::map<Game, unsigned> mp;
 F f;  // : Game -> std::vector<Game>
 // 並びに現れない最小の非負整数。並びは書き換えてよい (整列して重複を除く)。
 [[gnu::always_inline]] static unsigned mex(std::vector<unsigned> s) {
  std::sort(s.begin(), s.end());
  s.erase(std::unique(s.begin(), s.end()), s.end());
  const unsigned n= s.size();
  for(unsigned i= 0; i < n; ++i)
   if(s[i] != i) return i;
  return n;
 }
 [[gnu::always_inline]] ImpartialGame(const F& func): f(func) {}
 unsigned eval(Game g) {
  if(auto it= mp.find(g); it != mp.end()) return it->second;
  std::vector<unsigned> s;
  for(const auto& next: f(g)) s.emplace_back(eval(next));
  const unsigned ret= mex(std::move(s));
  mp.emplace(g, ret);
  return ret;
 }
};
