#pragma once
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <span>
#include <vector>
// 0 以上の整数を 1 つずつ足しながら、その一部の和で作れる数を全部持つ (部分和問題)。
//   ReachableSums s(total): 1 つも足していない状態で始める (作れる数は 0 だけ)。足す数の合計が先に分かるなら total に渡すと、表を伸ばし直さずに済む。
//   add(v): v を足し、新しく作れるようになった数の列を返す。並びは決まっていない。次に add を呼ぶまで有効。
//   contains(x): x を作れるか。
//   first(x): x を作れるようになったのが、何回目の add か (0 は 0 回)。作れなければ -1。
//   pick(x): 和が x になる選び方を 1 つ、add の番号 (0 始まり) の昇順で返す。x は作れること。
//   prev(x)、next(x): x 以下、x 以上で、いちばん近い作れる数。無ければ -1。
//   total(): 足した数の合計。2^30 以下であること。
// 合計を S とすると、add は全部合わせて O(S)、contains と first は O(1)、pick は選ぶ個数、prev と next は動く距離の 1/64 に比例する。メモリはおよそ 4 S バイト。
// 方法は Um_nik の記事による。v を足して増える数を、直前に足した数 u を間隔とする等差数列に分けると、どの列の先頭も、直前の add で増えた数 p を使って p + u か total() - p と書ける。
// https://codeforces.com/blog/entry/160077
// 直前に増えた数が多いときは、作れる数の bit の列を v だけずらして求めるほうが速いので、語の数と比べて選ぶ。
class ReachableSums {
 using u64= unsigned long long;
 static constexpr unsigned NEVER= -1;
 std::vector<unsigned> first_;
 std::vector<u64> bits_;
 std::vector<int> items_, last_, now_;  // last_ の先頭の size_ 個が、直前の add で増えた数
 int total_= 0, size_= 0, step_= 0;     // step_ は、直前に足した 0 でない数
public:
 explicit ReachableSums(int total= 0): first_(std::size_t(total) + 1, NEVER), bits_(std::size_t(total) / 64 + 1) { first_[0]= 0, bits_[0]= 1; }
 std::span<const int> add(int v) {
  assert(0 <= v && v <= (1 << 30) - total_);
  items_.push_back(v);
  if (v == 0) return {};
  const unsigned i= unsigned(items_.size());
  const int top= total_ + v, u= step_;
  if (first_.size() <= std::size_t(top)) first_.resize(std::max(std::size_t(top) + 1, 2 * first_.size()), NEVER), bits_.resize(first_.size() / 64 + 1);
  unsigned* const f= first_.data();
  u64* const b= bits_.data();
  int cnt= 0;
  const auto room= [&](int more) {
   if (now_.size() < std::size_t(cnt + more)) now_.resize(std::max(std::size_t(cnt + more), 2 * now_.size()));
  };
  if (u == 0 || top / 64 < 4ll * size_) {
   const int q= v / 64, s= v % 64;
   for (int k= top / 64; k >= q; --k) {
    u64 t= b[k - q] << s;
    if (s && k > q) t|= b[k - q - 1] >> (64 - s);
    if (t&= ~b[k]; !t) continue;
    b[k]|= t, room(64);
    for (int* const to= now_.data(); t; t&= t - 1) {
     const int x= 64 * k + std::countr_zero(t);
     to[cnt++]= x, f[x]= i;
    }
   }
  } else {
   const auto run= [&](int x) {
    for (; x <= top && f[x] == NEVER && f[x - v] < i; x+= u) room(1), now_[cnt++]= x, f[x]= i, b[x / 64]|= u64(1) << (x % 64);
   };
   for (int j= 0; j < size_; ++j) {
    const int p= last_[j];
    if (p + u >= v) run(p + u);
    if (top - p >= v) run(top - p);
   }
  }
  total_= top, size_= cnt, step_= v, last_.swap(now_);
  return {last_.data(), std::size_t(size_)};
 }
 int total() const { return total_; }
 bool contains(int x) const { return 0 <= x && x <= total_ && first_[x] != NEVER; }
 int first(int x) const { return contains(x) ? int(first_[x]) : -1; }
 std::vector<int> pick(int x) const {
  assert(contains(x));
  std::vector<int> r;
  for (; x; x-= items_[r.back()]) r.push_back(int(first_[x]) - 1);
  std::reverse(r.begin(), r.end());
  return r;
 }
 int prev(int x) const {
  if (x < 0 || x >= total_) return x < 0 ? -1 : total_;
  int k= x / 64;
  u64 t= bits_[k] & (~0ull >> (63 - x % 64));
  while (!t) t= bits_[--k];
  return 64 * k + 63 - std::countl_zero(t);
 }
 int next(int x) const {
  if (x <= 0 || x > total_) return x <= 0 ? 0 : -1;
  int k= x / 64;
  u64 t= bits_[k] & (~0ull << (x % 64));
  while (!t) t= bits_[++k];
  return 64 * k + std::countr_zero(t);
 }
};
