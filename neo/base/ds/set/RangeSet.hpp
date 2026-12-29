#pragma once
// 閉区間 [l, r] の集合。重なる区間は併合し、merge が true なら隣接する区間も併合する。
// 区間は左端を鍵にした map に、重ならない形で持つ。節の確保は NodeAlloc (全部の集合で共有するプール) から行う。
// 入れる区間が既存の区間に収まっているときは何もせずに返り、右へ伸ばすだけなら値を書き換える。
//
// insert は新しく覆われた点の数、erase は覆われなくなった点の数を返す。
// covered_by は点 (または区間) を含む区間を返し、無ければ l > r の空の区間を返す。
#include <cstddef>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <type_traits>
#include <utility>
#include "neo/base/core/util/node_alloc.hpp"

template <class Int, bool merge = true> class RangeSet {
 private:
  // 点の数は符号なしで足し引きする。座標が型の端にあっても桁あふれが未定義にならず、Int に収まる数は正しく出る。
  using U = std::make_unsigned_t<Int>;
  static U count(Int l, Int r) { return U(U(r) - U(l) + U(1)); }

 public:
  struct Section {
    Int l, r;
    Int length() const { return Int(count(l, r)); }
    operator bool() const { return l <= r; }
  };

 private:
  static constexpr Int GAP = merge ? 1 : 0;
  using Map = std::map<Int, Int, std::less<Int>, NodeAlloc<std::pair<const Int, Int>>>;
  Map mp_;  // 区間の左端 -> 右端

  static Section empty_section() { return {1, 0}; }
  static Int sub(Int a, Int b) {  // a - b。あふれないように下限で止める
    constexpr Int lo = std::numeric_limits<Int>::min();
    return a < lo + b ? lo : a - b;
  }
  static Int add(Int a, Int b) {
    constexpr Int hi = std::numeric_limits<Int>::max();
    return a > hi - b ? hi : a + b;
  }

 public:
  size_t size() const { return mp_.size(); }

  // [l, r] を含む区間。無ければ空。
  Section covered_by(Int l, Int r) const {
    auto it = mp_.upper_bound(l);
    if (it == mp_.begin()) return empty_section();
    --it;
    if (it->second < l || r > it->second) return empty_section();
    return {it->first, it->second};
  }
  Section covered_by(Int x) const { return covered_by(x, x); }
  Section covered_by(const Section &s) const { return covered_by(s.l, s.r); }

  // [l, r] を入れて、新しく覆われた点の数を返す。
  Int insert(Int l, Int r) {
    if (r < l) return 0;
    // 既に覆われているなら、消して入れ直さずに返す。
    auto up = mp_.upper_bound(l);
    if (up != mp_.begin()) {
      auto p = std::prev(up);
      if (p->second >= r) return 0;
      // 1 つの区間に右から触れて伸ばすだけなら、値を書き換える (鍵は変えずに済む)。
      if (p->second >= sub(l, GAP)) {
        auto nx = std::next(p);
        if (nx == mp_.end() || nx->first > add(r, GAP)) {
          const U add_len = U(U(r) - U(p->second));
          p->second = r;
          return Int(add_len);
        }
      }
    }
    auto it = mp_.lower_bound(sub(l, GAP));
    if (it != mp_.begin()) {
      auto p = std::prev(it);
      if (p->second >= sub(l, GAP)) it = p;
    }
    Int nl = l, nr = r;
    U covered = 0;
    while (it != mp_.end() && it->first <= add(r, GAP)) {
      if (it->first < nl) nl = it->first;
      if (it->second > nr) nr = it->second;
      covered += count(it->first, it->second);
      it = mp_.erase(it);
    }
    mp_.emplace(nl, nr);
    return Int(U(count(nl, nr) - covered));
  }
  Int insert(Int x) { return insert(x, x); }
  Int insert(const Section &s) { return insert(s.l, s.r); }

  // [l, r] を消して、覆われなくなった点の数を返す。
  Int erase(Int l, Int r) {
    if (r < l) return 0;
    auto it = mp_.upper_bound(l);
    if (it != mp_.begin()) {
      auto p = std::prev(it);
      if (p->second >= l) it = p;
    }
    U removed = 0;
    while (it != mp_.end() && it->first <= r) {
      const Int a = it->first, b = it->second;
      it = mp_.erase(it);
      const Int lo = a > l ? a : l, hi = b < r ? b : r;
      if (lo <= hi) removed += count(lo, hi);
      if (a < l) mp_.emplace(a, sub(l, 1));
      if (b > r) mp_.emplace(add(r, 1), b);
    }
    return Int(removed);
  }
  Int erase(Int x) { return erase(x, x); }

  // x 以上で集合に無い最小の値。隣接する区間が併合されていなければ (merge = false)、右に続く区間も辿る。
  Int mex(Int x) const {
    auto it = mp_.upper_bound(x);
    if (it == mp_.begin()) return x;
    --it;
    if (it->second < x) return x;
    Int r = it->second;
    for (++it; it != mp_.end() && it->first == add(r, 1); ++it) r = it->second;
    return add(r, 1);
  }

  struct const_iterator {
    using iterator_category = std::forward_iterator_tag;
    using value_type = Section;
    using difference_type = std::ptrdiff_t;
    using pointer = const Section *;
    using reference = Section;
    typename Map::const_iterator it;
    Section operator*() const { return {it->first, it->second}; }
    const_iterator &operator++() {
      ++it;
      return *this;
    }
    const_iterator operator++(int) {
      const_iterator t = *this;
      ++it;
      return t;
    }
    bool operator==(const const_iterator &o) const { return it == o.it; }
    bool operator!=(const const_iterator &o) const { return it != o.it; }
  };
  const_iterator begin() const { return const_iterator{mp_.begin()}; }
  const_iterator end() const { return const_iterator{mp_.end()}; }
};
