#pragma once
#include <algorithm>
#include <bit>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>
// 長方形の加算と点の取得を、全部の操作を先に受け取ってまとめて解く形 (オフライン)。加算する長方形を初期のものも
// 含めて 1 本の列に時間順で並べ、問いには「その時点で加算済みの長方形の数」を時刻として持たせる。時刻 [0, t) を
// 2 の冪の幅の区間 [end - width, end) に分け (2 進カウンタの分割統治)、end を 1 から順に、区間の x と y の辺を
// 併合しながら、問いのある区間では辺を x の順に Fenwick に載せ、問いを x で走査して y の和を読む。x が問いの点
// 以下の辺を先に処理するので、右端の辺で長方形が外れる。全体で O((N + Q) log(N + Q))。
// 座標は、32 bit に収まるなら符号をずらして unsigned の鍵にして基数ソートを使い、収まらない 64 bit の座標は
// 比較のソートに落とす。W は + と - のある型 (可換群) を受ける。
// 出どころ: Library Checker の提出 393933 (https://judge.yosupo.jp/submission/393933) の方法。
// 全部の操作を先に渡せるなら、オンラインの RectangleAddPointGet (neo/base/ds/2d/RectangleAddPointGet.hpp) より速い。
template <class T= int, class W= long long> class OfflineRectangleAddPointGet {
 static_assert(std::is_integral_v<T>, "OfflineRectangleAddPointGet の座標 T は整数の型");
 public:
  // 長方形 [l, r) × [d, u) に w を足す。中身が空の長方形 (l >= r か d >= u) は捨てる。
  [[gnu::always_inline]] void add(T l, T d, T r, T u, W w) {
   if(!(l < r && d < u)) return;
   rects_.push_back({l, d, r, u}), weights_.push_back(std::move(w));
  }
  // その時点の点 (x, y) の値を問い、問いの番号 (0 始まり) を返す。
  [[gnu::always_inline]] int get(T x, T y) {
   queries_.push_back({x, y, (unsigned)rects_.size()});
   return (int)queries_.size() - 1;
  }
  // 問いの番号の順に、点の値を返す。
  std::vector<W> solve() const {
   std::vector<W> ans(queries_.size());
   if(rects_.empty() || queries_.empty()) return ans;
   if constexpr(sizeof(T) <= 4) run_with<unsigned>(ans);
   else if(fits_unsigned_key()) run_with<unsigned>(ans);
   else run_with<T>(ans);
   return ans;
 }
 private:
  struct Rect {
   T l, d, r, u;
  };
  struct Query {
   T x, y;
   unsigned time;
  };
  // 辺 (id の最下位 bit が 0 なら左か下、1 なら右か上) と、区間へ振り分けた問い (id は問いの番号)。
  template <class Key> struct Event {
   Key coord;
   unsigned id;
  };
  struct Fenwick {
   std::vector<W> bit;
   explicit Fenwick(unsigned n): bit(std::size_t(n) + 1) {}
   [[gnu::always_inline]] void add(unsigned i, const W& v) {
    const unsigned n= (unsigned)bit.size();
    for(++i; i < n; i+= i & -i) bit[i]+= v;
   }
   [[gnu::always_inline]] W sum(unsigned i) const {
    W s= W();
    for(; i; i&= i - 1) s+= bit[i];
    return s;
   }
  };
  std::vector<Rect> rects_;
  std::vector<W> weights_;
  std::vector<Query> queries_;
  // 座標を鍵に直す。unsigned の鍵は符号をずらした順序を保つ写像で、値が 32 bit に収まる座標だけに使う。
  template <class Key> [[gnu::always_inline]] static Key key_of(T x) {
   if constexpr(std::is_same_v<Key, unsigned>) return (unsigned)x ^ (std::is_signed_v<T> ? 0x80000000u : 0u);
   else return x;
  }
  // 座標がすべて 32 bit に収まり、符号をずらした unsigned の鍵にできるか。4 byte 以下の型では常に真。
  bool fits_unsigned_key() const {
   if constexpr(sizeof(T) <= 4) return true;
   else if constexpr(std::is_signed_v<T>) {
    constexpr T lo= std::numeric_limits<int>::min(), hi= std::numeric_limits<int>::max();
    for(const Rect& e: rects_)
     if(e.l < lo || e.d < lo || e.r < lo || e.u < lo || e.l > hi || e.d > hi || e.r > hi || e.u > hi) return false;
    for(const Query& e: queries_)
     if(e.x < lo || e.y < lo || e.x > hi || e.y > hi) return false;
   } else {
    constexpr T hi= std::numeric_limits<unsigned>::max();
    for(const Rect& e: rects_)
     if(e.l > hi || e.d > hi || e.r > hi || e.u > hi) return false;
    for(const Query& e: queries_)
     if(e.x > hi || e.y > hi) return false;
   }
   return true;
  }
  template <class Key> static bool coord_less(const Event<Key>& a, const Event<Key>& b) { return a.coord < b.coord; }
  // 問いの列を座標の昇順に安定に並べ直す。unsigned の鍵のときだけ 16 bit ずつ 2 桁の基数ソートを使う。
  static void arrange(std::vector<Event<unsigned>>& v) {
   const std::size_t n= v.size();
   if(n < (std::size_t(1) << 13)) {
    std::stable_sort(v.begin(), v.end(), coord_less<unsigned>);
    return;
   }
   constexpr unsigned B= 1u << 16;
   std::vector<unsigned> low(B), high(B);
   for(const Event<unsigned>& e: v) ++low[e.coord & (B - 1)], ++high[e.coord >> 16];
   for(unsigned i= 1; i < B; ++i) low[i]+= low[i - 1], high[i]+= high[i - 1];
   std::vector<Event<unsigned>> tmp(n);
   for(std::size_t i= n; i--;) tmp[--low[v[i].coord & (B - 1)]]= v[i];
   for(std::size_t i= n; i--;) v[--high[tmp[i].coord >> 16]]= tmp[i];
  }
  template <class Key> static void arrange(std::vector<Event<Key>>& v) {
   std::stable_sort(v.begin(), v.end(), coord_less<Key>);
  }
  // v[b, m) と v[m, e) を座標の昇順に安定に併合する。左半分を buf に写してから前へ詰める。
  template <class Key> static void merge_ranges(std::vector<Event<Key>>& v, std::size_t b, std::size_t m, std::size_t e, std::vector<Event<Key>>& buf) {
   std::copy(v.begin() + b, v.begin() + m, buf.begin());
   const std::size_t ln= m - b;
   std::size_t i= 0, j= m, k= b;
   while(i < ln && j < e) {
    if(v[j].coord < buf[i].coord) v[k++]= std::move(v[j++]);
    else v[k++]= std::move(buf[i++]);
   }
   while(i < ln) v[k++]= std::move(buf[i++]);
  }
  // 座標を Key に直して解く。問いは時刻の 2 進の分解の区間に振り分け、区間ごとに x で走査する。
  template <class Key> void run_with(std::vector<W>& ans) const {
   const unsigned n= (unsigned)rects_.size(), q= (unsigned)queries_.size();
   std::vector<Event<Key>> xe(2 * std::size_t(n)), ye(2 * std::size_t(n));
   for(unsigned i= 0; i < n; ++i) {
    const Rect& e= rects_[i];
    xe[2 * i]= {key_of<Key>(e.l), 2 * i}, xe[2 * i + 1]= {key_of<Key>(e.r), 2 * i + 1};
    ye[2 * i]= {key_of<Key>(e.d), 2 * i}, ye[2 * i + 1]= {key_of<Key>(e.u), 2 * i + 1};
   }
   std::vector<std::vector<Event<Key>>> bx(n), by(n);
   for(unsigned i= 0; i < q; ++i) {
    const Query& e= queries_[i];
    if(e.time == 0) continue;
    const unsigned end= (unsigned)std::bit_floor(e.time);
    bx[end - 1].push_back({key_of<Key>(e.x), i}), by[end - 1].push_back({key_of<Key>(e.y), i});
   }
   std::vector<Event<Key>> buf(n);
   std::vector<unsigned> yrank(2 * std::size_t(n)), yend(q);
   for(unsigned end= 1; end <= n; ++end) {
    const unsigned width= end & -end;
    for(unsigned half= 1; half < width; half<<= 1) {
     const std::size_t b= 2 * std::size_t(end - 2 * half), m= 2 * std::size_t(end - half), e= 2 * std::size_t(end);
     merge_ranges(xe, b, m, e, buf), merge_ranges(ye, b, m, e, buf);
    }
    std::vector<Event<Key>>& qx= bx[end - 1];
    if(qx.empty()) continue;
    std::vector<Event<Key>>& qy= by[end - 1];
    // end が 2 の冪なら区間は 0 から始まるので、問いは振り分けた順 (番号の順) のまま。
    if(end == width) arrange(qx), arrange(qy);
    const unsigned eb= 2 * (end - width), ee= 2 * end;
    // 区間の y の辺の順位と、問いの y 以下の辺の数。
    unsigned ny= 0;
    Key last{};
    for(unsigned i= eb; i < ee; ++i) {
     if(i == eb || last != ye[i].coord) last= ye[i].coord, ++ny;
     yrank[ye[i].id]= ny - 1;
    }
    unsigned j= eb, below= 0;
    for(const Event<Key>& pt: qy) {
     while(j < ee && ye[j].coord <= pt.coord) {
      const Key c= ye[j].coord;
      ++below;
      do ++j;
      while(j < ee && ye[j].coord == c);
     }
     yend[pt.id]= below;
    }
    Fenwick fen(ny);
    unsigned i= eb;
    for(const Event<Key>& pt: qx) {
     while(i < ee && xe[i].coord <= pt.coord) {
      const unsigned id= xe[i++].id, r= id >> 1;
      W w= weights_[r];
      if(id & 1) w= -w;
      fen.add(yrank[2 * r], w);
      fen.add(yrank[2 * r + 1], -w);
     }
     ans[pt.id]+= fen.sum(yend[pt.id]);
    }
    // 残りの時刻を次の区間へ移す。区間は 1 つ前の並びを保つので、移した先でも座標の順に並んでいる。
    for(const Event<Key>& pt: qx) {
     const unsigned rest= queries_[pt.id].time - end;
     if(rest) bx[end + (unsigned)std::bit_floor(rest) - 1].push_back(pt);
    }
    for(const Event<Key>& pt: qy) {
     const unsigned rest= queries_[pt.id].time - end;
     if(rest) by[end + (unsigned)std::bit_floor(rest) - 1].push_back(pt);
    }
    qx.clear(), qy.clear();
   }
  }
};
