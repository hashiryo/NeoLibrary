#pragma once
#include <cassert>
#include <utility>
#include <vector>
// 時間 (添字) の分割統治 (CDQ divide and conquer)。添字 0..n-1 の列を半分に分け、左半分 [l, m) が
// 右半分 [m, r) に与える寄与を cross(l, m, r) で処理する。外側の分け方だけを持ち、内側 (並べ方と、
// 足す構造) は cross に書く。再帰はせず、根に近い段の節から順に回す。
//   cdq(n, cross);     // [0, n)
//   cdq(l, r, cross);  // [l, r)
// cross は、幅 2 以上の節ごとに 1 回ずつ、左の節から呼ばれる。呼ぶ順は根に近い段から順で、同じ段の節どうしでは左が先 (段の中では幅がそろわないことがある)。
// cross は自分が足したものを自分で戻し、ほかの呼び出しと状態を共有しない。
// そうすれば、各節の寄与は互いに独立に足せる (3 次元の半順序なら、cross の中で 2 つ目の座標で並べ替えて BIT に足し、呼び出しの終わりに戻す)。
// 節の数は高々 2n - 1 で、cross の呼び出しは高々 n - 1 回。
template <class Cross>
void cdq(int l, int r, const Cross& cross) {
 assert(0 <= l && l <= r);
 if(r - l < 2) return;
 std::vector<std::pair<int, int>> cur, nxt;
 cur.emplace_back(l, r);
 while(!cur.empty()) {
  nxt.clear();
  for(const auto& [a, b]: cur) {
   const int m= a + (b - a) / 2;
   cross(a, m, b);
   if(m - a > 1) nxt.emplace_back(a, m);
   if(b - m > 1) nxt.emplace_back(m, b);
  }
  cur.swap(nxt);
 }
}
template <class Cross>
void cdq(int n, const Cross& cross) {
 cdq(0, n, cross);
}
