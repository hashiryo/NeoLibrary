#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <vector>
#include "neo/base/core/util/Rollbackable.hpp"
// 巻き戻しつきの Mo's algorithm (rollback Mo)。区間 [l, r) のクエリを集め、追加だけをして、クエリごとに一時的に足した
// ぶんを巻き戻す。削除で答えを戻せないもの (最大値、最頻値など) に使う。
//   RollbackMo mo;
//   mo.query(l, r);
//   mo.run(add, undo, out);       // undo() で 1 つずつ外す
//   mo.run(s, add, out);          // 状態 s の time() と rollback(t) で戻す
// add(i) は i を足す。undo() は直前に足したものを 1 つ外す (LIFO)。各ブロックの終わりに、そのブロックで
// 足したものを全部 undo() して空に戻す。状態は run の前と各ブロックの始まりで空にしておく。
// s を受ける形は、ブロックの始まりで t = s.time() を取り、そこまで s.rollback(t) で戻す。状態が空でなくても、
// 足しても履歴を積まない操作があってもよい。add(s, i) は状態 s に i を足す。
// 計算量は O(N sqrt(Q) T) で、T は add か undo (rollback) 1 回の計算量。
struct RollbackMo {
 std::vector<int> ql_, qr_;
 int n_= 0;
 void query(int l, int r) {
  assert(0 <= l && l <= r);
  ql_.push_back(l), qr_.push_back(r);
  if(n_ < r) n_= r;
 }
 int size() const { return (int)ql_.size(); }
 bool empty() const { return ql_.empty(); }
 template <class Add, class Undo, class Out>
 void run(const Add& add, const Undo& undo, const Out& out) const {
  const int q= (int)ql_.size();
  if(q == 0) return;
  int bs= n_ / std::max(1, (int)std::sqrt((double)q));
  if(bs < 1) bs= 1;
  std::vector<int> ord(q), lb(q);
  std::iota(ord.begin(), ord.end(), 0);
  for(int i= 0; i < q; ++i) lb[i]= ql_[i] / bs;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) {
   if(lb[a] != lb[b]) return lb[a] < lb[b];
   return qr_[a] < qr_[b];
  });
  for(int i= 0; i < q;) {
   const int bb= lb[ord[i]];
   const int be= std::min(n_, (bb + 1) * bs);
   int j= i;
   while(j < q && lb[ord[j]] == bb) ++j;
   int rcur= be, kept= 0;
   for(int k= i; k < j; ++k) {
    const int id= ord[k], l= ql_[id], r= qr_[id];
    if(r <= be) {
     int cnt= 0;
     for(int x= l; x < r; ++x) add(x), ++cnt;
     out(id);
     while(cnt--) undo();
    } else {
     while(rcur < r) add(rcur++), ++kept;
     int cnt= 0;
     for(int x= l; x < be; ++x) add(x), ++cnt;
     out(id);
     while(cnt--) undo();
    }
   }
   while(kept--) undo();
   i= j;
  }
 }
 // 状態 s が time() と rollback(t) を持つ (Rollbackable) ときに、undo を数える代わりに時刻で戻す形。
 // add(s, i) は状態 s に i を足す。out(id) は 1 引数のまま。
 template <Rollbackable S, class Add, class Out>
 void run(S& s, const Add& add, const Out& out) const {
  const int q= (int)ql_.size();
  if(q == 0) return;
  int bs= n_ / std::max(1, (int)std::sqrt((double)q));
  if(bs < 1) bs= 1;
  std::vector<int> ord(q), lb(q);
  std::iota(ord.begin(), ord.end(), 0);
  for(int i= 0; i < q; ++i) lb[i]= ql_[i] / bs;
  std::sort(ord.begin(), ord.end(), [&](int a, int b) {
   if(lb[a] != lb[b]) return lb[a] < lb[b];
   return qr_[a] < qr_[b];
  });
  for(int i= 0; i < q;) {
   const int bb= lb[ord[i]];
   const int be= std::min(n_, (bb + 1) * bs);
   int j= i;
   while(j < q && lb[ord[j]] == bb) ++j;
   int rcur= be;
   const int tblock= s.time();
   for(int k= i; k < j; ++k) {
    const int id= ord[k], l= ql_[id], r= qr_[id];
    if(r <= be) {
     for(int x= l; x < r; ++x) add(s, x);
     out(id);
     s.rollback(tblock);
    } else {
     while(rcur < r) add(s, rcur++);
     const int t= s.time();
     for(int x= l; x < be; ++x) add(s, x);
     out(id);
     s.rollback(t);
    }
   }
   s.rollback(tblock);
   i= j;
  }
 }
};
