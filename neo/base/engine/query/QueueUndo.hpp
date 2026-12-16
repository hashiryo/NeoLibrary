#pragma once
#include <algorithm>
#include <cassert>
#include <type_traits>
#include <utility>
#include <vector>
#include "neo/base/core/util/Rollbackable.hpp"
// 一番古い要素を消せるキュー (queue undo trick)。技は https://codeforces.com/blog/entry/83467 で紹介されたもので、
// 中身は Noam527 さんの CP_library (https://github.com/Noam527/CP_library) の queue_undo_trick を元にしている。
// 足すことと直前まで戻すことだけができる構造 (Rollbackable) と、
// 要素を足す関数を受けて、後ろに足す (push) と一番古く足した要素を消す (pop) を提供する。
//   S s;                                  // time() と rollback(t) を持つ構造
//   auto add = [](S& s, X x) { ... };     // 要素 x を s に足す。要素の型 X はこの第 2 引数から取る
//   QueueUndo qu(s, add);
//   qu.push(x);                           // 新しい要素を足す
//   qu.pop();                             // 一番古く足した要素を消す (空なら前提の違反で assert で止まる)
// qu.size() は積んでいる要素の数。s は qu の外にあるので、問いは s の口で聞く。
// 前提: 構造の状態が、足した要素の集まりだけで決まり、足した順によらないこと (union-find の連結性、最大値、基底など)。
// 順で結果が変わる構造 (非可換の積など) は受けられない。この前提があるので、スタックの途中の要素を消す代わりに、
// その上の要素を戻して足し直してよい。
// 中身: 要素は s の履歴の上に積む。各要素に印を持ち、印 1 の要素は足した順 (下から上)、印 0 の要素は逆の順に
// 並ぶ。一番古い要素は、常に印 0 の列の一番上になる (印 0 が無ければ全体の一番下)。pop は、印 0 の列の一番上を
// 戻すだけで済む。上に印 1 の要素が積まれていたら、上の 1 の列を下の 0 の列に併合して 0 の列を上に戻す。
// 印 0 の要素が無くなったら、全体を戻して逆の順に足し直し、一番古い要素を外す。
// 足し直しの回数は、要素を足す操作を n 回行ったとき、ならして O(n log n) 回 (1 操作あたり O(log n) 回)。
// 併合でできる 0 の列は集めた 1 の列とほぼ同じ長さで、その 0 の列が尽きるまでは下の 1 の列を触らない。
// 印 0 を尽くして終わる併合では、1 の列がまとめて長くなり、次に触るまでの pop の数も増える。全体を
// 反転する回は、入っている要素がすべて印 1 のときだけで、反転した要素は印 0 になって消えるまで印 1 に
// 戻らないので、要素ごとに 1 回だけ。
namespace queue_undo_internal {
// add の第 2 引数の型 (要素の型) を、ラムダか関数ポインタの引数の形から読む。
template <class F>
struct second_arg;
template <class R, class C, class A, class B>
struct second_arg<R (C::*)(A, B)> {
 using type= B;
};
template <class R, class C, class A, class B>
struct second_arg<R (C::*)(A, B) const> {
 using type= B;
};
template <class R, class C, class A, class B>
struct second_arg<R (C::*)(A, B) noexcept> {
 using type= B;
};
template <class R, class C, class A, class B>
struct second_arg<R (C::*)(A, B) const noexcept> {
 using type= B;
};
template <class R, class A, class B>
struct second_arg<R (*)(A, B)> {
 using type= B;
};
template <class R, class A, class B>
struct second_arg<R (*)(A, B) noexcept> {
 using type= B;
};
template <class Add, class= void>
struct add_element {
 static_assert(sizeof(Add) == 0, "QueueUndo: add は (構造, 要素) を引数に取る関数にし、要素の型を引数の形から読めるようにしてください (引数が auto の lambda は不可。第 3 引数に要素の型を渡す形なら使えます)");
};
template <class Add>
struct add_element<Add, std::void_t<decltype(&Add::operator())>> {
 using type= std::remove_cvref_t<typename second_arg<decltype(&Add::operator())>::type>;
};
template <class Add>
using add_element_t= typename add_element<Add>::type;
}  // namespace queue_undo_internal
template <class S, class Add, class X>
class QueueUndo {
 static_assert(Rollbackable<S>);
 static_assert(std::is_invocable_v<Add&, S&, const X&>, "QueueUndo: add は (構造, 要素) の 2 引数で呼べるようにしてください");
 S& s_;
 Add add_;
 std::vector<X> a_;     // s に載っている要素 (下から上)
 std::vector<char> f_;  // 各要素の印。1: 足した順、0: 逆の順の列の一部
 std::vector<int> ck_;  // ck_[i] は a_[i] を足す前の s.time()。大きさは a_.size() + 1
 std::vector<X> tmp_[2];
 int nxt0_= 0;
 // 上に足す。flag は印。
 void apply(X&& x, char flag) {
  a_.push_back(std::move(x));
  f_.push_back(flag);
  add_(s_, a_.back());
  ck_.push_back(s_.time());
 }
 // 一番上を戻して、その要素を返す。
 X undo_top() {
  X x= std::move(a_.back());
  a_.pop_back();
  s_.rollback(ck_[(int)ck_.size() - 2]);
  ck_.pop_back();
  return x;
 }
 public:
 // s はこの型より長生きさせること。s に先に足してある要素は、pop でも戻さない。
 explicit QueueUndo(S& s, Add add): s_(s), add_(std::move(add)) { ck_.push_back(s_.time()); }
 // 新しい要素を足す。O(1)。
 [[gnu::always_inline]] void push(X x) { apply(std::move(x), 1); }
 // 一番古く足した要素を消す。空のときは前提の違反 (assert で止まる)。
 void pop() {
  assert(!a_.empty());
  while(nxt0_ < (int)f_.size() && f_[nxt0_]) ++nxt0_;
  if(nxt0_ == (int)f_.size()) {
   // 印がすべて 1。全体を戻して逆の順に足し直し、一番下 (一番古い) を外す。
   nxt0_= 0;
   tmp_[0].clear();
   const int k= (int)a_.size();
   tmp_[0].reserve(k);
   for(int i= 0; i < k; ++i) tmp_[0].push_back(undo_top());
   f_.clear();
   tmp_[0].pop_back();
   for(X& x : tmp_[0]) apply(std::move(x), 0);
   return;
  }
  if(!f_.back()) {
   // 一番古い要素が一番上にある。戻すだけ。
   f_.pop_back();
   undo_top();
   return;
  }
  // 上の 1 の列を下の 0 の列に併合する。集めた 0 が 1 以上になるまで戻す。
  tmp_[0].clear(), tmp_[1].clear();
  do {
   tmp_[(int)f_.back()].push_back(undo_top());
   f_.pop_back();
  } while(nxt0_ < (int)f_.size() && tmp_[0].size() < tmp_[1].size());
  for(const int i : {1, 0}) {
   std::reverse(tmp_[i].begin(), tmp_[i].end());
   if(i == 0) tmp_[0].pop_back();
   for(X& x : tmp_[i]) apply(std::move(x), char(i));
  }
 }
 int size() const { return (int)a_.size(); }
 bool empty() const { return a_.empty(); }
};
// 要素の型は add の第 2 引数から取る。QueueUndo qu(s, add); と書ける。
template <class S, class Add>
QueueUndo(S&, Add) -> QueueUndo<S, Add, queue_undo_internal::add_element_t<Add>>;
