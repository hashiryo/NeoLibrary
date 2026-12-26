#pragma once
#include <algorithm>
#include <cstddef>
#include <deque>
#include <stdexcept>
#include <utility>
#include <vector>
#include "neo/base/ds/tree/IncrementalTree.hpp"
// 永続キュー。版ごとに末尾へ値を足す・先頭を除くことができ、前の版は残る。
//   PersistentQueue<T> queue;
//   version_type v = queue.push(v, x)   // 版 v の末尾に x を足した新しい版。emplace(v, args...) もある
//   v = queue.pop(v)                     // 先頭を除いた版
//   queue.front(v)、queue.size(v)、queue.empty(v)、queue.node_count()
// 版は version_type の値 (12 byte) で、kEmpty が空のキューを表す。版は同じオブジェクトで作ったものを渡す。
// NDEBUG でないときは、空の版の front と pop が例外で止まる。
//
// 足した値を、葉を足していく木 (IncrementalTree) の節にする。キューの中身は、末尾の節から根の向きにたどった道になる。
// 先頭の側の節の番号を path_ に何個か続けて書き出しておき、版は先頭の番号の位置、末尾の節、長さの 3 つだけを持つ。
// push と front は O(1)。pop は位置を 1 つ進め、書き出した分が尽きたときだけ、木で祖先をたどって続きを書き出す (O(log 長さ))。
// 書き出す個数は 1 から 2 倍ずつ kChunk まで増やす。同じ所から続きを求めるときは、道が同じなら前に書き出したものを使う。
template <class T> class PersistentQueue {
 public:
 struct version_type {
  int pos= 0, back= 0, size= 0;
  bool operator==(const version_type&) const= default;
 };
 static constexpr version_type kEmpty{};
 PersistentQueue() { tree_.add_root(); }
 [[nodiscard]] version_type push(version_type v, const T& value) { return emplace(v, value); }
 [[nodiscard]] version_type push(version_type v, T&& value) { return emplace(v, std::move(value)); }
 template <class... Args> [[nodiscard]] version_type emplace(version_type v, Args&&... args) {
  values_.emplace_back(std::forward<Args>(args)...);
  const int node= tree_.add_leaf(v.back);
  if(v.size) return {v.pos, node, v.size + 1};
  path_.insert(path_.end(), {node, -1, 0});
  return {int(path_.size()) - 3, node, 1};
 }
 [[nodiscard]] version_type pop(version_type v) {
  check(v);
  if(v.size == 1) return kEmpty;
  return path_[v.pos + 1] > 0 ? version_type{v.pos + 1, v.back, v.size - 1} : extend(v);
 }
 // 返す参照は、後から値を足しても無効にならない。
 [[nodiscard]] const T& front(version_type v) const { return check(v), values_[path_[v.pos] - 1]; }
 [[nodiscard]] std::size_t size(version_type v) const { return v.size; }
 [[nodiscard]] bool empty(version_type v) const { return v.size == 0; }
 // 足した値の数。
 [[nodiscard]] std::size_t node_count() const noexcept { return values_.size(); }

 private:
 static constexpr int kChunk= 32;
 void check([[maybe_unused]] const version_type& v) const {
#ifndef NDEBUG
  if(v.size == 0) throw std::out_of_range("PersistentQueue: empty version");
#endif
 }
 // 先頭が書き出した並びの最後にある版 v の、続きの番号を書き出して先頭を除く。
 [[gnu::noinline]] version_type extend(version_type v) {
  const int end= v.pos + 1, len= std::min({-2 * path_[end], kChunk, v.size - 1});
  int node= tree_.la(v.back, v.size - 1 - len), e= path_[end + 1];
  if(e == 0 || path_[e] != -len || path_[e - 1] != node) {
   e= path_[end + 1]= int(path_.size()) + len;
   path_.resize(e + 2);
   path_[e]= -len;
   for(int i= 1; i <= len; ++i) path_[e - i]= node, node= tree_.parent(node);
  }
  return {e - len, v.back, v.size - 1};
 }
 IncrementalTree tree_;  // 節 0 は根で、節 i の値は values_[i - 1]
 std::deque<T> values_;
 std::vector<int> path_;  // 節の番号 (正) の並び。並びの後ろに、-(個数) と、続きの並びの終わりの位置 (まだ無ければ 0) を置く
};
