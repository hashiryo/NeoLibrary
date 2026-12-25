#pragma once
#include <cstddef>
#include <deque>
#include <stdexcept>
#include <utility>
#include <vector>
// 永続キュー。版ごとに末尾へ値を足す・先頭を除くことができ、前の版は残る。
//   PersistentQueue<T> queue;
//   version_type v = queue.push(v, x)   // 版 v の末尾に x を足した新しい版。emplace(v, args...) もある
//   v = queue.pop(v)                     // 先頭を除いた版
//   queue.front(v)、queue.size(v)、queue.empty(v)、queue.node_count()
// 版は version_type (std::size_t) で、0 の kEmpty が空のキューを表す (PersistentStack と同じ形)。
// 版は同じオブジェクトで作ったものを渡す。NDEBUG でないときは、存在しない版と空の版の front と pop が例外で止まる。
// T はコピーできること (先頭の列を予定表に写す)。
//
// 中身は Hood–Melville のキュー (Okasaki の実時間キュー)。先頭の列 (予定表つき)、末尾側の列 (新しい順)、
// 先頭の列を作る予定表の 3 つを持ち、要素数は |先頭| = |末尾| + |予定表| を保つ。push と pop は予定表を 1 つ進める。
// 予定表が無いときと読み切ったときは、末尾側を逆にした列と先頭の列をつないだ新しい予定表を作る。
// 先頭の列は予定表から 1 つずつ写し、末尾側の列の残りは 1 回にまとめて逆にしてつなぐ。
// 各操作は償却 O(1) で、まとめて逆にする操作は O(n) になることがある。領域は操作の回数に比例する。
// 予定表の節の next と読み進めた位置は、どの版から読んでも同じ結果になるので、その場で書いて版どうしで共有する。
template <class T> class PersistentQueue {
 public:
 using version_type= std::size_t;
 static constexpr version_type kEmpty= 0;
 PersistentQueue(): frames_(1) {}
 [[nodiscard]] version_type push(version_type version, const T& value) { return emplace(version, value); }
 [[nodiscard]] version_type push(version_type version, T&& value) { return emplace(version, std::move(value)); }
 template <class... Args> [[nodiscard]] version_type emplace(version_type version, Args&&... args) {
  const Frame cur= frame_at(version);
  if(cur.proc == -1) {
   const int rear= emplace_node(cur.rear, std::forward<Args>(args)...);
   return add_frame(rotate_frame(cur.front, rear, cur.size + 1));
  }
  const int proc_next= next_node(cur.proc, cur.stream);
  const int rear= emplace_node(cur.rear, std::forward<Args>(args)...);
  return add_frame(Frame{cur.front, proc_next, cur.stream, rear, cur.size + 1});
 }
 [[nodiscard]] version_type pop(version_type version) {
  const Frame cur= frame_at(version);
#ifndef NDEBUG
  if(cur.size == 0) throw std::out_of_range("PersistentQueue: empty version");
#endif
  if(cur.proc == -1) return add_frame(rotate_frame(nodes_[cur.front].next, cur.rear, cur.size - 1));
  const int proc_next= next_node(cur.proc, cur.stream);
  return add_frame(Frame{nodes_[cur.front].next, proc_next, cur.stream, cur.rear, cur.size - 1});
 }
 [[nodiscard]] const T& front(version_type version) const {
  const Frame cur= frame_at(version);
#ifndef NDEBUG
  if(cur.size == 0) throw std::out_of_range("PersistentQueue: empty version");
#endif
  return nodes_[cur.front].value;
 }
 [[nodiscard]] std::size_t size(version_type version) const { return frame_at(version).size; }
 [[nodiscard]] bool empty(version_type version) const { return frame_at(version).size == 0; }
 [[nodiscard]] std::size_t node_count() const noexcept { return nodes_.size(); }

 private:
 struct Node {
  T value;
  int next;  // 次の節。-1 は無し。予定表の先の節は、作るまでは -1。
 };
 struct Stream {
  int scan;  // 先頭の列のうち、まだ予定表に写していない先頭
  int rot;   // 末尾側の列のうち、まだ先頭の列にしていない先頭 (新しい順)
 };
 struct Frame {
  int front= -1;   // 先頭の節
  int proc= -1;    // 予定表の、いまの位置。-1 なら予定表なし
  int stream= -1;  // 予定表の番号
  int rear= -1;    // 末尾側の列 (新しい順)
  int size= 0;     // 要素数
 };
 [[gnu::always_inline]] const Frame& frame_at(version_type version) const {
#ifndef NDEBUG
  if(version >= frames_.size()) throw std::out_of_range("PersistentQueue: invalid version");
#endif
  return frames_[version];
 }
 [[gnu::always_inline]] version_type add_frame(const Frame& f) {
  frames_.push_back(f);
  return frames_.size() - 1;
 }
 template <class... Args> [[gnu::always_inline]] int emplace_node(int next, Args&&... args) {
  nodes_.push_back(Node{T(std::forward<Args>(args)...), next});
  return int(nodes_.size()) - 1;
 }
 // 予定表 sid から節を 1 つ作る。scan があれば先頭の列から写し、無ければ rot の列の残りを全部ひっくり返してつなぐ。
 [[gnu::always_inline]] int stream_next(int sid) {
  const int scan= streams_[sid].scan;
  if(scan != -1) {
   streams_[sid].scan= nodes_[scan].next;
   nodes_.push_back(Node{nodes_[scan].value, -1});
   return int(nodes_.size()) - 1;
  }
  int rot= streams_[sid].rot, ret= -1;
  while(rot != -1) {
   const int nr= nodes_[rot].next;
   nodes_.push_back(Node{nodes_[rot].value, ret});
   ret= int(nodes_.size()) - 1;
   rot= nr;
  }
  streams_[sid].rot= -1;
  return ret;
 }
 // proc の次の節。まだ作っていなければ予定表から作ってつなぐ。
 [[gnu::always_inline]] int next_node(int proc, int sid) {
  int nxt= nodes_[proc].next;
  if(nxt == -1) {
   nxt= stream_next(sid);
   nodes_[proc].next= nxt;
  }
  return nxt;
 }
 // scan の列と rot の列 (新しい順) から予定表を作り、先頭の節を 1 つ作る。
 [[gnu::always_inline]] Frame rotate_frame(int scan, int rot, int size) {
  const int sid= int(streams_.size());
  streams_.push_back(Stream{scan, rot});
  const int f= stream_next(sid);
  return Frame{f, f, sid, -1, size};
 }
 std::vector<Frame> frames_;
 std::vector<Stream> streams_;
 std::deque<Node> nodes_;
};
