#pragma once
#include <cassert>
#include <cstddef>
#include <functional>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/concepts.hpp"
// 併合できるヒープ (skew heap)。木の DP で子のヒープを親へ集める、全体に一定の値を足してから条件に合うものを取り出す、
// といった使い方をする。
//   M: 鍵の型 (int など)、または using T を持つ構造。構造が作用 (using E、mp(T&, E)、cp(E&, E)) を持てば、apply で
//      全部の鍵にまとめて作用を当てられる。mp は鍵の大小の順を崩さないもの (足す、正の数を掛ける、下限で切り上げる
//      など) に限る。cp(pre, suf) は pre を先に suf をあとに当てる合成を pre に書く (SegmentTree と同じ)。
//   Compare: a を b より先に取り出すなら true。既定は std::less で、小さいものから出る (std::priority_queue の既定と逆)。
//   void push(T key)                 鍵を 1 つ入れる
//   T top() const                    先頭の鍵
//   T pop()                          先頭の鍵を取り除いて返す
//   void meld(MeldableHeap& other)   other の中身を全部移す (other は空になる)
//   void apply(const E& f)           全部の鍵に f を当てる
//   bool empty() const、int size() const
// 同じ型のヒープは節の置き場を共有し、pop で空いた節は次の push で使い回す。中身の残ったヒープを捨てると、その節は使い
// 回されない。節を書き換えるのでコピーはできない (ムーブはできる)。
// 1 回の push、pop、meld は償却 O(log n)、apply は O(1)。再帰を使わないので、鍵の並びによらずスタックは伸びない。
namespace meldable_heap_internal {
template <class T, class E, bool Lazy> struct Node {
 T key;
 int l, r;  // 子が無ければ -1。空き節の l は次の空き節
};
template <class T, class E> struct Node<T, E, true> {
 T key;
 E f;  // 子へまだ当てていない作用
 int l, r;
 bool has;  // f があるか
};
}  // namespace meldable_heap_internal
template <class M, class Compare= std::less<typename ValueOf<M>::type>> class MeldableHeap {
 using T= typename ValueOf<M>::type;
 using E= typename ActionOf<M>::type;
 using Node= meldable_heap_internal::Node<T, E, Action<M>>;
 static inline std::vector<Node> pool_;
 static inline int free_= -1;  // 空き節の先頭
 int root_= -1, size_= 0;
 static int new_node(T key) {
  int k= free_;
  if(k < 0) {
   k= (int)pool_.size();
   if constexpr(Action<M>) pool_.push_back(Node{std::move(key), E{}, -1, -1, false});
   else pool_.push_back(Node{std::move(key), -1, -1});
   return k;
  }
  Node& x= pool_[k];
  free_= x.l, x.key= std::move(key), x.l= x.r= -1;
  if constexpr(Action<M>) x.has= false;
  return k;
 }
 static void apply_node(int k, const E& f) {
  if constexpr(Action<M>) {
   Node& x= pool_[k];
   apply_action<M>(x.key, f, 1);
   if(x.has) M::cp(x.f, f);
   else x.f= f, x.has= true;
  }
 }
 static void push_down(int k) {
  if constexpr(Action<M>) {
   Node& x= pool_[k];
   if(!x.has) return;
   if(x.l >= 0) apply_node(x.l, x.f);
   if(x.r >= 0) apply_node(x.r, x.f);
   x.has= false;
  }
 }
 // 根 a, b の木を併合した根を返す。先に出るほう (a) の右の子と b を併合して左の子にし、元の左の子は右に回す。これを
 // 上から繰り返す。
 static int meld_nodes(int a, int b) {
  if(a < 0) return b;
  if(b < 0) return a;
  const Compare comp{};
  if(comp(pool_[b].key, pool_[a].key)) std::swap(a, b);
  for(const int root= a;;) {
   push_down(a);
   Node& x= pool_[a];
   int c= x.r;
   x.r= x.l;
   if(c < 0) {
    x.l= b;
    return root;
   }
   if(comp(pool_[b].key, pool_[c].key)) std::swap(b, c);
   x.l= a= c;
  }
 }
public:
 MeldableHeap()= default;
 MeldableHeap(MeldableHeap&& o) noexcept: root_(std::exchange(o.root_, -1)), size_(std::exchange(o.size_, 0)) {}
 MeldableHeap& operator=(MeldableHeap&& o) noexcept {
  const int r= std::exchange(o.root_, -1), s= std::exchange(o.size_, 0);
  root_= r, size_= s;
  return *this;
 }
 // 全部のヒープで使う節の置き場を、n 個ぶん先に確保する。
 static void reserve(std::size_t n) { pool_.reserve(n); }
 bool empty() const { return root_ < 0; }
 int size() const { return size_; }
 void push(T key) {
  const int k= new_node(std::move(key));
  root_= meld_nodes(root_, k), ++size_;
 }
 T top() const {
  assert(root_ >= 0);
  return pool_[root_].key;
 }
 T pop() {
  assert(root_ >= 0);
  const int k= root_;
  push_down(k);
  Node& x= pool_[k];
  T res= std::move(x.key);
  root_= meld_nodes(x.l, x.r), --size_;
  x.l= free_, free_= k;
  return res;
 }
 void meld(MeldableHeap& other) {
  assert(this != &other);
  root_= meld_nodes(root_, std::exchange(other.root_, -1));
  size_+= std::exchange(other.size_, 0);
 }
 void meld(MeldableHeap&& other) { meld(other); }
 void apply(const E& f) {
  static_assert(Action<M>, "apply には作用 (E, mp, cp) を持つ M が要る");
  if(root_ >= 0) apply_node(root_, f);
 }
};
