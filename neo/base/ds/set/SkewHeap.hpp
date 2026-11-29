#pragma once
#include <cstddef>
#include <functional>
#include <type_traits>
#include <utility>
// 併合できるヒープ (skew heap)。2 つのヒープを O(log n) の償却時間で 1 つにまとめられる。鍵は T で、Compare の順で大きい
// ものを根に置く (既定の std::less では最大のものが取り出せる。Compare を反転すると最小)。併合は、根から下りながら左右の
// 子を取り換える。節は new で作り、消さない (コンテストの提出ではそのまま捨てる)。
// M に、using E と、static void mp(T&, const E&) (鍵に作用を当てる) と、static void cp(E&, const E&) (作用の合成) を持つ型を
// 渡すと、作用を遅延で持てる。apply は根に当て、子へは下ろすときに配る。M = void なら作用を持たない。
// 今の Library の SkewHeap と同じ口 (push、pop、top、empty、operator+=、operator+、apply) の写し。
namespace skew_heap_internal {
// M が作用の型 (using E、mp、cp) を持つならその E、持たないなら std::nullptr_t。
template <class M, class T, class= void> struct action {
 using type= std::nullptr_t;
};
template <class M, class T> struct action<M, T, std::void_t<typename M::E, decltype(M::mp(std::declval<T&>(), std::declval<const typename M::E&>())), decltype(M::cp(std::declval<typename M::E&>(), std::declval<const typename M::E&>()))>> {
 using type= typename M::E;
};
// 子の無いことを nullptr で表す節。作用を持つときは、M::E の遅延と、それが残っているかの印を持つ。
template <class T, bool, class E> struct Node {
 T key;
 Node* ch[2]= {nullptr, nullptr};
 explicit Node(T k): key(std::move(k)) {}
};
template <class T, class E> struct Node<T, true, E> {
 T key;
 Node* ch[2]= {nullptr, nullptr};
 E lazy{};
 bool lazy_flg= false;
 explicit Node(T k): key(std::move(k)) {}
};
}  // namespace skew_heap_internal
template <class T, class Compare= std::less<T>, class M= void> struct SkewHeap {
 using E= typename skew_heap_internal::action<M, T>::type;
 static constexpr bool has_lazy= !std::is_same_v<E, std::nullptr_t>;
 using Node= skew_heap_internal::Node<T, has_lazy, E>;
 SkewHeap()= default;
 [[gnu::always_inline]] void push(T key) { root= merge(root, new Node(std::move(key))); }
 T pop() {
  T ret= root->key;
  if constexpr(has_lazy) push(root);
  root= merge(root->ch[0], root->ch[1]);
  return ret;
 }
 [[gnu::always_inline]] const T& top() const { return root->key; }
 [[gnu::always_inline]] bool empty() const { return root == nullptr; }
 // 根に作用 x を当てる。子へは下ろすときに配る。
 void apply(const E& x) {
  static_assert(has_lazy, "apply は作用の型 M を渡したときだけ使える");
  propagate(root, x);
 }
 // 併合する。右辺のヒープは中身を奪われる (節の行き先が移る) ので、併合したあとは使わない。
 [[gnu::always_inline]] SkewHeap& operator+=(SkewHeap r) {
  root= merge(root, r.root);
  return *this;
 }
 [[gnu::always_inline]] SkewHeap operator+(SkewHeap r) const {
  r.root= merge(root, r.root);
  return r;
 }
 private:
 Node* root= nullptr;
 [[gnu::always_inline]] static void propagate(Node* t, const E& x) {
  if(!t) return;
  if constexpr(has_lazy) {
   if(t->lazy_flg) M::cp(t->lazy, x);
   else t->lazy= x, t->lazy_flg= true;
   M::mp(t->key, x);
  }
 }
 [[gnu::always_inline]] static void push(Node* t) {
  if constexpr(has_lazy) {
   if(!t->lazy_flg) return;
   propagate(t->ch[0], t->lazy);
   propagate(t->ch[1], t->lazy);
   t->lazy_flg= false;
  }
 }
 static Node* merge(Node* a, Node* b) {
  if(!a) return b;
  if(!b) return a;
  if(Compare()(a->key, b->key)) std::swap(a, b);
  if constexpr(has_lazy) push(a);
  Node* t= merge(b, a->ch[1]);
  a->ch[1]= a->ch[0];
  a->ch[0]= t;
  return a;
 }
};
