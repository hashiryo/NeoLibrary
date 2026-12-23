#pragma once
#include <algorithm>
#include <bit>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>
// 列 a を、整数の鍵 key(x) の昇順に並べ替える。鍵が等しい要素は元の順のまま (安定)。
// 鍵から最小値を引いた差の幅を 11 bit 以下の桁に等分し、下の桁から順に振り分ける。鍵の幅が狭いほど振り分けの回数が減る。
// 要素ごと動かすので、鍵と番号の組のような小さい要素に向く。短い列は std::stable_sort で並べる。
template <class T, class F> void radix_sort(std::vector<T>& a, F key) {
 using K= std::decay_t<decltype(key(a[0]))>;
 static_assert(std::is_integral_v<K> && sizeof(K) <= 8, "radix_sort の鍵は 64 bit までの整数");
 using U= std::make_unsigned_t<K>;
 const std::size_t n= a.size();
 if (n < 256) return std::stable_sort(a.begin(), a.end(), [&](const T& x, const T& y) { return key(x) < key(y); });
 K mn= key(a[0]), mx= mn;
 for (const T& x : a) {
  const K k= key(x);
  mn= std::min(mn, k), mx= std::max(mx, k);
 }
 const int width= std::bit_width(U(U(mx) - U(mn))), pass= (width + 10) / 11;
 if (!pass) return;
 const int d= (width + pass - 1) / pass;
 const auto digit= [&](const T& x, int p) { return std::size_t(U(U(key(x)) - U(mn)) >> (p * d)) & ((std::size_t(1) << d) - 1); };
 std::vector<std::size_t> at(std::size_t(pass) << d);
 for (const T& x : a)
  for (int p= 0; p < pass; ++p) ++at[(std::size_t(p) << d) + digit(x, p)];
 std::vector<T> b(n);
 for (int p= 0; p < pass; ++p) {
  std::size_t* const c= at.data() + (std::size_t(p) << d);
  for (std::size_t i= 0, s= 0; i < std::size_t(1) << d; ++i) s+= std::exchange(c[i], s);
  for (T& x : a) b[c[digit(x, p)]++]= std::move(x);
  a.swap(b);
 }
}
