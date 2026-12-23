#pragma once
// 長い累積の積を 4 本の漸化式に分けて同時に回す内部の道具。1 本の漸化式は掛け算が前の掛け算の結果を待つので、階乗の表のような長い列では 2〜3 倍遅い。
// K は可換で、*= と K(1) を持つ型。term(i) は i 番目の項を返す。
//   prefix(out, n, init, term):   out[i] = init term(0) term(1) ... term(i)          (0 <= i < n)
//   suffix(out, n, init, term):   out[i] = init term(n - 1) term(n - 2) ... term(i + 1) (0 <= i < n)
//   product<K>(n, term):          term(0) term(1) ... term(n - 1)
//   factorials(fact, ifact, n):   fact[i] = i!、ifact[i] = 1 / i! (0 <= i < n。n >= 1 で、n は標数以下)
#include <array>
namespace running_product_internal {
template <class K, class F> void prefix(K* out, int n, K init, const F& term) {
 const int L= n / 4;
 std::array<K, 4> acc= {K(1), K(1), K(1), K(1)};  // 区間ごとの積
 for(int t= 0; t < L; ++t)
  for(int j= 0; j < 4; ++j) out[j * L + t]= acc[j]*= term(j * L + t);
 for(int i= 4 * L; i < n; ++i) out[i]= acc[3]*= term(i);
 K pre= init;
 for(int j= 0; j < 4; ++j) {
  for(int i= j * L, r= j == 3 ? n : (j + 1) * L; i < r; ++i) out[i]*= pre;
  pre*= acc[j];
 }
}
template <class K, class F> void suffix(K* out, int n, K init, const F& term) {
 const int L= n / 4;
 std::array<K, 4> acc= {K(1), K(1), K(1), K(1)};
 for(int i= n - 1; i >= 4 * L; --i) out[i]= acc[3], acc[3]*= term(i);
 for(int t= L - 1; t >= 0; --t)
  for(int j= 0; j < 4; ++j) out[j * L + t]= acc[j], acc[j]*= term(j * L + t);
 K post= init;
 for(int j= 3; j >= 0; --j) {
  for(int i= j * L, r= j == 3 ? n : (j + 1) * L; i < r; ++i) out[i]*= post;
  post*= acc[j];
 }
}
template <class K, class F> K product(int n, const F& term) {
 const int L= n / 4;
 std::array<K, 4> acc= {K(1), K(1), K(1), K(1)};
 for(int t= 0; t < L; ++t)
  for(int j= 0; j < 4; ++j) acc[j]*= term(j * L + t);
 for(int i= 4 * L; i < n; ++i) acc[3]*= term(i);
 acc[0]*= acc[1], acc[2]*= acc[3], acc[0]*= acc[2];
 return acc[0];
}
template <class K> void factorials(K* fact, K* ifact, int n) {
 fact[0]= K(1);
 prefix(fact + 1, n - 1, K(1), [](int i) { return K(i + 1); });
 suffix(ifact, n, fact[n - 1].inv(), [](int i) { return K(i); });
}
}  // namespace running_product_internal
