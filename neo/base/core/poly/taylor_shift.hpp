#pragma once
// 多項式のテイラーシフト f(x + c)。f の全体 (次数 + 1 項) を返す。
// f(x+c) = Σ_j x^j/j! · Σ_{i>=j} a_i i! c^{i-j}/(i-j)! で、後ろの和は 1 回の畳み込み。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) の convolve に渡す。
// K は体で、|f| は法 (標数) より小さいこと (1/j! を使う)。
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/util/running_product.hpp"

template <class Conv= convolve_internal::Auto, class K>
std::vector<K> taylor_shift(const std::vector<K>& f, K c) {
 const int n= int(f.size());
 if (n == 0 || c == K()) return f;
 std::vector<K> fact(n), ifact(n), a(n), b(n);
 running_product_internal::factorials(fact.data(), ifact.data(), n);
 b[0]= K(1);
 running_product_internal::prefix(b.data() + 1, n - 1, K(1), [&](int) { return c; });  // b[k] = c^k
 for (int k= 0; k < n; ++k) b[k]*= ifact[k];
 // A[i] = a_{n-1-i} (n-1-i)!、B[k] = c^k / k!。(A * B)[n-1-j] = Σ_{i>=j} a_i i! c^{i-j}/(i-j)!。
 for (int i= 0; i < n; ++i) a[i]= f[n - 1 - i] * fact[n - 1 - i];
 const std::vector<K> t= convolve<Conv>(a, b);
 std::vector<K> g(n);
 for (int j= 0; j < n; ++j) g[j]= t[n - 1 - j] * ifact[j];
 return g;
}
