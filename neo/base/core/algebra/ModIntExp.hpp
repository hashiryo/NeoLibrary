#pragma once
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/nt/factors.hpp"
// 指数を λ(M) で持つ modint。法 M は 1 <= M < 2^30 (ZMod と同じ)。
// 値は ZMod<M> に、指数は ModIntExp<λ(M)> に持つ。指数の側も同じ型なので、累乗の指数を小さい法へ
// 落とす再帰が型で書ける。
//   ModIntExp<M> x(a);  // 値 a mod M、指数 a mod λ(M)
//   x.pow(y)            // x^y。指数は y の値 mod λ(M) で、0 なら λ(M) とみなす
//   x.pow_exp(e)        // 指数を ModIntExp<λ(M)> の値として渡す
//   x.val()             // 値 mod M
// pow が指数の 0 を λ(M) とみなすのは、テトレーションの再帰のため。指数が λ(M) の正の倍数なら、
// λ(M) に置き換えても a^E mod M は変わらない (a^E mod M は E >= L なら E mod L で決まり、
// E mod L = 0 のときは L を使う)。ちょうど 0 の累乗 (x^0 = 1) はこの型では表せないので、呼ぶ側で分ける。
// λ のような値は factors.hpp の lambda_like (2^e は e >= 4 なら λ、それ以外の素数べきは φ、の lcm)。
template <unsigned long long M> struct ModIntExp {
 using Z= ZMod<M>;
 using Exp= ModIntExp<lambda_like(M)>;
 static constexpr unsigned long long MOD= M;
 static constexpr unsigned long long L= lambda_like(M);
 Z a;  // 値 mod M
 Exp b;  // 値 mod L
 constexpr ModIntExp(): a(0), b() {}
 constexpr ModIntExp(Z a_, Exp b_): a(a_), b(b_) {}
 constexpr explicit ModIntExp(unsigned long long x): a(x), b(x) {}
 constexpr unsigned long long val() const { return a.val(); }
 friend constexpr bool operator==(ModIntExp l, ModIntExp r) { return l.a == r.a && l.b == r.b; }
 constexpr ModIntExp& operator*=(ModIntExp r) { return a*= r.a, b*= r.b, *this; }
 constexpr ModIntExp& operator+=(ModIntExp r) { return a+= r.a, b+= r.b, *this; }
 constexpr ModIntExp operator*(ModIntExp r) const { return ModIntExp(*this)*= r; }
 constexpr ModIntExp operator+(ModIntExp r) const { return ModIntExp(*this)+= r; }
 // x^e。指数は e の値 (mod L) で、0 なら L。結果の指数は b^e。
 constexpr ModIntExp pow_exp(Exp e) const { return ModIntExp(a.pow(e.val() ? e.val() : L), b.pow(e)); }
 // x^y。指数は y の値 mod L。
 constexpr ModIntExp pow(ModIntExp y) const { return pow_exp(y.b); }
};
// M = 1 では値も指数も常に 0。指数としては λ(1) = 1 しかないので、何も持たない。
template <> struct ModIntExp<1> {
 using Z= ZMod<1>;
 using Exp= ModIntExp<1>;
 static constexpr unsigned long long MOD= 1;
 static constexpr unsigned long long L= 1;
 constexpr ModIntExp()= default;
 constexpr ModIntExp(Z, Exp) {}
 constexpr explicit ModIntExp(unsigned long long) {}
 constexpr unsigned long long val() const { return 0; }
 friend constexpr bool operator==(ModIntExp, ModIntExp) { return true; }
 constexpr ModIntExp& operator*=(ModIntExp) { return *this; }
 constexpr ModIntExp& operator+=(ModIntExp) { return *this; }
 constexpr ModIntExp operator*(ModIntExp) const { return *this; }
 constexpr ModIntExp operator+(ModIntExp) const { return *this; }
 constexpr ModIntExp pow_exp(Exp) const { return *this; }
 constexpr ModIntExp pow(ModIntExp) const { return *this; }
};
