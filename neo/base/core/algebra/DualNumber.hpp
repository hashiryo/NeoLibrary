#pragma once
// 二重数 a + b ε (ε^2 = 0) の型。T は +、-、*、/、==、!= で演算でき、T() と T(1) を作れる型 (ZMod、整数、浮動小数など)。
// (a + b ε) + (c + d ε) = (a + c) + (b + d) ε、(a + b ε)(c + d ε) = a c + (a d + b c) ε、
// (a + b ε) / (c + d ε) = a/c + (b c - a d)/c^2 ε (c != 0)。割り算は T の / を使うので、整数の T では切り捨てになる。
// 値と微分を一緒に持つ用途のほか、桁 DP で (個数, 和) を 1 つの型で持つ用途がある。
// 桁 DP では、各列の値を 1 + (その数) ε として持ち、位置 i の数字 d を (1 + d 10^(n-1-i) ε) の掛け算で足していく。
// ε^2 = 0 なので、受理される列の値の和の ε の係数が和になる。
template <class T> struct DualNumber {
 T a, b;
 constexpr DualNumber(): a(), b() {}
 constexpr DualNumber(const T& x, const T& y= T()): a(x), b(y) {}
 constexpr DualNumber operator-() const { return {-a, -b}; }
 friend constexpr DualNumber operator+(const DualNumber& l, const DualNumber& r) { return {l.a + r.a, l.b + r.b}; }
 friend constexpr DualNumber operator-(const DualNumber& l, const DualNumber& r) { return {l.a - r.a, l.b - r.b}; }
 friend constexpr DualNumber operator*(const DualNumber& l, const DualNumber& r) { return {l.a * r.a, l.a * r.b + l.b * r.a}; }
 friend constexpr DualNumber operator/(const DualNumber& l, const DualNumber& r) {
  const T inv= T(1) / r.a;
  return {l.a * inv, (l.b * r.a - l.a * r.b) * inv * inv};
 }
 constexpr DualNumber& operator+=(const DualNumber& r) { return a+= r.a, b+= r.b, *this; }
 constexpr DualNumber& operator-=(const DualNumber& r) { return a-= r.a, b-= r.b, *this; }
 constexpr DualNumber& operator*=(const DualNumber& r) {
  const T na= a * r.a, nb= a * r.b + b * r.a;
  return a= na, b= nb, *this;
 }
 constexpr DualNumber& operator/=(const DualNumber& r) { return *this= *this / r; }
 friend constexpr bool operator==(const DualNumber& l, const DualNumber& r) { return l.a == r.a && l.b == r.b; }
 friend constexpr bool operator!=(const DualNumber& l, const DualNumber& r) { return !(l == r); }
 constexpr explicit operator bool() const { return a != T() || b != T(); }
};
