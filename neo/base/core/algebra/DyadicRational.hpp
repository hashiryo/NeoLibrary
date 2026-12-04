#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <initializer_list>
#include <istream>
#include <limits>
#include <ostream>
#include <string>
#include <string_view>
#include <vector>
// 2 進有理数 (分母が 2 の冪の有理数) の型。整数部 integ_ と、2^-63 単位の小数部 frac_ (0 <= frac_ < 2^63) で持つので、
// 表し方は 1 つに決まる。値は integ_ + frac_ / 2^63 で、足し算と引き算 (と符号の反転) と、比較 (==、!=、<、>、<=、>=) ができる。
// double から作ると、その double の値を 2^-63 単位で下に丸めた値になる。
// (左の手の値の並び, 右の手の値の並び) から作ると、Conway の simplicity rule で、その間にあるいちばん簡単な
// 2 進有理数 (分母がいちばん小さいもの。整数、半整数、… の順に試す) を作る。これは非不偏ゲームの値を求める
// ときに使う (neo/algo/compute/game/PartisanGame.hpp)。
// 今の Library の game/PartisanGame.hpp の DyadicRational と同じ口。今の Library の版は x += x のように
// 両側が同じ値を指すと、片方を読んだあとでもう片方を書き換えてしまうので、違う値になる。こちらは先に読む。
// ほかに 2 か所直している。1 つは、左右の手の値の間が 2^-63 より狭くてその間に入る表せる値が無いときに、
// __builtin_clzll(0) を呼んでしまう所 (今の Library では未定義の動作)。こちらはそのとき左の手の値を返す。
// もう 1 つは、operator>> が数を読めなかったときに初期化していない double を使う所。こちらは 0 で初期化する。
class DyadicRational {
 using u64= std::uint64_t;
 static constexpr int frac_bits= std::numeric_limits<u64>::digits - 1;
 static constexpr u64 denom= u64(1) << frac_bits;
 int integ_;
 u64 frac_;
 // 左の手の値 low と右の手の値 high の間にある、いちばん簡単な 2 進有理数。
 static DyadicRational realize(const DyadicRational& low, const DyadicRational& high) {
  assert(low < high);
  if(high <= 0) return -realize(-high, -low);
  if(low.integ_ < 0) return DyadicRational();
  if(DyadicRational(low.integ_ + 1) < high) return DyadicRational(low.integ_ + 1);
  DyadicRational ret;
  const u64 high_frac= high.frac_ == 0 ? denom : high.frac_;
  u64 d= u64(1) << (frac_bits - __builtin_clzll(low.frac_ ^ high_frac));
  ret.integ_= low.integ_;
  if(const u64 f= (low.frac_ & (denom - d)) | d; f < high_frac) {
   ret.frac_= f;
   return ret;
  }
  const u64 below= (low.frac_ & (d - 1)) ^ (d - 1);
  if(below == 0) {
   // 間が 2^-63 より狭く、2 つの間に入る表せる値が無い。左の手の値を返す。
   ret.frac_= low.frac_;
   return ret;
  }
  d= u64(1) << (frac_bits - __builtin_clzll(below));
  ret.frac_= (low.frac_ & (denom - d)) | d;
  return ret;
 }
 // 手の値の並びから作る。どちらも空なら 0、左だけなら左の最大の整数部 + 1、右だけなら右の最小の整数部 - (小数部があるか)。
 template <class LValue, class RValue> static DyadicRational realize(const std::vector<LValue>& left, const std::vector<RValue>& right) {
  if(left.empty() && right.empty()) return DyadicRational();
  DyadicRational low, high;
  if(!left.empty()) low= *std::max_element(left.begin(), left.end());
  if(!right.empty()) high= *std::min_element(right.begin(), right.end());
  if(left.empty()) return DyadicRational(high.integ_ - !high.frac_);
  if(right.empty()) return DyadicRational(low.integ_ + 1);
  return realize(low, high);
 }
public:
 [[gnu::always_inline]] DyadicRational(): integ_(0), frac_(0) {}
 [[gnu::always_inline]] DyadicRational(double x) {
  double i;
  double f= std::modf(x, &i);
  if(f < 0) {
   f+= 1;
   i-= 1;
  }
  integ_= i;
  frac_= f * denom;
 }
 template <class LValue= double, class RValue= double> DyadicRational(const std::vector<LValue>& left, const std::vector<RValue>& right): DyadicRational(realize<LValue, RValue>(left, right)) {}
 template <class LValue= double, class RValue= double> DyadicRational(const std::initializer_list<LValue>& left, const std::initializer_list<RValue>& right): DyadicRational(realize<LValue, RValue>(left, right)) {}
 template <class LValue= double, class RValue= double> DyadicRational(const std::vector<LValue>& left, const std::initializer_list<RValue>& right): DyadicRational(realize<LValue, RValue>(left, right)) {}
 template <class LValue= double, class RValue= double> DyadicRational(const std::initializer_list<LValue>& left, const std::vector<RValue>& right): DyadicRational(realize<LValue, RValue>(left, right)) {}
 [[gnu::always_inline]] double to_double() const { return integ_ + double(frac_) / denom; }
 // 十進の小数の文字列から。double として読んでから作るので、2^-53 より細かい位は落ちる。読めないトークンは 0 になる。
 static DyadicRational read(std::string_view s) {
  std::string t(s);  // strtod は終端の '\0' が要る
  return DyadicRational(std::strtod(t.c_str(), nullptr));
 }
 // to_double の値を、往復して同じ double に戻る最短の十進で out の後ろに書き足す。
 void write(std::string& out) const {
  char buf[32];
  const double x= to_double();
  int n= 0;
  for (int p= 1; p <= 17; ++p) {
   n= std::snprintf(buf, sizeof buf, "%.*g", p, x);
   if (std::strtod(buf, nullptr) == x) break;
  }
  out.append(buf, std::size_t(n));
 }
 [[gnu::always_inline]] bool operator==(const DyadicRational& r) const { return integ_ == r.integ_ && frac_ == r.frac_; }
 [[gnu::always_inline]] bool operator!=(const DyadicRational& r) const { return !(*this == r); }
 [[gnu::always_inline]] bool operator<(const DyadicRational& r) const { return integ_ == r.integ_ ? frac_ < r.frac_ : integ_ < r.integ_; }
 [[gnu::always_inline]] bool operator>(const DyadicRational& r) const { return r < *this; }
 [[gnu::always_inline]] bool operator<=(const DyadicRational& r) const { return !(r < *this); }
 [[gnu::always_inline]] bool operator>=(const DyadicRational& r) const { return !(*this < r); }
 [[gnu::always_inline]] DyadicRational& operator+=(const DyadicRational& r) {
  const u64 rfrac= r.frac_;  // r が *this でも正しく動くよう、先に読む
  const int rinteg= r.integ_;
  frac_+= rfrac;
  if(frac_ >= denom) {
   ++integ_;
   frac_-= denom;
  }
  integ_+= rinteg;
  return *this;
 }
 [[gnu::always_inline]] DyadicRational& operator-=(const DyadicRational& r) {
  const u64 rfrac= r.frac_;  // r が *this でも正しく動くよう、先に読む
  const int rinteg= r.integ_;
  if(frac_ >= rfrac) frac_-= rfrac;
  else {
   --integ_;
   frac_+= denom - rfrac;
  }
  integ_-= rinteg;
  return *this;
 }
 [[gnu::always_inline]] DyadicRational operator-() const {
  DyadicRational ret;
  ret-= *this;
  return ret;
 }
 [[gnu::always_inline]] DyadicRational operator+(const DyadicRational& r) const {
  DyadicRational ret(*this);
  ret+= r;
  return ret;
 }
 [[gnu::always_inline]] DyadicRational operator-(const DyadicRational& r) const {
  DyadicRational ret(*this);
  ret-= r;
  return ret;
 }
 friend std::istream& operator>>(std::istream& is, DyadicRational& r) {
  std::string s;
  if(!(is >> s) || s.empty()) return is;  // 読めなかったときに初期化されていない値を読まないよう、値を変えない
  r= read(s);
  return is;
 }
 friend std::ostream& operator<<(std::ostream& os, const DyadicRational& r) {
  std::string s;
  r.write(s);
  return os << s;
 }
};
