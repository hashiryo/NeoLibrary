#pragma once
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>
// f の [a, b] 上の定積分を、適応 Simpson 法で求める。eps は区間全体で許す絶対誤差の目安で、
// max_depth は細分の深さの上限。区間 [l, r] と中点 m について S(l, r) = (r - l) / 6 * (f(l) + 4 f(m) + f(r)) と置き、
// |S(a, m) + S(m, b) - S(a, b)| <= 15 eps なら、Richardson 補外した S(a, m) + S(m, b) + (S(a, m) + S(m, b) - S(a, b)) / 15 を足す。
// そうでなければ eps を半分にして左右に分ける。差が丸めの限界 (32 機械イプシロン * (|S(a, m)| + |S(m, b)|)) に達した区間も止める。
// 再帰はせず、自前のスタックで深さ優先にたどる。
namespace adaptive_simpson_internal {
template <class R> struct Node {
 R a, b, fa, fm, fb, s, eps;
 int depth;
};
}
template <class R, class F> R adaptive_simpson(const F& f, R a, R b, R eps, int max_depth) {
 using Node= adaptive_simpson_internal::Node<R>;
 if(a == b) return 0;
 R fa= f(a), fb= f(b);
 R m= a + (b - a) / 2, fm= f(m);
 R s= (b - a) * (fa + 4 * fm + fb) / 6;
 std::vector<Node> st;
 st.reserve((std::size_t)(max_depth > 0 ? max_depth : 0) + 1);
 st.push_back({a, b, fa, fm, fb, s, eps, max_depth});
 R ret= 0;
 while(!st.empty()) {
  Node nd= st.back();
  st.pop_back();
  if(nd.depth <= 0) {
   ret+= nd.s;
   continue;
  }
  R mid= nd.a + (nd.b - nd.a) / 2;
  R lm= nd.a + (mid - nd.a) / 2, rm= mid + (nd.b - mid) / 2;
  R flm= f(lm), frm= f(rm);
  R sl= (mid - nd.a) * (nd.fa + 4 * flm + nd.fm) / 6;
  R sr= (nd.b - mid) * (nd.fm + 4 * frm + nd.fb) / 6;
  R d= sl + sr - nd.s;
  // 差が丸めの限界に達したら、eps がそれより小さくても細分しても意味がないので止める。
  R noise= 32 * std::numeric_limits<R>::epsilon() * (std::abs(sl) + std::abs(sr));
  if(std::abs(d) <= 15 * nd.eps || std::abs(d) <= noise) {
   ret+= sl + sr + d / 15;
   continue;
  }
  R he= nd.eps / 2;
  int hd= nd.depth - 1;
  st.push_back({mid, nd.b, nd.fm, frm, nd.fb, sr, he, hd});
  st.push_back({nd.a, mid, nd.fa, flm, nd.fm, sl, he, hd});
 }
 return ret;
}
