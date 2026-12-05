#pragma once
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>
#include "neo/base/core/algebra/ZMod.hpp"
// 線形マトロイドのパリティ (matroid parity)。台集合は 0 から 2m-1 の番号で、2i と 2i+1 が組 i になっている。
// 要素 x のベクトルは r 次元で、体は ZMod の法 (奇素数) の Z/MZ。
// 組の集合 S が独立とは、S の組のベクトル 2|S| 本が線形独立なこと。独立になる組の数の最大を求める。
// 組ごとに乱数 x_i を入れた交代行列 M = sum_i x_i (a_i b_i^T - b_i a_i^T) を作ると、最大の組の数は rank(M) の半分に等しい (Lovász の定理)。
// 誤る確率は 2 (答え) / 法 以下 (Schwartz–Zippel。期待した rank の小行列式が、選んだ x で全部 0 になる確率)。
// 乱数は種から splitmix64 で作り、0 は避ける。
// 種を渡さなければ固定の種を使うので、同じ入力には同じ答えを返す。
// 作られた入力が来るかもしれない場面では、種を実行時に選ぶ (時刻など) と安全。
// 組そのものは、組を 1 つずつ外して大きさが変わらないかを試す素朴な方法で返す (組の数だけ rank を回す)。
// neo/base/core/linalg/ の Matrix には ZMod の行列の rank が無いので、掃き出しはここに持つ。
namespace linear_matroid_parity_internal {
using u64= std::uint64_t;
// splitmix64。種から 64 bit の乱数を 1 つずつ作る。
struct SplitMix {
 u64 x;
 explicit SplitMix(u64 s): x(s) {}
 u64 next() {
  u64 z= (x+= 0x9e3779b97f4a7c15ull);
  z= (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z= (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
 }
};
// 奇素数 p の Z/pZ の元を、一様に近く、0 でないように選ぶ。
template <class Z> Z random_nonzero(SplitMix& rng) {
 const unsigned m= Z::mod();
 while(true) {
  const Z r(rng.next() % m);
  if(r != Z()) return r;
 }
}
// r × r の行列を掃き出して rank を返す。行を正規化してから下の行を消す (O(r^3))。
template <class Z> int rank_of(int r, std::vector<Z>& a) {
 int rk= 0;
 for(int c= 0; c < r; ++c) {
  int p= rk;
  while(p < r && a[std::size_t(p) * r + c] == Z()) ++p;
  if(p == r) continue;
  if(p != rk)
   for(int j= c; j < r; ++j) std::swap(a[std::size_t(p) * r + j], a[std::size_t(rk) * r + j]);
  Z* base= &a[std::size_t(rk) * r];
  const Z iv= base[c].inv();
  for(int j= c; j < r; ++j) base[j]*= iv;
  for(int i= rk + 1; i < r; ++i) {
   Z* row= &a[std::size_t(i) * r];
   const Z f= row[c];
   if(f == Z()) continue;
   for(int j= c; j < r; ++j) row[j]-= f * base[j];
  }
  ++rk;
 }
 return rk;
}
// 組 i のベクトルの非零を get(2i, va) と get(2i+1, vb) で受け、交代行列 M を作って rank の半分を返す。
template <class Z, class Get> int size_impl(int r, int m, Get&& get, u64 seed) {
 if(r == 0 || m == 0) return 0;
 std::vector<Z> mat(std::size_t(r) * r);
 std::vector<std::pair<int, Z>> va, vb;
 SplitMix rng(seed);
 for(int i= 0; i < m; ++i) {
  va.clear(), vb.clear();
  get(2 * i, va), get(2 * i + 1, vb);
  const Z x= random_nonzero<Z>(rng);
  // 非零の (u, v) に x a_u b_v を足し、転置に -x a_u b_v を足す。
  // 転置の側が a b^T - b a^T の -b_u a_v の項になるので、1 回の走査で両方の項が入る。
  for(const auto& [u, au]: va)
   for(const auto& [v, bv]: vb) {
    const Z t= x * au * bv;
    mat[std::size_t(u) * r + v]+= t, mat[std::size_t(v) * r + u]-= t;
   }
 }
 return rank_of<Z>(r, mat) / 2;
}
// 最大の組。組を 1 つずつ外して大きさが変わらなければ外したままにする (外し切ったら大きさが答えの集合になる)。
template <class Z, class Get> std::vector<int> set_impl(int r, int m, Get&& get, u64 seed) {
 std::vector<char> keep(m, 1);
 auto alive= [&](int x, std::vector<std::pair<int, Z>>& out) {
  if(keep[x >> 1]) get(x, out);
 };
 const int best= size_impl<Z>(r, m, alive, seed);
 if(best == 0) return {};
 for(int i= 0; i < m; ++i) {
  keep[i]= 0;
  if(size_impl<Z>(r, m, alive, seed) == best) continue;
  keep[i]= 1;
 }
 std::vector<int> res;
 for(int i= 0; i < m; ++i)
  if(keep[i]) res.push_back(i);
 return res;
}
// 前置きごとの答えを求める状態。M = sum_i x_i (a_i b_i^T - b_i a_i^T) を明示的に持ち、組を 1 つ足すたびに更新する。
// B は M[B,B] が正則な添字の集合で、W = M[B,B]^{-1}。v が行空間に入るのは v_O = -C^T W v_B のとき (C = M[B,O])。
// だから rho(v) = v_O + C^T W v_B の 2 本が独立かで、rank が 2 増えるかが分かる (Schur 補の計算)。
// 増えるときは B に 2 つ足し、2 x 2 の Schur 補が正則な i, j を選ぶ。
// 増えないときも M は変わるので、W を Woodbury で直す。
// 1 組あたり O((nnz(a) + nnz(b)) |B| + |B| |O| + |B|^2) で、全体は O(m r^2)。
template <class Z> class PrefixState {
 int n_, k_= 0, nu_= 0;
 std::vector<Z> M_;
 std::vector<int> B_, posb_;
 std::vector<Z> W_;
 // 2 x 2 の逆行列。特異なら false。
 static bool inv2(const Z a[2][2], Z r[2][2]) {
  const Z det= a[0][0] * a[1][1] - a[0][1] * a[1][0];
  if(det == Z()) return false;
  const Z iv= det.inv();
  r[0][0]= a[1][1] * iv, r[0][1]= -a[0][1] * iv;
  r[1][0]= -a[1][0] * iv, r[1][1]= a[0][0] * iv;
  return true;
 }
public:
 explicit PrefixState(int n): n_(n), M_(std::size_t(n) * n), posb_(n, -1) {}
 int value() const { return nu_; }
 // 組 i の 2 本のベクトル a, b を x の重みで足し、そのあとの答えを返す。
 int add(const std::vector<std::pair<int, Z>>& a, const std::vector<std::pair<int, Z>>& b, Z x) {
  const int n= n_, k= k_, O= n - k;
  // t = W a_B、s = W b_B (B の座標。a, b は疎なので B に無い成分は飛ばす)
  std::vector<Z> t(k), s(k);
  for(const auto& [p, v]: a)
   if(posb_[p] >= 0)
    for(int i= 0; i < k; ++i) t[i]+= W_[std::size_t(i) * k + posb_[p]] * v;
  for(const auto& [p, v]: b)
   if(posb_[p] >= 0)
    for(int i= 0; i < k; ++i) s[i]+= W_[std::size_t(i) * k + posb_[p]] * v;
  // rho(a), rho(b) を O の並び (添字の昇順) で作る
  std::vector<Z> ra(O), rb(O);
  std::vector<int> oidx(O);
  for(int j= 0, q= 0; j < n; ++j) {
   if(posb_[j] >= 0) continue;
   oidx[q]= j;
   Z sa, sb;
   for(int i= 0; i < k; ++i) sa+= M_[std::size_t(B_[i]) * n + j] * t[i], sb+= M_[std::size_t(B_[i]) * n + j] * s[i];
   for(const auto& [p, v]: a)
    if(p == j) sa+= v;
   for(const auto& [p, v]: b)
    if(p == j) sb+= v;
   ra[q]= sa, rb[q]= sb, ++q;
  }
  // rho(a) と rho(b) が独立か
  bool indep= false;
  int first= -1;
  for(int q= 0; q < O; ++q)
   if(ra[q] != Z()) {
    first= q;
    break;
   }
  if(first >= 0) {
   const Z lam= rb[first] / ra[first];
   for(int q= 0; q < O; ++q)
    if(rb[q] != lam * ra[q]) {
     indep= true;
     break;
    }
  }
  // M を更新: 非零の (u, v) に x a_u b_v を足し、転置に -x a_u b_v を足す
  for(const auto& [u, au]: a)
   for(const auto& [v, bv]: b) {
    const Z z= x * au * bv;
    M_[std::size_t(u) * n + v]+= z, M_[std::size_t(v) * n + u]-= z;
   }
  // W を Woodbury で更新: M'[B,B] = A + U V^T、U = [x a_B, -x b_B]、V = [b_B, a_B]
  if(k) {
   std::vector<Z> wa(k), wb(k);
   for(const auto& [p, v]: a)
    if(posb_[p] >= 0)
     for(int i= 0; i < k; ++i) wa[i]+= W_[std::size_t(i) * k + posb_[p]] * v;
   for(const auto& [p, v]: b)
    if(posb_[p] >= 0)
     for(int i= 0; i < k; ++i) wb[i]+= W_[std::size_t(i) * k + posb_[p]] * v;
   std::vector<Z> v0(k), v1(k);
   for(const auto& [p, v]: b)
    if(posb_[p] >= 0) v0[posb_[p]]+= v;
   for(const auto& [p, v]: a)
    if(posb_[p] >= 0) v1[posb_[p]]+= v;
   // S = I + V^T (W U) (2 x 2)。WU の列 0 = x wa、列 1 = -x wb
   Z S[2][2]= {{Z(1), Z()}, {Z(), Z(1)}};
   {
    Z x0, x1, y0, y1;
    for(int i= 0; i < k; ++i) x0+= v0[i] * wa[i], x1+= v1[i] * wa[i], y0+= v0[i] * wb[i], y1+= v1[i] * wb[i];
    S[0][0]+= x * x0, S[0][1]-= x * y0, S[1][0]+= x * x1, S[1][1]-= x * y1;
   }
   Z Si[2][2];
   if(!inv2(S, Si)) {
    assert(false && "linear_matroid_parity: M[B,B] became singular (choose another seed)");
    return nu_;
   }
   // V^T W (2 x k): 行 0 = b_B^T W、行 1 = a_B^T W
   std::vector<Z> r0(k), r1(k);
   for(const auto& [p, v]: b)
    if(posb_[p] >= 0)
     for(int i= 0; i < k; ++i) r0[i]+= v * W_[std::size_t(posb_[p]) * k + i];
   for(const auto& [p, v]: a)
    if(posb_[p] >= 0)
     for(int i= 0; i < k; ++i) r1[i]+= v * W_[std::size_t(posb_[p]) * k + i];
   // W -= (WU) Si (V^T W)
   std::vector<Z> t0(k), t1(k);
   for(int i= 0; i < k; ++i) t0[i]= Si[0][0] * r0[i] + Si[0][1] * r1[i], t1[i]= Si[1][0] * r0[i] + Si[1][1] * r1[i];
   for(int i= 0; i < k; ++i) {
    const Z c0= x * wa[i], c1= -x * wb[i];
    for(int j= 0; j < k; ++j) W_[std::size_t(i) * k + j]-= c0 * t0[j] + c1 * t1[j];
   }
  }
  if(!indep) return nu_;
  // G' = M'[O,O] - M'[O,B] W M'[B,O] の非零を 1 つ探し、その 2 つの添字で B を延ばす
  int pi= -1, pj= -1;
  {
   std::vector<int> cand;
   for(int q= 0; q < O; ++q)
    if(ra[q] != Z() || rb[q] != Z()) cand.push_back(oidx[q]);
   for(int ii: cand) {
    std::vector<Z> u(k), z(k);
    for(int p= 0; p < k; ++p) u[p]= M_[std::size_t(ii) * n + B_[p]];
    for(int p= 0; p < k; ++p)
     if(u[p] != Z())
      for(int q= 0; q < k; ++q) z[q]+= u[p] * W_[std::size_t(p) * k + q];
    for(int jj: cand) {
     if(jj == ii) continue;
     Z g= M_[std::size_t(ii) * n + jj];
     for(int q= 0; q < k; ++q)
      if(M_[std::size_t(B_[q]) * n + jj] != Z()) g-= z[q] * M_[std::size_t(B_[q]) * n + jj];
     if(g != Z()) {
      pi= ii, pj= jj;
      break;
     }
    }
    if(pi >= 0) break;
   }
   if(pi < 0) {
    assert(false && "linear_matroid_parity: no 2 x 2 pivot found");
    return nu_;
   }
  }
  // B に pi, pj を足し、ブロックの逆行列で W を作り直す。A21 = -A12^T (交代行列)
  {
   const int k2= k + 2;
   std::vector<int> B2= B_;
   B2.push_back(pi), B2.push_back(pj);
   std::vector<Z> a12(std::size_t(k) * 2);
   for(int p= 0; p < k; ++p) a12[std::size_t(p) * 2]= M_[std::size_t(B_[p]) * n + pi], a12[std::size_t(p) * 2 + 1]= M_[std::size_t(B_[p]) * n + pj];
   std::vector<Z> WA(std::size_t(k) * 2), AW2(std::size_t(2) * k);
   for(int p= 0; p < k; ++p)
    for(int c= 0; c < 2; ++c) {
     Z sum;
     for(int q= 0; q < k; ++q) sum+= W_[std::size_t(p) * k + q] * a12[std::size_t(q) * 2 + c];
     WA[std::size_t(p) * 2 + c]= sum;
    }
   for(int c= 0; c < 2; ++c)
    for(int q= 0; q < k; ++q) {
     Z sum;
     for(int p= 0; p < k; ++p) sum-= a12[std::size_t(p) * 2 + c] * W_[std::size_t(p) * k + q];
     AW2[std::size_t(c) * k + q]= sum;
    }
   // S2 = A22 - A21 W A12
   Z S2[2][2];
   for(int r= 0; r < 2; ++r)
    for(int c= 0; c < 2; ++c) {
     Z sum;
     for(int q= 0; q < k; ++q) sum+= AW2[std::size_t(r) * k + q] * a12[std::size_t(q) * 2 + c];
     S2[r][c]= M_[std::size_t(r ? pj : pi) * n + (c ? pj : pi)] - sum;
    }
   Z Si2[2][2];
   if(!inv2(S2, Si2)) {
    assert(false && "linear_matroid_parity: singular 2 x 2 Schur complement (choose another seed)");
    return nu_;
   }
   std::vector<Z> Wn(std::size_t(k2) * k2);
   for(int p= 0; p < k; ++p)
    for(int q= 0; q < k; ++q) {
     Z sum= W_[std::size_t(p) * k + q];
     for(int r= 0; r < 2; ++r)
      for(int c= 0; c < 2; ++c) sum+= WA[std::size_t(p) * 2 + r] * Si2[r][c] * AW2[std::size_t(c) * k + q];
     Wn[std::size_t(p) * k2 + q]= sum;
    }
   for(int p= 0; p < k; ++p)
    for(int c= 0; c < 2; ++c) {
     Z sum;
     for(int r= 0; r < 2; ++r) sum+= WA[std::size_t(p) * 2 + r] * Si2[r][c];
     Wn[std::size_t(p) * k2 + (k + c)]= -sum;
    }
   for(int r= 0; r < 2; ++r)
    for(int q= 0; q < k; ++q) {
     Z sum;
     for(int c= 0; c < 2; ++c) sum+= Si2[r][c] * AW2[std::size_t(c) * k + q];
     Wn[std::size_t(k + r) * k2 + q]= -sum;
    }
   for(int r= 0; r < 2; ++r)
    for(int c= 0; c < 2; ++c) Wn[std::size_t(k + r) * k2 + (k + c)]= Si2[r][c];
   B_= std::move(B2);
   for(int p= 0; p < k2; ++p) posb_[B_[p]]= p;
   W_= std::move(Wn);
   k_= k2, ++nu_;
  }
  return nu_;
 }
};
}  // namespace linear_matroid_parity_internal
// 密なベクトル。a.size() = 2 m r で、要素 x のベクトルは a[x r], ..., a[x r + r - 1]。
// 種は 0 を渡すと固定の種を使う。
template <class Z> int linear_matroid_parity_size(int r, const std::vector<Z>& a, std::uint64_t seed= 0) {
 using u64= std::uint64_t;
 if(r <= 0) {
  assert(a.empty());
  return 0;
 }
 assert(a.size() % (2 * std::size_t(r)) == 0);
 const int m= int(a.size() / (2 * std::size_t(r)));
 auto get= [&](int x, std::vector<std::pair<int, Z>>& out) {
  const Z* v= &a[std::size_t(x) * r];
  for(int j= 0; j < r; ++j)
   if(v[j] != Z()) out.emplace_back(j, v[j]);
 };
 return linear_matroid_parity_internal::size_impl<Z>(r, m, get, seed ? seed : u64(0x243f6a8885a308d3ull));
}
// 非零だけ。offset.size() = 2m + 1 で、要素 x のベクトルの非零は (pos[j], val[j]) (offset[x] <= j < offset[x+1])。
template <class Z> int linear_matroid_parity_size(int r, const std::vector<int>& offset, const std::vector<int>& pos, const std::vector<Z>& val, std::uint64_t seed= 0) {
 using u64= std::uint64_t;
 assert(offset.size() % 2 == 1 && pos.size() == val.size());
 const int m= int(offset.size() / 2);
 if(r <= 0 || m == 0) return 0;
 auto get= [&](int x, std::vector<std::pair<int, Z>>& out) {
  for(int j= offset[x]; j < offset[x + 1]; ++j) out.emplace_back(pos[j], val[j]);
 };
 return linear_matroid_parity_internal::size_impl<Z>(r, m, get, seed ? seed : u64(0x243f6a8885a308d3ull));
}
// 最大の組の番号を昇順に返す。組の数 m だけ rank を回す (O(m r^3)) ので、大きさだけ要るときは linear_matroid_parity_size を使う。
template <class Z> std::vector<int> linear_matroid_parity_set(int r, const std::vector<Z>& a, std::uint64_t seed= 0) {
 using u64= std::uint64_t;
 if(r <= 0) {
  assert(a.empty());
  return {};
 }
 assert(a.size() % (2 * std::size_t(r)) == 0);
 const int m= int(a.size() / (2 * std::size_t(r)));
 auto get= [&](int x, std::vector<std::pair<int, Z>>& out) {
  const Z* v= &a[std::size_t(x) * r];
  for(int j= 0; j < r; ++j)
   if(v[j] != Z()) out.emplace_back(j, v[j]);
 };
 return linear_matroid_parity_internal::set_impl<Z>(r, m, get, seed ? seed : u64(0x243f6a8885a308d3ull));
}
// 最大の組の番号を昇順に返す (非零だけの形)。
template <class Z> std::vector<int> linear_matroid_parity_set(int r, const std::vector<int>& offset, const std::vector<int>& pos, const std::vector<Z>& val, std::uint64_t seed= 0) {
 using u64= std::uint64_t;
 assert(offset.size() % 2 == 1 && pos.size() == val.size());
 const int m= int(offset.size() / 2);
 if(r <= 0 || m == 0) return {};
 auto get= [&](int x, std::vector<std::pair<int, Z>>& out) {
  for(int j= offset[x]; j < offset[x + 1]; ++j) out.emplace_back(pos[j], val[j]);
 };
 return linear_matroid_parity_internal::set_impl<Z>(r, m, get, seed ? seed : u64(0x243f6a8885a308d3ull));
}

// 組を先頭から 1 つずつ足したときの最大の組の数。ans[i] は組 0 から組 i までの答え (長さ m)。
// 1 組あたり O(r^2) で、linear_matroid_parity_size を m 回呼ぶより速い。
// 非零だけの形。
template <class Z> std::vector<int> linear_matroid_parity_prefix_sizes(int r, const std::vector<int>& offset, const std::vector<int>& pos, const std::vector<Z>& val, std::uint64_t seed= 0) {
 using u64= std::uint64_t;
 assert(offset.size() % 2 == 1 && pos.size() == val.size());
 const int m= int(offset.size() / 2);
 std::vector<int> res;
 if(r <= 0 || m == 0) return std::vector<int>(m, 0);
 linear_matroid_parity_internal::PrefixState<Z> st(r);
 linear_matroid_parity_internal::SplitMix rng(seed ? seed : u64(0x243f6a8885a308d3ull));
 std::vector<std::pair<int, Z>> a, b;
 res.reserve(m);
 for(int i= 0; i < m; ++i) {
  a.clear(), b.clear();
  for(int j= offset[2 * i]; j < offset[2 * i + 1]; ++j) a.emplace_back(pos[j], val[j]);
  for(int j= offset[2 * i + 1]; j < offset[2 * i + 2]; ++j) b.emplace_back(pos[j], val[j]);
  res.push_back(st.add(a, b, linear_matroid_parity_internal::random_nonzero<Z>(rng)));
 }
 return res;
}
// 密なベクトルの形。
template <class Z> std::vector<int> linear_matroid_parity_prefix_sizes(int r, const std::vector<Z>& a, std::uint64_t seed= 0) {
 using u64= std::uint64_t;
 if(r <= 0) {
  assert(a.empty());
  return {};
 }
 assert(a.size() % (2 * std::size_t(r)) == 0);
 const int m= int(a.size() / (2 * std::size_t(r)));
 linear_matroid_parity_internal::PrefixState<Z> st(r);
 linear_matroid_parity_internal::SplitMix rng(seed ? seed : u64(0x243f6a8885a308d3ull));
 std::vector<std::pair<int, Z>> va, vb;
 std::vector<int> res;
 res.reserve(m);
 for(int i= 0; i < m; ++i) {
  va.clear(), vb.clear();
  for(int j= 0; j < r; ++j) {
   if(a[std::size_t(2 * i) * r + j] != Z()) va.emplace_back(j, a[std::size_t(2 * i) * r + j]);
   if(a[std::size_t(2 * i + 1) * r + j] != Z()) vb.emplace_back(j, a[std::size_t(2 * i + 1) * r + j]);
  }
  res.push_back(st.add(va, vb, linear_matroid_parity_internal::random_nonzero<Z>(rng)));
 }
 return res;
}
