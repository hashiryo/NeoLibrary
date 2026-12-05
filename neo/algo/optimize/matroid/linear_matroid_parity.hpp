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
  for(const auto& [u, au]: va)
   for(const auto& [v, bv]: vb) {
    const Z t= x * au * bv;
    mat[std::size_t(u) * r + v]+= t, mat[std::size_t(v) * r + u]-= t;
   }
  for(const auto& [u, bu]: vb)
   for(const auto& [v, av]: va) {
    const Z t= x * bu * av;
    mat[std::size_t(u) * r + v]-= t, mat[std::size_t(v) * r + u]+= t;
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
