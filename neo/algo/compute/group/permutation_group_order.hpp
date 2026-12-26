#pragma once
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <utility>
#include <vector>
// [0, n) の置換の列が生成する群 G <= S_n の位数と、置換が G に入るかの判定。
// 置換 p は p[i] を i の行き先とする長さ n の列。生成元に恒等置換や重複があってよく、列が空なら単位群になる。
//   permutation_group_order(n, generators, mod): 位数を mod で割った余り。
//   PermutationGroup(n, generators): 群を持つ型。位数のほかに、置換が入るかの判定もできる。
// 中は incremental Schreier-Sims。レベル i に、i 未満の点をすべて止める元で i を移せる先 (軌道) ごとの代表元を持つ (固定部分群の
// 鎖)。位数は軌道の大きさの積で、割り算をしないので mod は素数でなくてよい。代表元は逆だけを持ち、レベル i の元は i 以上の点しか
// 動かさないので、積も i 以上の点だけを計算する。生成元 G 個で構築は O(n^5 + G n^2) 時間、O(n^3) の領域。
// 参考: https://arxiv.org/abs/math/9201304 (Knuth, Efficient representation of perm groups)
// 鎖の作り方は、reinsirk の sirkit-cpp-library の Math/Permutation_Group.cpp (CC0-1.0、
// https://github.com/reinsirk/sirkit-cpp-library) による。
class PermutationGroup {
public:
 using Permutation= std::vector<int>;
private:
 // 代表元の逆と、積を調べ終えた生成元の数。
 struct Rep {
  Permutation inv;
  std::size_t done;
 };
 // slot[x - i] は、i を x に移す代表元の番号 (無ければ -1)。reps[0] は恒等置換。
 struct Level {
  std::vector<int> slot;
  std::vector<Rep> reps;
  std::vector<Permutation> gens;
 };
 int n;
 std::vector<Level> levels;
 Permutation prod, rest;  // 作業用。調べる積と、それを代表元で割っていく途中
 // i 未満を止める置換 p に、左から代表元の逆を掛ける (i 以上の点だけを計算する)。
 void reduce(Permutation& p, int i, const Permutation& inv) const {
  for(int k= i; k < n; ++k) p[k]= inv[p[k]];
 }
 // i 未満を止める置換 p が、レベル i 以降の代表元の積で書けるか。p は書き換わる。
 bool sift(int i, Permutation& p) const {
  for(; i < n; ++i) {
   const int x= p[i];
   if(x == i) continue;
   const Level& l= levels[i];
   const int s= l.slot[x - i];
   if(s < 0) return false;
   reduce(p, i, l.reps[s].inv);
  }
  return true;
 }
 // i 未満を止める prod が書けなければレベル i の生成元に足し、代表元と生成元の積を、現れた順に 1 回ずつ調べる。
 void extend(int i) {
  if(i == n) return;
  for(int k= i; k < n; ++k) rest[k]= prod[k];
  if(sift(i, rest)) return;
  Level& l= levels[i];
  l.gens.push_back(prod);
  for(std::size_t r= 0; r < l.reps.size(); ++r)
   while(l.reps[r].done < l.gens.size()) {
    const Permutation &g= l.gens[l.reps[r].done++], &inv= l.reps[r].inv;
    for(int k= i; k < n; ++k) prod[inv[k]]= g[k];
    int& s= l.slot[prod[i] - i];
    if(s < 0) {
     s= int(l.reps.size()), l.reps.push_back({Permutation(n), 0});
     for(int k= i; k < n; ++k) l.reps.back().inv[prod[k]]= k;
    } else reduce(prod, i, l.reps[s].inv), extend(i + 1);  // 代表元で割ると i も止まる
   }
 }
 bool valid(std::span<const int> p) const {
  std::vector<char> seen(n);
  if(p.size() != std::size_t(n)) return false;
  for(int x: p)
   if(x < 0 || x >= n || seen[x]++) return false;
  return true;
 }
public:
 PermutationGroup(int n_, std::span<const Permutation> generators): n(n_), prod(n_), rest(n_) {
  assert(n >= 0);
  Permutation id(n);
  std::iota(id.begin(), id.end(), 0);
  levels.resize(n);
  for(int i= 0; i < n; ++i) levels[i].slot.assign(n - i, -1), levels[i].slot[0]= 0, levels[i].reps.push_back({id, 0});
  for(const Permutation& g: generators) {
   assert(valid(g));
   prod= g, extend(0);
  }
 }
 int degree() const { return n; }
 // p が群に入るか。O(n^2)
 bool contains(std::span<const int> p) const {
  assert(valid(p));
  Permutation q(p.begin(), p.end());
  return sift(0, q);
 }
 // i 未満の点をすべて止める元で i を移せる先の数を、i ごとに返す。位数はこの積。
 std::vector<int> stabilizer_indices() const {
  std::vector<int> r(n);
  for(int i= 0; i < n; ++i) r[i]= int(levels[i].reps.size());
  return r;
 }
 // 位数を mod (1 以上) で割った余り。
 std::uint32_t order_mod(std::uint32_t mod) const {
  assert(mod > 0);
  std::uint64_t r= 1 % mod;
  for(const Level& l: levels) r= r * l.reps.size() % mod;
  return std::uint32_t(r);
 }
};
namespace permutation_group_internal {
// 生成元だけから S_n だと示せるか (示せないときは false で、S_n かもしれない)。2-サイクルがちょうど 1 つで、ほかのサイクルが
// すべて奇数長の生成元があれば、その奇数乗が互換になる。互換の共役で頂点を結び、全点がつながれば S_n。O(n G α(n))。
inline bool is_symmetric(int n, const std::vector<std::vector<int>>& gens) {
 if(n < 3 || gens.size() < 2) return false;
 std::vector<std::pair<int, int>> es;  // つながった互換 (a b)
 for(const auto& g: gens) {
  std::vector<char> seen(n);
  int two= 0;
  bool ok= true;
  for(int i= 0; i < n && ok; ++i) {
   int len= 0;
   for(int j= i; !seen[j]; j= g[j]) seen[j]= 1, ++len;
   if(len == 2) ++two, es.assign(1, {i, g[i]});
   else if(len && len % 2 == 0) ok= false;
  }
  if(ok && two == 1) break;
  es.clear();
 }
 if(es.empty()) return false;
 std::vector<int> par(n);
 std::iota(par.begin(), par.end(), 0);
 auto unite= [&](int x, int y) {
  while(x != par[x]) x= par[x]= par[par[x]];
  while(y != par[y]) y= par[y]= par[par[y]];
  return x != y && (par[x]= y, true);
 };
 unite(es[0].first, es[0].second);
 for(std::size_t i= 0; i < es.size(); ++i)
  for(const auto& g: gens) {
   const int x= g[es[i].first], y= g[es[i].second];
   if(unite(x, y)) es.emplace_back(x, y);
  }
 return int(es.size()) == n - 1;
}
}  // namespace permutation_group_internal
inline unsigned permutation_group_order(int n, const std::vector<std::vector<int>>& generators, unsigned mod= 998244353) {
 if(mod <= 1) return 0;
 if(!permutation_group_internal::is_symmetric(n, generators)) return PermutationGroup(n, generators).order_mod(mod);
 unsigned long long r= 1;
 for(int i= 2; i <= n; ++i) r= r * unsigned(i) % mod;
 return unsigned(r);
}
