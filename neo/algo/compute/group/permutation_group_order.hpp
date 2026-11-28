#pragma once
#include <cstdint>
#include <cstddef>
#include <utility>
#include <vector>
// 置換 p (p[i] は i の行き先) が生成する群 G <= S_n の位数を mod で割った余りを返す。
// 合成は (p q)[i] = p[q[i]]。0 <= p[i] < n で、各 p は全単射。生成元に恒等置換や重複があってよい。
// incremental Schreier–Sims (Knuth の Algorithm A/B) で、各レベルの軌道の大きさの積を掛ける
// (割り算はしないので mod は素数でなくてよい)。最初に、2-サイクルがちょうど 1 つで他のサイクルが
// すべて奇数長の生成元から転置を作り、その共役でできる辺が全点を連結なら S_n として n! を返す。
//
// 代表元 T[i][x] (i を x に写す元)、その逆 invT[i][x]、has/done は n*n のフラットな配列に置き、
// 置換は長さ n の int の並びとして持つ。作業用の置換は深さごとに 1 本で、処理の途中で
// 確保しない。n = 50 で核が 1 割ほど速くなり、確保の回数が n^2 から数回になる。
// 記録は algo-notes の notes/heavy-algorithms.md。
inline unsigned permutation_group_order(int n, const std::vector<std::vector<int>>& generators, unsigned mod = 998244353) {
 if(mod <= 1) return 0;
 // 入力だけで S_n を証明する。失敗したら通常の鎖に落とす。
 auto certifies_symmetric= [&]() {
  if(n < 3 || generators.size() < 2) return false;
  int a= -1, b= -1;
  for(auto& g: generators) {
   std::vector<char> seen(n, 0);
   int two= 0, A= -1, B= -1;
   bool ok= true;
   for(int i= 0; i < n && ok; ++i) {
    if(seen[i]) continue;
    int len= 0, j= i;
    do {
     seen[j]= 1, j= g[j], ++len;
    } while(j != i);
    if(len == 2) ++two, A= i, B= g[i];
    else if(len % 2 == 0) ok= false;
   }
   if(ok && two == 1) {
    a= A, b= B;
    break;
   }
  }
  if(a < 0) return false;
  std::vector<int> par(n, -1);
  auto find= [&](int x) {
   int r= x;
   while(par[r] >= 0) r= par[r];
   while(x != r) {
    int p= par[x];
    par[x]= r, x= p;
   }
   return r;
  };
  auto unite= [&](int x, int y) {
   x= find(x), y= find(y);
   if(x == y) return false;
   if(par[x] > par[y]) std::swap(x, y);
   par[x]+= par[y], par[y]= x;
   return true;
  };
  unite(a, b);
  std::vector<std::pair<int, int>> edges{{a, b}};
  for(std::size_t ei= 0; ei < edges.size(); ++ei) {
   auto [u, v]= edges[ei];
   for(auto& p: generators) {
    const int x= p[u], y= p[v];
    if(!unite(x, y)) continue;
    edges.emplace_back(x, y);
    if((int)edges.size() == n - 1) return true;
   }
  }
  return false;
 };
 unsigned long long ans= 1;
 if(certifies_symmetric()) {
  for(int i= 2; i <= n; ++i) ans= ans * (unsigned)i % mod;
  return (unsigned)ans;
 }
 // 鎖。レベル i は i を固定する元からなる。置換はすべて長さ n の int の並び。
 struct Chain {
  int n;
  std::vector<int> T, invT;  // (i*n + x)*n の位置に n 個
  std::vector<char> has;     // i*n + x
  std::vector<int> done;     // i*n + x
  std::vector<int> orbit;    // i*n + k (k < orbit_len[i])
  std::vector<int> orbit_len, s_cnt;
  std::vector<std::vector<int>> S;  // レベル i の生成元を詰めた長さ s_cnt[i]*n の配列
  std::vector<int> work;            // 深さごとの作業用の置換。1 段で 2 本使うので 2n+4 本
  std::vector<int> tmp;

  explicit Chain(int n_): n(n_), T((std::size_t)n_*n_*n_), invT((std::size_t)n_*n_*n_), has((std::size_t)n_*n_, 0), done((std::size_t)n_*n_, 0), orbit((std::size_t)n_*n_), orbit_len(n_, 0), s_cnt(n_, 0), S(n_), work((std::size_t)(2*n_ + 4)*n_), tmp(n_) {
   for(int i= 0; i < n; ++i) {
    int* t= at(i, i), *u= inv_at(i, i);
    for(int k= 0; k < n; ++k) t[k]= k, u[k]= k;
    has[(std::size_t)i*n + i]= 1;
    orbit[(std::size_t)i*n]= i, orbit_len[i]= 1;
   }
  }
  int* at(int i, int x) { return T.data() + ((std::size_t)i*n + x)*n; }
  int* inv_at(int i, int x) { return invT.data() + ((std::size_t)i*n + x)*n; }
  int* buf(int depth) { return work.data() + (std::size_t)depth*n; }

  // g をレベル start 以降で sift する。表せなければ false。g は書き換えてよい。
  bool contains(int* g, int start) {
   for(int i= start; i < n; ++i) {
    const int x= g[i];
    if(x == i) continue;
    if(!has[(std::size_t)i*n + x]) return false;
    const int* u= inv_at(i, x);
    for(int k= 0; k < n; ++k) tmp[k]= u[g[k]];
    for(int k= 0; k < n; ++k) g[k]= tmp[k];
   }
   return true;
  }
  // g (buf(depth)) をレベル i で処理する。
  void process(int i, int depth) {
   if(i == n) return;
   int* g= buf(depth);
   const int x= g[i];
   if(!has[(std::size_t)i*n + x]) {
    int* t= at(i, x), *u= inv_at(i, x);
    for(int k= 0; k < n; ++k) t[k]= g[k], u[g[k]]= k;
    has[(std::size_t)i*n + x]= 1;
    orbit[(std::size_t)i*n + orbit_len[i]++]= x;
    return;
   }
   if(x != i) {
    const int* u= inv_at(i, x);
    int* h= buf(depth + 1);
    for(int k= 0; k < n; ++k) h[k]= u[g[k]];
   } else {
    // x == i なら g をそのまま次へ渡す。
    int* h= buf(depth + 1);
    for(int k= 0; k < n; ++k) h[k]= g[k];
   }
   if(!contains(buf(depth + 1), i + 1)) extend(i + 1, depth + 1);
  }
  // g (buf(depth)) をレベル i の生成元に足す。
  void extend(int i, int depth) {
   const int* g= buf(depth);
   S[i].insert(S[i].end(), g, g + n);
   const int si= ++s_cnt[i];
   for(int ok= 0; ok < orbit_len[i]; ++ok) {
    const int x= orbit[(std::size_t)i*n + ok];
    while(done[(std::size_t)i*n + x] < si) {
     const int j= done[(std::size_t)i*n + x]++;
     const int* s= S[i].data() + (std::size_t)j*n;
     const int* t= at(i, x);
     int* h= buf(depth + 1);
     for(int k= 0; k < n; ++k) h[k]= s[t[k]];
     process(i, depth + 1);
    }
   }
  }
 };
 Chain ch(n);
 for(auto& g: generators) {
  int* s= ch.buf(0);
  for(int k= 0; k < n; ++k) s[k]= g[k];
  if(!ch.contains(s, 0)) ch.extend(0, 0);
 }
 ans= 1;
 for(int i= 0; i < n; ++i) ans= ans * (unsigned)ch.orbit_len[i] % mod;
 return (unsigned)ans;
}
