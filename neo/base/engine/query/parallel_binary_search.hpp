#pragma once
#include <algorithm>
#include <cassert>
#include <vector>
// 並列二分探索 (全体二分)。問いをまとめて二分し、段ごとに状態を初めに戻して、更新を先頭から当て直す。
//   auto ans= parallel_binary_search(q, ok, ng, init, upd, check);
// 問い i の答えは、check(i) が初めて真になる更新の数 t (ok <= t < ng) で、真にならなければ ng。
// check(i) は、更新 0..t-1 を当てた状態で問い i が満たされるかを返す。t について、偽が続いたあと真に
// なる (単調) ことを前提にする。init() は状態を更新 0 個の状態に戻し、upd(t) は t 番目 (0 始まり) の
// 更新を当てる。upd が呼ばれるのは 0..ng-2、check が呼ばれるのは ok..ng-1 で、ng は「無い」を表す。
// 段の数は O(log(ng - ok)) で、1 段あたり init が 1 回、upd が高々 ng - 1 回、check が高々 q 回。
// 同じ段の問いは mid の昇順に見るので、upd は t の昇順で 1 回ずつ呼ばれる。
template <class Init, class Upd, class Check>
std::vector<int> parallel_binary_search(int q, int ok, int ng, const Init& init, const Upd& upd, const Check& check) {
 assert(0 <= q);
 assert(0 <= ok && ok <= ng);
 std::vector<int> lo(q, ok - 1), hi(q, ng), id(q), mid(q);
 // 段ごとに、まだ幅のある問いを mid の順に並べる。値域が問いの数に比べて小さければ数えて前詰めにし、
 // 広ければ mid で並べ替える (値域が 1e9 などのとき)。
 const int range= ng - ok;
 const bool small= (long long)range <= 4LL * (q + 1);
 std::vector<int> start, cur, bucket;
 if(small) start.assign(range + 2, 0);
 while(true) {
  int cnt= 0;
  for(int i= 0; i < q; ++i) {
   if(hi[i] - lo[i] > 1) mid[i]= lo[i] + (hi[i] - lo[i]) / 2, id[cnt++]= i;
  }
  if(cnt == 0) break;
  if(small) {
   // mid - ok の桶に問いを配る。start[b] から start[b + 1] の手前までが桶 b で、mid の昇順になる。
   std::fill(start.begin(), start.end(), 0);
   for(int k= 0; k < cnt; ++k) ++start[mid[id[k]] - ok + 1];
   for(int b= 0; b <= range; ++b) start[b + 1]+= start[b];
   cur.assign(start.begin(), start.end() - 1);
   bucket.resize(cnt);
   for(int k= 0; k < cnt; ++k) {
    const int i= id[k];
    bucket[cur[mid[i] - ok]++]= i;
   }
   std::copy(bucket.begin(), bucket.end(), id.begin());
  } else {
   std::sort(id.begin(), id.begin() + cnt, [&](int x, int y) { return mid[x] < mid[y]; });
  }
  // 状態を戻して、mid の昇順に更新を当てながら判定する。upd は 1 段で 1 回ずつしか呼ばない。
  init();
  int t= 0;
  for(int k= 0; k < cnt; ++k) {
   const int i= id[k];
   while(t < mid[i]) upd(t++);
   if(check(i)) hi[i]= mid[i];
   else lo[i]= mid[i];
  }
 }
 return hi;
}
