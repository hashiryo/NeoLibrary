#pragma once
#include <algorithm>
#include <cassert>
#include <climits>
#include <cmath>
#include <utility>
#include <vector>
// 区間スケジューリングの動的データ構造。半開区間 [l, r) (l < r) の集まりに挿入と削除を受け付け、
// 各変更のあとに互いに重ならない区間の最大個数 (終点と始点が等しい 2 つは重ならない) を返す。
// 同じ区間が複数あるときは、それぞれ別の区間として扱う (取っ手が別々に返る)。
// 方式は、論文 "Exact dynamic interval scheduling with polylogarithmic update time" (2026) の
// 終点の順の走査の写像を、ブロックに分けて明示的に持ち、写像の合成でブロックをつなぐ形である。
// 終点の順の走査の写像は、入力のしきい値 x から、その範囲の区間を終点の順に見て l >= x なら取って
// x = r に進む走査が (取る数, 最後の x) を返す写像で、範囲を分けると写像の合成でつながる。
// 区間を (r, 取っ手) の順に並べ、長さ B から 2B ほどのブロックに分ける。各ブロックは、走査の写像を
// x の区間ごとの (取る数, 最後の x) の列として持つ。区間の数が s のブロックの写像の区間の数は
// 高々 s + 1 で、終点のいちばん遅い区間から順に、境界 l で前の区間を押しのけながら重ねると O(s log s)
// で作れる。全体の答えは、前のブロックの最後の x を次のブロックに渡しながらブロックを順に評価して
// 求め、挿入・削除のたびに作り直して持つ。論文の永続な木と版の仕組みは使わず、変わったブロックを
// 素直に作り直す簡略化をしている。詳細は md を参照。
// - 容量 n は構築子で渡す。0 <= n。生きた区間の数は常に 0 <= size() <= n で、n を超える挿入は
//   assert で止まる。
// - insert(l, r) は l < r (assert) の区間を入れ、取っ手 (0 <= h < n) を返す。取っ手は消すと
//   再利用されることがある。
// - erase(h) は生きた取っ手 h の区間を消す (0 <= h < n で生きていることを assert で確かめる)。
// - answer() は O(1) で、互いに重ならない区間の最大個数を返す。空なら 0。
class DynamicIntervalScheduling {
public:
 explicit DynamicIntervalScheduling(int n): cap_(n), size_(0), high_(0), ans_(0) {
  assert(n >= 0);
  base_= std::max(16, int(std::sqrt(double(n)) * 0.7) + 1);
  limit_= 2 * base_;
  slot_l_.assign(n, 0), slot_r_.assign(n, 0), alive_.assign(n, 0);
 }
 int capacity() const { return cap_; }
 int size() const { return size_; }
 int answer() const { return ans_; }
 // 半開区間 [l, r) を挿入し、取っ手を返す。
 int insert(long long l, long long r) {
  assert(l < r);
  assert(size_ < cap_);
  int h;
  if(free_.empty()) {
   h= high_++;
   assert(h < cap_);
  } else {
   h= free_.back(), free_.pop_back();
  }
  slot_l_[h]= l, slot_r_[h]= r, alive_[h]= 1;
  ++size_;
  const Item it{r, l, h};
  if(blocks_.empty()) {
   blocks_.emplace_back();
   blocks_.back().items.push_back(it);
   blocks_.back().build();
  } else {
   int bi= first_block_at_or_after(r, h);
   if(bi == (int)blocks_.size()) --bi;
   std::vector<Item>& v= blocks_[bi].items;
   v.insert(v.begin() + lower_bound_item(v, r, h), it);
   blocks_[bi].build();
   if((int)v.size() > limit_) split_block(bi);
  }
  refresh_answer();
  return h;
 }
 // 取っ手 h の区間を消す。
 void erase(int h) {
  assert(0 <= h && h < high_);
  assert(alive_[h]);
  const long long l= slot_l_[h], r= slot_r_[h];
  alive_[h]= 0, free_.push_back(h), --size_;
  const int bi= first_block_at_or_after(r, h);
  assert(bi < (int)blocks_.size());
  {
   std::vector<Item>& v= blocks_[bi].items;
   const int pos= lower_bound_item(v, r, h);
   assert(pos < (int)v.size() && v[pos].r == r && v[pos].h == h && v[pos].l == l);
   v.erase(v.begin() + pos);
  }
  if(blocks_[bi].items.empty()) {
   blocks_.erase(blocks_.begin() + bi);
  } else {
   blocks_[bi].build();
   if((int)blocks_[bi].items.size() < base_ / 2 && (int)blocks_.size() > 1) {
    const int oi= bi + 1 < (int)blocks_.size() ? bi + 1 : bi - 1;
    merge_blocks(std::min(bi, oi), std::max(bi, oi));
   }
  }
  refresh_answer();
 }
private:
 struct Item {
  long long r, l;
  int h;
 };
 struct Block {
  std::vector<Item> items;     // (r, h) の昇順
  std::vector<long long> hi;   // 写像の区間の右端 (しきい値)。降順 (添字 0 がいちばん大きい)
  std::vector<long long> fin;  // hi と同じ並びの、最後の x
  std::vector<int> cnt;        // hi と同じ並びの、取る数
  // 写像を作る。区間を後ろから見て、x <= l の範囲を (cnt + 1, fin) で押しのける。
  void build() {
   const int s= (int)items.size();
   hi.clear(), fin.clear(), cnt.clear();
   hi.reserve(s), fin.reserve(s), cnt.reserve(s);
   for(int k= s; k-- > 0;) {
    const long long l= items[k].l, r= items[k].r;
    int c= 0;
    long long f= r;
    const int lo= count_ge(r);
    if(lo > 0) c= cnt[lo - 1], f= fin[lo - 1];
    while(!hi.empty() && hi.back() <= l) hi.pop_back(), fin.pop_back(), cnt.pop_back();
    hi.push_back(l), fin.push_back(f), cnt.push_back(c + 1);
   }
  }
  // hi で x 以上の要素の数 (降順の配列で、条件を満たす先頭からの個数)。
  [[gnu::always_inline]] int count_ge(long long x) const {
   int lo= 0, len= (int)hi.size();
   const long long* p= hi.data();
   while(len > 0) {
    const int half= len >> 1, mid= lo + half;
    if(p[mid] >= x) lo= mid + 1, len-= half + 1;
    else len= half;
   }
   return lo;
  }
  // しきい値 x での走査の (取る数, 最後の x)。どの区間にも届かなければ (0, x)。
  [[gnu::always_inline]] void eval(long long x, int& c, long long& f) const {
   const int lo= count_ge(x);
   if(lo == 0) c= 0, f= x;
   else c= cnt[lo - 1], f= fin[lo - 1];
  }
 };
 int cap_, size_, high_, ans_, base_, limit_;
 std::vector<long long> slot_l_, slot_r_;
 std::vector<char> alive_;
 std::vector<int> free_;
 std::vector<Block> blocks_;
 // (r, h) が token 以上の最初のブロック。無ければ blocks_.size()。
 [[gnu::always_inline]] int first_block_at_or_after(long long r, int h) const {
  int lo= 0, hi= (int)blocks_.size();
  while(lo < hi) {
   const int mid= (lo + hi) >> 1;
   const Item& last= blocks_[mid].items.back();
   if(last.r < r || (last.r == r && last.h < h)) lo= mid + 1;
   else hi= mid;
  }
  return lo;
 }
 // (r, h) が token 以上の最初の位置。
 [[gnu::always_inline]] static int lower_bound_item(const std::vector<Item>& v, long long r, int h) {
  int lo= 0, len= (int)v.size();
  const Item* p= v.data();
  while(len > 0) {
   const int half= len >> 1, mid= lo + half;
   if(p[mid].r < r || (p[mid].r == r && p[mid].h < h)) lo= mid + 1, len-= half + 1;
   else len= half;
  }
  return lo;
 }
 void split_block(int bi) {
  const int mid= (int)blocks_[bi].items.size() >> 1;
  Block nb;
  nb.items.assign(blocks_[bi].items.begin() + mid, blocks_[bi].items.end());
  blocks_[bi].items.resize(mid);
  blocks_[bi].build();
  nb.build();
  blocks_.insert(blocks_.begin() + bi + 1, std::move(nb));
 }
 void merge_blocks(int a, int b) {
  assert(a + 1 == b && 0 <= a && b < (int)blocks_.size());
  std::vector<Item>& va= blocks_[a].items;
  va.insert(va.end(), blocks_[b].items.begin(), blocks_[b].items.end());
  blocks_.erase(blocks_.begin() + b);
  blocks_[a].build();
  if((int)blocks_[a].items.size() > limit_) split_block(a);
 }
 // ブロックを先頭から順に評価して、全体の答えを更新する。
 void refresh_answer() {
  long long x= LLONG_MIN;
  int total= 0;
  for(const Block& b: blocks_) {
   int c;
   long long f;
   b.eval(x, c, f);
   total+= c, x= f;
  }
  ans_= total;
 }
};
