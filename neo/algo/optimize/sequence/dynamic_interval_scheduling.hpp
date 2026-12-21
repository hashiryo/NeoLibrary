#pragma once
#include <algorithm>
#include <cassert>
#include <climits>
#include <cmath>
#include <utility>
#include <vector>
// 区間スケジューリングの動的データ構造。半開区間 [l, r) (l < r) の集まりに挿入と削除を受け付け、各変更のあとに互いに重ならない区間の最大個数 (終点と始点が等しい 2 つは重ならない) を返す。
// 同じ区間が複数あるときは、それぞれ別の区間として扱う (取っ手が別々に返る)。
// 方式は、論文 "Exact dynamic interval scheduling with polylogarithmic update time" (2026) の終点の順の走査の写像を、ブロックに分けて明示的に持つ形である。
// 終点の順の走査の写像は、しきい値 x からその範囲の区間を終点の順に見て l >= x なら取って x = r に進む走査が (取る数, 最後の x) を返す写像で、範囲を分けると写像の合成でつながる。
// 区間を (r, 取っ手) の順に並べ、長さ B から 2B ほどのブロックに分ける (B は 0.5 sqrt(n) を切り上げて最小 16)。
// 更新で変わったブロックは写像を作らずに区間を直接なめて評価し、写像は後ろへ伝える評価がそのブロックに届いたときに初めて作る。
// 各ブロックの写像は x の区間ごとの (取る数, 最後の x) の列で、区間の数が s のブロックでは高々 s + 1 個である。
// 終点のいちばん遅い区間から順に、境界 l で前の区間を押しのけながら重ねると O(s) で作れる。
// 全体の答えは、前のブロックの最後の x を次のブロックに渡しながらブロックを順に評価して求める。
// 更新のときは、変わったブロックから後ろへ評価を進め、出力 (最後の x) が前の評価と等しくなったブロックで止める。
// それより後ろのブロックは入力も写像も変わらないので、前の評価のままになる。
// ブロックの写像は直近の 2 つの入力の評価結果を覚えておく。
// 論文の永続な木と版の仕組みは使わず、変わったブロックを素直に作り直す簡略化をしている。詳細は md を参照。
// - 容量 n は構築子で渡す。0 <= n。生きた区間の数は常に 0 <= size() <= n で、n を超える挿入は assert で止まる。
// - insert(l, r) は l < r (assert) の区間を入れ、取っ手 (0 <= h < n) を返す。取っ手は消すと再利用されることがある。
// - erase(h) は生きた取っ手 h の区間を消す (0 <= h < n で生きていることを assert で確かめる)。
// - answer() は O(1) で、互いに重ならない区間の最大個数を返す。空なら 0。
class DynamicIntervalScheduling {
public:
 explicit DynamicIntervalScheduling(int n): cap_(n), size_(0), high_(0), ans_(0) {
  assert(n >= 0);
  base_= std::max(16, int(std::sqrt(double(n)) * 0.5) + 1);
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
   refresh_from(0);
  } else {
   int bi= first_block_at_or_after(r, h);
   if(bi == (int)blocks_.size()) --bi;
   std::vector<Item>& v= blocks_[bi].items;
   v.insert(v.begin() + lower_bound_item(v, r, h), it);
   blocks_[bi].mapped= false;
   if((int)v.size() > limit_) split_block(bi);
   refresh_from(bi);
  }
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
   ans_-= blocks_[bi].out_c;
   blocks_.erase(blocks_.begin() + bi);
   if(bi < (int)blocks_.size()) refresh_from(bi);
  } else {
   blocks_[bi].mapped= false;
   int start= bi;
   if((int)blocks_[bi].items.size() < base_ / 2 && (int)blocks_.size() > 1) {
    const int oi= bi + 1 < (int)blocks_.size() ? bi + 1 : bi - 1;
    start= std::min(bi, oi);
    merge_blocks(start, std::max(bi, oi));
   }
   refresh_from(start);
  }
 }
private:
 struct Item {
  long long r, l;
  int h;
 };
 struct Run {
  long long hi;   // 写像の区間の右端 (しきい値)
  long long fin;  // 最後の x
  int cnt;        // 取る数
 };
 struct Block {
  std::vector<Item> items;  // (r, h) の昇順
  std::vector<Run> runs;    // 写像の区間。hi が降順 (添字 0 がいちばん大きい)。n_ 個が有効
  int n_= 0;
  int out_c= 0;               // 最後に評価したときの取る数
  long long out_f= LLONG_MIN;  // 最後に評価したときの最後の x
  bool valid= false;          // out_f が、後ろのブロックの評価とつながっているか
  bool mapped= false;         // runs が items の写像として作ってあるか
  struct Cache {
   long long x, f;
   int c;
  };
  Cache c0_{}, c1_{};  // 直近の評価 (同じ入力 x が再び来たときに使う)
  int cache_n_= 0;
  // 写像を作る。区間を後ろから見て、x <= l の範囲を (cnt + 1, fin) で押しのける。
  // 終点の列は後ろから見て単調に下がるので、写像の境界の位置を指す lo は前に進める回数が全体で高々 2s になる。
  void build() {
   const int s= (int)items.size();
   if((int)runs.size() < s) runs.resize(s);
   Run* st= runs.data();
   int top= 0, lo= 0;
   for(int k= s; k-- > 0;) {
    const long long l= items[k].l, r= items[k].r;
    while(lo < top && st[lo].hi >= r) ++lo;
    int c= 0;
    long long f= r;
    if(lo > 0) c= st[lo - 1].cnt, f= st[lo - 1].fin;
    while(top > 0 && st[top - 1].hi <= l) {
     if(lo == top) --lo;
     --top;
    }
    st[top].hi= l, st[top].fin= f, st[top].cnt= c + 1, ++top;
   }
   n_= top;
   mapped= true;
   cache_n_= 0;
  }
  // 写像を作らずに、区間を終点の順になめて (取る数, 最後の x) を求める。
  [[gnu::always_inline]] void scan(long long x, int& c, long long& f) const {
   int cnt_= 0;
   const Item* p= items.data();
   const int s= (int)items.size();
   for(int k= 0; k < s; ++k)
    if(p[k].l >= x) ++cnt_, x= p[k].r;
   c= cnt_, f= x;
  }
  // hi で x 以上の要素の数 (降順の配列で、条件を満たす先頭からの個数)。
  [[gnu::always_inline]] int count_ge(long long x) const {
   int lo= 0, len= n_;
   const Run* p= runs.data();
   while(len > 0) {
    const int half= len >> 1, mid= lo + half;
    const bool ge= p[mid].hi >= x;
    lo= ge ? mid + 1 : lo;
    len= ge ? len - half - 1 : half;
   }
   return lo;
  }
  // しきい値 x での走査の (取る数, 最後の x)。どの区間にも届かなければ (0, x)。
  [[gnu::always_inline]] void eval(long long x, int& c, long long& f) {
   if(cache_n_ > 0) {
    if(c0_.x == x) {
     c= c0_.c, f= c0_.f;
     return;
    }
    if(cache_n_ > 1 && c1_.x == x) {
     c= c1_.c, f= c1_.f;
     return;
    }
   }
   const int lo= count_ge(x);
   if(lo == 0) c= 0, f= x;
   else c= runs[lo - 1].cnt, f= runs[lo - 1].fin;
   c1_= c0_, c0_= {x, f, c};
   if(cache_n_ < 2) ++cache_n_;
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
  blocks_[bi].mapped= false;
  blocks_[bi].valid= false;
  blocks_.insert(blocks_.begin() + bi + 1, std::move(nb));
 }
 void merge_blocks(int a, int b) {
  assert(a + 1 == b && 0 <= a && b < (int)blocks_.size());
  // まとめたブロックの古い出力は、後ろのブロックの評価とつながっていない。
  ans_-= blocks_[b].out_c;
  blocks_[a].valid= false;
  std::vector<Item>& va= blocks_[a].items;
  va.insert(va.end(), blocks_[b].items.begin(), blocks_[b].items.end());
  blocks_.erase(blocks_.begin() + b);
  blocks_[a].mapped= false;
  if((int)blocks_[a].items.size() > limit_) split_block(a);
 }
 // ブロック bi の評価をやり直し、後ろへ伝える。
 // 出力 (最後の x) が前と同じなら、それより後ろのブロックは入力も写像も変わらないので止める。
 void refresh_from(int bi) {
  long long x= bi == 0 ? LLONG_MIN : blocks_[bi - 1].out_f;
  const int K= (int)blocks_.size();
  for(int i= bi; i < K; ++i) {
   Block& b= blocks_[i];
   int c;
   long long f;
   if(!b.mapped) {
    if(i == bi) b.scan(x, c, f);
    else b.build(), b.eval(x, c, f);
   } else {
    b.eval(x, c, f);
   }
   ans_+= c - b.out_c;
   const bool stop= b.valid && f == b.out_f;
   b.out_c= c, b.out_f= f, b.valid= true;
   if(stop) break;
   x= f;
  }
 }
};
