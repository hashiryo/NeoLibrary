#pragma once
#include <algorithm>
#include <cassert>
#include <climits>
#include <cmath>
#include <memory>
#include <utility>
#include <vector>
// 区間スケジューリングの動的データ構造。半開区間 [l, r) (l < r) の集まりに挿入と削除を受け付け、各変更のあとに互いに重ならない区間の最大個数 (終点と始点が等しい 2 つは重ならない) を返す。
// 同じ区間が複数あるときは、それぞれ別の区間として扱う (取っ手が別々に返る)。
// 方式は、論文 "Exact dynamic interval scheduling with polylogarithmic update time" (2026) の終点の順の走査の写像を、ブロックに分けて明示的に持つ形である。
// 終点の順の走査の写像は、しきい値 x からその範囲の区間を終点の順に見て l >= x なら取って x = r に進む走査が (取る数, 最後の x) を返す写像で、範囲を分けると写像の合成でつながる。
// 区間を (r, 取っ手) の順に並べ、長さ B から 2B ほどのブロックに分ける (B = max(16, floor(0.35 sqrt(n)) + 1))。
// 更新で変わったブロックは写像を作らずに区間を直接なめて評価する (scan)。
// ブロックは l の最大値と、直近の scan の結果 (入力 x、出力、取った区間の位置のビット列) を持ち、挿入や削除のときに scan の結果を差分で直す。
// 区間の数が 128 を超えるブロックは、この記録を持たずに普通になめる。
// 取った区間をなめる続きは、x がブロックの l の最大値を超えたらそこで止める。
// 古い記録も同じ区間を取ったときは、しきい値がそろうので残りは古いビット列を写す。
// 各ブロックの写像は x の区間ごとの (取る数, 最後の x) の列で、区間の数が s のブロックでは高々 s + 1 個である。
// 終点のいちばん遅い区間から順に、境界 l で前の区間を押しのけながら重ねると写像は O(s) で作れる。
// 写像は後ろへ伝える評価がブロックに届いたときに作り、写像を作らずになめる回数が 8 回を超えたときに作る。
// 全体の答えは、前のブロックの最後の x を次のブロックに渡しながらブロックを順に評価して求める。
// 更新のときは、変わったブロックから後ろへ評価を進め、出力 (最後の x) が前の評価と等しくなったブロックで止める。
// それより後ろのブロックは入力も写像も変わらないので、前の評価のままになる。
// 出力が入力と同じになる (0, x) のブロックは、印を立ててブロックの値を書き換えずにまとめて扱う (遅延の印)。
// 伝播の残りがすべて印の立ったブロックで、入力がそれらの l の最大値を超えるなら、残りをまとめて印の立ったブロックにする。
// 写像の評価は、しきい値 x がブロックの l の最大値を超えるなら (0, x)、いちばん小さい境界以下なら写像のいちばん小さい区間の値をそのまま返す。
// 写像は直近の 1 つの入力の評価結果も覚えておく。
// ブロックや同じブロックの中の位置の二分探索は、両端に当たるなら鍵の比較だけで返す。
// 論文の永続な木と版の仕組みは使わず、変わったブロックを素直に作り直す簡略化をしている。詳細は md を参照。
// - 容量 n はコンストラクタで渡す。0 <= n。生きた区間の数は常に 0 <= size() <= n で、n を超える挿入は assert で止まる。
// - insert(l, r) は l < r (assert) の区間を入れ、取っ手 (0 <= h < n) を返す。取っ手は消すと再利用されることがある。
// - erase(h) は生きた取っ手 h の区間を消す (0 <= h < n で生きていることを assert で確かめる)。
// - answer() は O(1) で、互いに重ならない区間の最大個数を返す。空なら 0。
class DynamicIntervalScheduling {
public:
 explicit DynamicIntervalScheduling(int n): cap_(n), size_(0), high_(0), ans_(0) {
  assert(n >= 0);
  base_= std::max(16, int(std::sqrt(double(n)) * 0.35) + 1);
  limit_= 2 * base_;
  slot_l_.reset(new long long[n]), slot_r_.reset(new long long[n]), alive_.assign(n, 0);
  const int kcap= n / (base_ >> 1) + 2;
  blocks_.reserve(kcap), trace_.reserve(kcap), last_.reserve(kcap);
 }
 // 取っ手の表は初期化せずに確保するので、コピーは渡したことのある取っ手 (high_ 個) の分だけを写す。
 DynamicIntervalScheduling(const DynamicIntervalScheduling& o)
  : cap_(o.cap_), size_(o.size_), high_(o.high_), ans_(o.ans_), base_(o.base_), limit_(o.limit_),
    slot_l_(new long long[o.cap_]), slot_r_(new long long[o.cap_]), alive_(o.alive_), free_(o.free_),
    blocks_(o.blocks_), trace_(o.trace_), last_(o.last_), lazy_(o.lazy_), lazy_cnt_(o.lazy_cnt_), tx_(o.tx_), tmax_(o.tmax_) {
  std::copy_n(o.slot_l_.get(), high_, slot_l_.get()), std::copy_n(o.slot_r_.get(), high_, slot_r_.get());
 }
 DynamicIntervalScheduling(DynamicIntervalScheduling&&) = default;
 DynamicIntervalScheduling& operator=(const DynamicIntervalScheduling& o) {
  if(this != &o) {
   cap_= o.cap_, size_= o.size_, high_= o.high_, ans_= o.ans_, base_= o.base_, limit_= o.limit_;
   slot_l_.reset(new long long[cap_]), slot_r_.reset(new long long[cap_]);
   std::copy_n(o.slot_l_.get(), high_, slot_l_.get()), std::copy_n(o.slot_r_.get(), high_, slot_r_.get());
   alive_= o.alive_, free_= o.free_, blocks_= o.blocks_, trace_= o.trace_, last_= o.last_, lazy_= o.lazy_;
   lazy_cnt_= o.lazy_cnt_, tx_= o.tx_, tmax_= o.tmax_;
  }
  return *this;
 }
 DynamicIntervalScheduling& operator=(DynamicIntervalScheduling&&) = default;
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
   trace_.emplace_back();
   blocks_.back().items.reserve(limit_ + 1);
   blocks_.back().items.push_back(it);
   blocks_.back().max_l_= l;
   last_.push_back({r, h});
   refresh_from(0);
  } else {
   int bi= first_block_at_or_after(r, h);
   if(bi == (int)blocks_.size()) --bi;
   expose(bi);
   std::vector<Item>& v= blocks_[bi].items;
   const int pos= lower_bound_item(v, r, h);
   v.insert(v.begin() + pos, it);
   blocks_[bi].mapped= false;
   blocks_[bi].max_l_= std::max(blocks_[bi].max_l_, l);
   trace_insert(bi, pos, l, r);
   set_last(bi);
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
  expose(bi);
  {
   std::vector<Item>& v= blocks_[bi].items;
   const int pos= lower_bound_item(v, r, h);
   assert(pos < (int)v.size() && v[pos].r == r && v[pos].h == h && v[pos].l == l);
   v.erase(v.begin() + pos);
   trace_erase(bi, pos);
  }
  if(blocks_[bi].items.empty()) {
   ans_-= blocks_[bi].out_c;
   blocks_.erase(blocks_.begin() + bi);
   bits_erase(bi);
   trace_.erase(trace_.begin() + bi);
   last_.erase(last_.begin() + bi);
   if(bi < (int)blocks_.size()) refresh_from(bi);
  } else {
   blocks_[bi].mapped= false;
   if(l == blocks_[bi].max_l_) {
    long long mx= LLONG_MIN;
    for(const Item& e : blocks_[bi].items) mx= std::max(mx, e.l);
    blocks_[bi].max_l_= mx;
   }
   set_last(bi);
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
 struct Key {
  long long r;
  int h;
 };
 // (r, h) の順を保つ 128 bit の鍵。r は符号ビットを反転して符号なしで比べ、下位 64 bit に h を置く。
 [[gnu::always_inline]] static unsigned __int128 key128(long long r, int h) {
  return ((unsigned __int128)((unsigned long long)r ^ (1ULL << 63)) << 64) | (unsigned long long)(unsigned)h;
 }
 struct Run {
  long long hi;   // 写像の区間の右端 (しきい値)
  long long fin;  // 最後の x
  int cnt;        // 取る数
 };
 // 最後に scan したときの入力 x・出力と、取った区間の位置のビット列。更新のときに差分で直す。
 // 位置は TRACE_BITS 個までのブロックでだけ持つ。超えたら trace を持たない (普通になめる)。
 using Bits= unsigned __int128;
 static constexpr int TRACE_BITS= 128;
 struct Trace {
  Bits bits= 0;  // 位置 k の区間を取っていれば bit k
  long long x= 0, f= 0;
  int c= 0;      // 取った区間の数
  bool ok= false;
  bool off= false;  // TRACE_BITS 個を超えたので、以後は trace を持たない
 };
 [[gnu::always_inline]] static int pc128(Bits b) {
  return __builtin_popcountll((unsigned long long)b) + __builtin_popcountll((unsigned long long)(b >> 64));
 }
 // いちばん上の立ったビットの位置 (b != 0)。
 [[gnu::always_inline]] static int hi128(Bits b) {
  const unsigned long long h= (unsigned long long)(b >> 64);
  return h ? 64 + 63 - __builtin_clzll(h) : 63 - __builtin_clzll((unsigned long long)b);
 }
 // 位置 pos より下のビットのマスク。pos <= TRACE_BITS。
 [[gnu::always_inline]] static Bits below_mask(int pos) { return pos == 0 ? (Bits)0 : pos >= TRACE_BITS ? ~(Bits)0 : (((Bits)1 << pos) - 1); }
 // 位置 pos 以上のビットのマスク。
 [[gnu::always_inline]] static Bits above_mask(int pos) { return pos >= TRACE_BITS ? (Bits)0 : ~(((Bits)1 << pos) - 1); }
 struct alignas(128) Block {
  // 伝播のループで毎回読む値と、評価の速い道で使う値を前半 64 バイトに詰める。
  long long out_f= LLONG_MIN;  // 最後に評価したときの最後の x
  int out_c= 0;               // 最後に評価したときの取る数
  int low_cnt_= 0;            // 写像のいちばん小さい区間の取る数 (mapped のとき)
  long long max_l_= LLONG_MIN;  // ブロックの l の最大値 (写像のいちばん大きい境界)
  long long hi_min_= 0;         // 写像のいちばん小さい境界 (mapped のとき)
  long long low_fin_= 0;        // 写像のいちばん小さい区間の最後の x (mapped のとき)
  long long c0x_= 0, c0f_= 0;   // 直近の評価 (同じ入力 x が再び来たときに使う)
  int c0c_= 0;
  bool valid= false;          // out_f が、後ろのブロックの評価とつながっているか
  bool mapped= false;         // runs が items の写像として作ってあるか
  bool cached_= false;        // c0x_, c0f_, c0c_ が有効か
  unsigned char evals_= 0;    // 写像を作らずに scan で評価した回数
  int n_= 0;
  std::vector<Run> runs;    // 写像の区間。hi が降順 (添字 0 がいちばん大きい)。n_ 個が有効
  std::vector<Item> items;  // (r, h) の昇順
  // 写像を作る。区間を後ろから見て、x <= l の範囲を (cnt + 1, fin) で押しのける。
  // 終点の列は後ろから見て単調に下がるので、写像の境界の位置を指す lo は前に進める回数が全体で高々 2s になる。
  void build() {
   evals_= 0;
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
   max_l_= st[0].hi, hi_min_= st[top - 1].hi;
   low_fin_= st[top - 1].fin, low_cnt_= st[top - 1].cnt;
   mapped= true;
   cached_= 0;
  }
  // 写像を作らずに、区間を終点の順になめて (取る数, 最後の x) を求める。
  [[gnu::always_inline]] void scan(long long x, int& c, long long& f) const {
   if(x > max_l_) {
    c= 0, f= x;
    return;
   }
   int cnt_= 0;
   const Item* p= items.data();
   const int s= (int)items.size();
   for(int k= 0; k < s; ++k)
    if(p[k].l >= x) ++cnt_, x= p[k].r;
   c= cnt_, f= x;
  }
  // 間に取った区間の位置をビット列で残しながら scan する。区間の数が TRACE_BITS を超えたら ok を外す。
  void scan_traced(long long x, Trace& tr) const {
   int cnt= 0;
   long long xx= x;
   if(x > max_l_) {
    tr.x= x, tr.f= x, tr.c= 0, tr.bits= 0, tr.ok= true, tr.off= false;
    return;
   }
   const Item* p= items.data();
   const int s= (int)items.size();
   const bool ok= s <= TRACE_BITS;
   Bits nb= 0;
   for(int k= 0; k < s; ++k)
    if(p[k].l >= xx) {
     if(k < TRACE_BITS) nb|= (Bits)1 << k;
     ++cnt, xx= p[k].r;
    }
   tr.x= x, tr.f= xx, tr.c= cnt, tr.bits= nb, tr.ok= ok, tr.off= !ok;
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
   // すべての境界の外なら、二分探索もキャッシュも要らない。
   if(x > max_l_) {
    c= 0, f= x;
    return;
   }
   if(x <= hi_min_) {
    c= low_cnt_, f= low_fin_;
    return;
   }
   if(c0x_ == x && cached_) {
    c= c0c_, f= c0f_;
    return;
   }
   const int lo= count_ge(x);
   const Run& z= runs[lo - 1];
   c= z.cnt, f= z.fin;
   c0x_= x, c0f_= f, c0c_= c, cached_= 1;
  }
 };
 int cap_, size_, high_, ans_, base_, limit_;
 std::unique_ptr<long long[]> slot_l_, slot_r_;
 std::vector<char> alive_;
 std::vector<int> free_;
 std::vector<Block> blocks_;
 std::vector<Trace> trace_;  // blocks_ と同じ長さ
 std::vector<Key> last_;  // 各ブロックの最後の区間の (r, h)。二分探索を詰めて読むために写す
 // 遅延した恒等写像のブロックの印 (1 ビットずつ)。印の立ったブロックは、評価の出力が入力と同じ (0, tx_)
 // で、out_c=0、valid=true として扱い、ブロックの値は古いままでよい。tmax_ はその max_l_ の最大 (上界でもよい)。
 std::vector<unsigned long long> lazy_;
 int lazy_cnt_= 0;
 long long tx_= 0, tmax_= LLONG_MIN;
 // (r, h) が token 以上の最初のブロック。無ければ blocks_.size()。両端に当たるなら二分探索せずに返す。
 [[gnu::always_inline]] int first_block_at_or_after(long long r, int h) const {
  const int n= (int)last_.size();
  const Key* p= last_.data();
  if(n > 0) {
   const unsigned __int128 t= key128(r, h);
   if(key128(p[n - 1].r, p[n - 1].h) < t) return n;
   if(!(key128(p[0].r, p[0].h) < t)) return 0;
  }
  int lo= 0, hi= n;
  while(lo < hi) {
   const int mid= (lo + hi) >> 1;
   if(p[mid].r < r || (p[mid].r == r && p[mid].h < h)) lo= mid + 1;
   else hi= mid;
  }
  return lo;
 }
 [[gnu::always_inline]] void set_last(int i) {
  const Item& b= blocks_[i].items.back();
  last_[i]= {b.r, b.h};
 }
 // (r, h) が token 以上の最初の位置。両端に当たるなら二分探索せずに返す。
 [[gnu::always_inline]] static int lower_bound_item(const std::vector<Item>& v, long long r, int h) {
  int lo= 0, len= (int)v.size();
  const Item* p= v.data();
  if(len > 0) {
   const unsigned __int128 t= key128(r, h);
   if(key128(p[len - 1].r, p[len - 1].h) < t) return len;
   if(!(key128(p[0].r, p[0].h) < t)) return 0;
  }
  while(len > 0) {
   const int half= len >> 1, mid= lo + half;
   if(p[mid].r < r || (p[mid].r == r && p[mid].h < h)) lo= mid + 1, len-= half + 1;
   else len= half;
  }
  return lo;
 }
 // 区間を pos に挿入したあとに、trace の結果を差分で直す。TRACE_BITS 個を超えたら ok を外す。
 [[gnu::always_inline]] void trace_insert(int bi, int pos, long long l, long long r) {
  Trace& tr= trace_[bi];
  if(!tr.ok) return;
  const std::vector<Item>& v= blocks_[bi].items;
  if((int)v.size() > TRACE_BITS) {
   tr.ok= false, tr.off= true;
   return;
  }
  const Bits bits= tr.bits;
  const Bits mask= below_mask(pos);
  const Bits low= bits & mask;
  const int j= pc128(low);
  const long long x_before= j == 0 ? tr.x : v[hi128(low)].r;
  const Bits shifted= (bits << 1) & ~(mask << 1);  // 古い取った位置を 1 つ後ろへずらしたもの
  if(l < x_before) {
   tr.bits= low | shifted;
   return;
  }
  // 取るなら、pos より後ろは新しいしきい値で取り直す。
  // 古いなめ直しも同じ位置を取ったら、しきい値がそろうので残りは古いビット列を写す。
  Bits nb= low | ((Bits)1 << pos);
  int cnt= j + 1;
  long long x= r;
  const Item* p= v.data();
  const int s= (int)v.size();
  const long long maxl= blocks_[bi].max_l_;
  if(x <= maxl)
   for(int k= pos + 1; k < s; ++k)
    if(p[k].l >= x) {
     nb|= (Bits)1 << k, ++cnt, x= p[k].r;
     if(x > maxl) break;
     if((shifted >> k) & 1) {
      const Bits rest= shifted & above_mask(k + 1);
      nb|= rest, cnt+= pc128(rest), x= tr.f;
      break;
     }
    }
  tr.bits= nb, tr.c= cnt, tr.f= x;
 }
 // 区間を pos から消したあとに、trace の結果を差分で直す。
 [[gnu::always_inline]] void trace_erase(int bi, int pos) {
  Trace& tr= trace_[bi];
  if(!tr.ok) return;
  const std::vector<Item>& v= blocks_[bi].items;
  const Bits bits= tr.bits;
  const bool taken= (bits >> pos) & 1;
  const Bits mask= below_mask(pos);
  const Bits low= bits & mask;
  const Bits shifted= (bits >> 1) & ~mask;  // 古い取った位置 (pos より後ろ) を 1 つ前へずらしたもの
  if(!taken) {
   tr.bits= low | shifted;
   return;
  }
  const int j= pc128(low);
  const long long x_before= j == 0 ? tr.x : v[hi128(low)].r;
  int cnt= j;
  long long x= x_before;
  const Item* p= v.data();
  const int s= (int)v.size();
  Bits nb= low;
  const long long maxl= blocks_[bi].max_l_;
  if(x <= maxl)
   for(int k= pos; k < s; ++k)
    if(p[k].l >= x) {
     nb|= (Bits)1 << k, ++cnt, x= p[k].r;
     if(x > maxl) break;
     if((shifted >> k) & 1) {
      const Bits rest= shifted & above_mask(k + 1);
      nb|= rest, cnt+= pc128(rest), x= tr.f;
      break;
     }
    }
  tr.bits= nb, tr.c= cnt, tr.f= x;
 }
 void split_block(int bi) {
  const int mid= (int)blocks_[bi].items.size() >> 1;
  Block nb;
  nb.items.reserve(limit_ + 1);
  nb.items.assign(blocks_[bi].items.begin() + mid, blocks_[bi].items.end());
  blocks_[bi].items.resize(mid);
  blocks_[bi].mapped= false;
  blocks_[bi].valid= false;
  {
   long long ma= LLONG_MIN, mb= LLONG_MIN;
   for(const Item& e : blocks_[bi].items) ma= std::max(ma, e.l);
   for(const Item& e : nb.items) mb= std::max(mb, e.l);
   blocks_[bi].max_l_= ma;
   nb.max_l_= mb;
  }
  blocks_.insert(blocks_.begin() + bi + 1, std::move(nb));
  bits_insert(bi + 1);
  trace_.insert(trace_.begin() + bi + 1, Trace{});
  trace_[bi].ok= false, trace_[bi].off= false;
  const Item& lb= blocks_[bi].items.back();
  const Item& rb= blocks_[bi + 1].items.back();
  last_[bi]= {lb.r, lb.h};
  last_.insert(last_.begin() + bi + 1, Key{rb.r, rb.h});
 }
 void merge_blocks(int a, int b) {
  assert(a + 1 == b && 0 <= a && b < (int)blocks_.size());
  expose(a);
  expose(b);
  // まとめたブロックの古い出力は、後ろのブロックの評価とつながっていない。
  ans_-= blocks_[b].out_c;
  blocks_[a].valid= false;
  std::vector<Item>& va= blocks_[a].items;
  va.insert(va.end(), blocks_[b].items.begin(), blocks_[b].items.end());
  blocks_[a].max_l_= std::max(blocks_[a].max_l_, blocks_[b].max_l_);
  blocks_.erase(blocks_.begin() + b);
  bits_erase(b);
  trace_.erase(trace_.begin() + b);
  trace_[a].ok= false, trace_[a].off= false;
  last_.erase(last_.begin() + b);
  set_last(a);
  blocks_[a].mapped= false;
  if((int)blocks_[a].items.size() > limit_) split_block(a);
 }
 // 遅延の印が立ったブロックのビット列の操作。
 [[gnu::always_inline]] bool is_lazy(int i) const { return (lazy_[i >> 6] >> (i & 63)) & 1ULL; }
 [[gnu::always_inline]] void clear_lazy(int i) {
  lazy_[i >> 6]&= ~(1ULL << (i & 63));
  if(--lazy_cnt_ == 0) tmax_= LLONG_MIN;
 }
 void set_lazy_range(int l, int r) {
  if(l >= r) return;
  const int nw= ((int)blocks_.size() + 63) >> 6;
  if((int)lazy_.size() < nw) lazy_.resize(nw, 0);
  lazy_cnt_+= r - l;
  const int w0= l >> 6, w1= (r - 1) >> 6;
  const unsigned long long b0= ~0ULL << (l & 63), b1= ~0ULL >> (63 - ((r - 1) & 63));
  if(w0 == w1) {
   lazy_[w0]|= b0 & b1;
   return;
  }
  lazy_[w0]|= b0;
  for(int w= w0 + 1; w < w1; ++w) lazy_[w]= ~0ULL;
  lazy_[w1]|= b1;
 }
 bool all_lazy_from(int l, int r) const {
  const int w0= l >> 6, w1= (r - 1) >> 6;
  const unsigned long long b0= ~0ULL << (l & 63), b1= ~0ULL >> (63 - ((r - 1) & 63));
  if(w0 == w1) {
   const unsigned long long m= b0 & b1;
   return (lazy_[w0] & m) == m;
  }
  if((lazy_[w0] & b0) != b0) return false;
  for(int w= w0 + 1; w < w1; ++w)
   if(lazy_[w] != ~0ULL) return false;
  return (lazy_[w1] & b1) == b1;
 }
 // ブロックを 1 つ入れたあとに、pos 以降のビットを 1 つずらす。
 void bits_insert(int pos) {
  if(lazy_.empty()) return;
  const int nw= ((int)blocks_.size() + 63) >> 6;
  lazy_.resize(nw, 0);
  const int w= pos >> 6, b= pos & 63;
  const unsigned long long lowm= (1ULL << b) - 1;
  const unsigned long long high= lazy_[w] & ~lowm;
  lazy_[w]= (lazy_[w] & lowm) | (high << 1);
  unsigned long long carry= high >> 63;
  for(int k= w + 1; k < nw; ++k) {
   const unsigned long long c= lazy_[k];
   lazy_[k]= (c << 1) | carry;
   carry= c >> 63;
  }
 }
 // blocks_ から位置 pos のブロックを消したあとに、ビットを 1 つずらす。
 void bits_erase(int pos) {
  if(lazy_.empty()) return;
  const int nw= (int)lazy_.size();
  const int w= pos >> 6, b= pos & 63;
  const unsigned long long lowm= (1ULL << b) - 1;
  unsigned long long next0= w + 1 < nw ? (lazy_[w + 1] & 1ULL) : 0;
  lazy_[w]= (lazy_[w] & lowm) | ((lazy_[w] >> 1) & ~lowm) | (next0 << 63);
  for(int k= w + 1; k < nw; ++k) {
   next0= k + 1 < nw ? (lazy_[k + 1] & 1ULL) : 0;
   lazy_[k]= (lazy_[k] >> 1) | (next0 << 63);
  }
  const int nw_new= ((int)blocks_.size() + 63) >> 6;
  if(nw_new < nw) lazy_.resize(nw_new);
 }
 // ブロック p を書き換える前に呼ぶ。p が遅延のブロックなら、古い値をブロックに書き戻して印を外す。
 void expose(int p) {
  if(lazy_cnt_ == 0 || !is_lazy(p)) return;
  Block& b= blocks_[p];
  b.out_c= 0, b.out_f= tx_, b.valid= true;
  clear_lazy(p);
 }
 // ブロック bi の評価をやり直し、後ろへ伝える。
 // 出力 (最後の x) が前と同じなら、それより後ろのブロックは入力も写像も変わらないので止める。
 void refresh_from(int bi) {
  Block* const p= blocks_.data();
  const int K= (int)blocks_.size();
  int delta= 0;
  if(lazy_cnt_ == 0) {
   // 遅延の印が立ったブロックが無いときは、前から順に評価して伝える。
   long long x= bi == 0 ? LLONG_MIN : p[bi - 1].out_f;
   for(int i= bi;;) {
    Block& b= p[i];
    int c;
    long long f;
    if(!b.mapped) {
     Trace& tr= trace_[i];
     if(tr.ok && tr.x == x) c= tr.c, f= tr.f;
     else if(i == bi || b.evals_ < 8) {
      if(i != bi) ++b.evals_;
      if(tr.off) b.scan(x, c, f);
      else b.scan_traced(x, tr), c= tr.c, f= tr.f;
     } else b.build(), b.eval(x, c, f);
    } else b.eval(x, c, f);
    delta+= c - b.out_c;
    const bool stop= b.valid && f == b.out_f;
    b.out_c= c, b.out_f= f, b.valid= true;
    if(stop || ++i == K) break;
    x= f;
   }
   ans_+= delta;
   // 末尾に残った恒等写像のブロックの列に、遅延の印を立てる。
   int t= K;
   long long mx= LLONG_MIN;
   while(t > 0) {
    const Block& b= p[t - 1];
    const long long inx= t == 1 ? LLONG_MIN : p[t - 2].out_f;
    if(b.out_c != 0 || b.out_f != inx) break;
    mx= std::max(mx, b.max_l_);
    --t;
   }
   if(t < K) set_lazy_range(t, K), tx_= p[K - 1].out_f, tmax_= mx;
   return;
  }
  // 遅延の印が立ったブロックは、古い値を (0, tx_, valid) として伝える。
  long long x= bi == 0 ? LLONG_MIN : (is_lazy(bi - 1) ? tx_ : p[bi - 1].out_f);
  int run_start= bi;
  long long run_x= x, run_max= LLONG_MIN;
  int i= bi;
  for(;;) {
   Block& b= p[i];
   int c;
   long long f;
   if(!b.mapped) {
    Trace& tr= trace_[i];
    if(tr.ok && tr.x == x) c= tr.c, f= tr.f;
    else if(i == bi || b.evals_ < 8) {
     if(i != bi) ++b.evals_;
     if(tr.off) b.scan(x, c, f);
     else b.scan_traced(x, tr), c= tr.c, f= tr.f;
    } else b.build(), b.eval(x, c, f);
   } else b.eval(x, c, f);
   const bool inold= is_lazy(i);
   const int oc= inold ? 0 : b.out_c;
   const bool ov= inold ? true : b.valid;
   const long long of= inold ? tx_ : b.out_f;
   if(inold) clear_lazy(i);
   delta+= c - oc;
   const bool stop= ov && f == of;
   b.out_c= c, b.out_f= f, b.valid= true;
   if(f == x) run_max= std::max(run_max, b.max_l_);
   else run_start= i + 1, run_x= f, run_max= LLONG_MIN;
   if(stop) {
    if(run_start <= i && (lazy_cnt_ == 0 || tx_ == f)) {
     tmax_= lazy_cnt_ == 0 ? run_max : std::max(tmax_, run_max);
     set_lazy_range(run_start, i + 1), tx_= f;
    }
    ans_+= delta;
    return;
   }
   if(++i == K) break;
   // 残りの [i, K) がすべて遅延の印のブロックで、入力 f がどの max_l_ も超えるなら、
   // まとめて遅延の印を立てる。
   if(f > tmax_ && all_lazy_from(i, K)) {
    const int other= lazy_cnt_ - (K - i);
    if(other == 0 || tx_ == f) {
     tmax_= std::max(tmax_, run_max);
     set_lazy_range(run_start, i), tx_= f;
     ans_+= delta;
     return;
    }
   }
   x= f;
  }
  // K まで届いた。処理したブロックの印は外れているので、残っている印は bi より前にある。
  if(run_start < K && (lazy_cnt_ == 0 || tx_ == run_x)) {
   tmax_= lazy_cnt_ == 0 ? run_max : std::max(tmax_, run_max);
   set_lazy_range(run_start, K), tx_= run_x;
  }
  ans_+= delta;
 }
};
