#pragma once
#include <cassert>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <vector>
// 文字列の列 ss をすべて部分列として含む最短の文字列 (最短共通超系列、SCS) の長さを返す。
// 空の文字列は無視し、ss が空 (か空の文字列だけ) なら 0 を返す。文字は char の列として扱い、種類の数に上限は置かない。
// 前処理として、同じ文字列の重複と、ほかの文字列の部分列になっている文字列を落とす (どれも答えを変えない)。
// 残った k 本の文字列について、状態を (p_0, ..., p_{k-1}) (0 <= p_i <= |s_i|、s_i の先頭 p_i 文字を覆った) とし、
// 添字 idx = Σ p_i * stride_i (stride_0 = 1、stride_i = ∏_{j<i} (|s_j| + 1)) で 1 次元の配列に詰める。
// 次の 1 文字は、終わっていない文字列 i の次に必要な文字 s_i[p_i] のどれかでよい (それ以外の文字はどの p_i も進めないので
// 最短の解には現れない)。文字 c を足すと、次に必要な文字が c の文字列がすべて 1 文字進む。
// dp[idx] を「残りを覆うのに要る最短の長さ」として、idx の大きいほうから埋める。idx を 1 減らすたびに桁を
// 繰り下がりのある数え方で戻し、文字 c ごとの「c を足したときに進む添字の差」を配列 delta[c] で保つので、
// 状態ごとの手数は重複を除いた文字ごとの遷移 (高々 k 通り) を見る分だけになる。
// 文字の種類が少なく本数が多い入力 (前処理のあとの k と sigma で決める。条件は下の関数の中) では、到達した状態だけを
// たどる上から memo の形に切り替える。memo は未初期化の int の配列で、計算済みの印は状態ごとに 1 bit の seen に持つ。
// 時間は O(k^2 ∏(|s_i| + 1)) ほど (前処理の部分列の判定を除く)、作業領域は O(∏(|s_i| + 1)) で、
// dp は 1 状態 4 byte の int。空でない文字列は 24 本以下、状態の数 ∏(|s_i| + 1) は 2^24 以下を assert で要求する
// (dp が最大で 64 MB)。
// 本数が 2 本のときは、LCS の長さを L として |s_0| + |s_1| - L に等しい。
namespace scs_internal {
inline constexpr std::size_t state_limit= std::size_t(1) << 24;
inline constexpr int max_strings= 24;  // 空でない文字列の本数の上限 (状態の数の上限 2^24 からも 2^k <= 2^24 で 24 本以下)
// 上から memo の再帰を使うときの sum_len の上限。再帰の深さは高々 sum_len で、1 段の枠は数百 byte 以下なので、
// 4096 段でも既定の 8 MB のスタックに収まる。これより長い入力は下から埋める形にする。
inline constexpr long long memo_sum_limit= 4096;
struct StrView {
 const char* p;
 int len;
};
// a が b の部分列か。
inline bool is_subsequence(const char* a, int la, const char* b, int lb) {
 int j= 0;
 for(int i= 0; i < la; ++i) {
  while(j < lb && b[j] != a[i]) ++j;
  if(j == lb) return false;
  ++j;
 }
 return true;
}
// 下から埋める DP 本体。K が 1 以上なら本数をコンパイル時の定数にしてループを展開させる。
// K が 0 なら本数は k_rt (9 本以上のときだけ使う)。
template <int K> int solve_dp(const StrView* ss, int k_rt, std::size_t states) {
 const int k= K > 0 ? K : k_rt;
 constexpr int cap= K > 0 ? K : max_strings;
 const char* sp[cap];
 int len[cap];
 std::size_t stride[cap];
 std::size_t st= 1;
 for(int i= 0; i < k; ++i) {
  sp[i]= ss[i].p, len[i]= ss[i].len, stride[i]= st;
  st*= std::size_t(len[i]) + 1;
 }
 std::vector<int> dp(states, 0);
 int p[cap], curc[cap];
 for(int i= 0; i < k; ++i) p[i]= len[i], curc[i]= -1;
 std::size_t delta[256]= {};
 for(std::size_t idx= states - 1; idx-- > 0;) {
  // 桁を 1 つ戻す。戻した桁 t の次に必要な文字を curc[t] に、文字ごとの進む添字の差を delta に反映する。
  int t= 0;
  while(true) {
   if(p[t] > 0) {
    if(p[t] < len[t]) delta[(unsigned char)sp[t][p[t]]]-= stride[t];
    --p[t];
    delta[(unsigned char)sp[t][p[t]]]+= stride[t];
    curc[t]= (unsigned char)sp[t][p[t]];
    break;
   } else {
    delta[(unsigned char)sp[t][0]]-= stride[t];
    p[t]= len[t];
    curc[t]= -1;
    ++t;
   }
  }
  int best= INT_MAX;
  for(int i= 0; i < k; ++i) {
   const int c= curc[i];
   if(c < 0) continue;
   bool dup= false;
   for(int j= 0; j < i; ++j)
    if(curc[j] == c) {
     dup= true;
     break;
    }
   if(dup) continue;
   const int x= dp[idx + delta[c]];
   if(x < best) best= x;
  }
  dp[idx]= best + 1;
 }
 return dp[0];
}
// 上から memo の DP 本体。状態から再帰で遷移先を読み、到達した状態だけを計算する。
// K が 1 以上なら本数をコンパイル時の定数にしてループを展開させる。K が 0 なら本数は実行時。
// memo は未初期化で確保し、計算済みかどうかは seen の bit で持つ (状態の数 × 4 byte のゼロ埋めをしない)。
// 遷移は添字を増やす向きにしか進まないので、計算中の状態 (再帰の途中の状態) へ別の遷移から戻ることはない。
// そのため seen の bit は計算が終わった状態にだけ立てればよく、bit が立っていれば memo は計算済みの値を持つ。
template <int K> struct solve_memo_body {
 static constexpr int cap= K > 0 ? K : max_strings;
 const char* sp[cap];
 int len[cap];
 std::size_t stride[cap];
 int p[cap];
 char curc[cap];
 std::unique_ptr<int[]> memo;
 std::vector<std::uint64_t> seen_words;
 const std::uint64_t* seen;
 int k;
 bool done(std::size_t idx) const { return (seen[idx >> 6] >> (idx & 63)) & 1; }
 int dfs(std::size_t idx) {
  if(done(idx)) return memo[idx];
  const int kk= K > 0 ? K : k;
  int best= INT_MAX;
  for(int i= 0; i < kk; ++i) {
   if(p[i] == len[i]) continue;
   const char ch= curc[i];
   bool dup= false;
   for(int j= 0; j < i; ++j)
    if(p[j] < len[j] && curc[j] == ch) {
     dup= true;
     break;
    }
   if(dup) continue;
   unsigned saved= 0;
   std::size_t nxt= idx;
   for(int j= 0; j < kk; ++j)
    if(p[j] < len[j] && curc[j] == ch) {
     saved|= 1u << j;
     ++p[j];
     if(p[j] < len[j]) curc[j]= sp[j][p[j]];
     nxt+= stride[j];
    }
   const int v= 1 + dfs(nxt);
   if(v < best) best= v;
   for(int j= 0; j < kk; ++j)
    if(saved >> j & 1) {
     --p[j];
     curc[j]= sp[j][p[j]];
    }
  }
  memo[idx]= best;
  seen_words[idx >> 6]|= std::uint64_t(1) << (idx & 63);
  return best;
 }
 int run(const StrView* ss, int k_rt, std::size_t states) {
  const int kk= K > 0 ? K : k_rt;
  k= kk;
  std::size_t st= 1;
  for(int i= 0; i < kk; ++i) {
   sp[i]= ss[i].p, len[i]= ss[i].len, stride[i]= st;
   st*= std::size_t(len[i]) + 1;
   p[i]= 0;
   curc[i]= sp[i][0];
  }
  memo.reset(new int[states]);
  seen_words.assign((states + 63) >> 6, 0);
  seen= seen_words.data();
  const std::size_t goal= states - 1;
  memo[goal]= 0;
  seen_words[goal >> 6]|= std::uint64_t(1) << (goal & 63);
  return dfs(0);
 }
};
template <int K> int solve_memo(const StrView* ss, int k_rt, std::size_t states) {
 solve_memo_body<K> t;
 return t.run(ss, k_rt, states);
}
}  // namespace scs_internal
template <class Strings> int shortest_common_supersequence(const Strings& ss) {
 using namespace scs_internal;
 std::vector<StrView> v;
 for(const auto& s: ss) {
  const std::size_t len= s.size();
  assert(len <= std::size_t(INT_MAX));
  if(len == 0) continue;
  v.push_back({s.data(), int(len)});
 }
 assert(v.size() <= max_strings);
 // 同じ文字列の重複を落とす。
 std::vector<StrView> uniq;
 uniq.reserve(v.size());
 for(std::size_t i= 0; i < v.size(); ++i) {
  bool dup= false;
  for(std::size_t j= 0; j < i && !dup; ++j)
   dup= v[j].len == v[i].len && std::memcmp(v[j].p, v[i].p, std::size_t(v[i].len)) == 0;
  if(!dup) uniq.push_back(v[i]);
 }
 // ほかの文字列の部分列になっている文字列を落とす。重複は落としてあるので、互いに部分列な 2 本は無い。
 const int m= int(uniq.size());
 std::vector<char> dropped(m, 0);
 for(int i= 0; i < m; ++i)
  for(int j= 0; j < m; ++j)
   if(i != j && is_subsequence(uniq[i].p, uniq[i].len, uniq[j].p, uniq[j].len)) {
    dropped[i]= 1;
    break;
   }
 StrView kept[max_strings];
 int k= 0;
 long long sum_len= 0;
 std::size_t states= 1;
 for(int i= 0; i < m; ++i) {
  if(dropped[i]) continue;
  assert(k < max_strings);
  kept[k]= uniq[i];
  assert(states <= state_limit / (std::size_t(uniq[i].len) + 1));
  states*= std::size_t(uniq[i].len) + 1;
  sum_len+= uniq[i].len;
  ++k;
 }
 if(k == 0) return 0;
 if(k == 1) return kept[0].len;
 assert(states <= state_limit);
 assert(sum_len <= INT_MAX);
 // 上から memo に切り替える条件 (前処理のあとの本数 k と文字の種類の数 sigma で決める)。
 // 文字の種類が少なく本数が多いほど、到達する状態の割合が下がる。手元の乱択で測ると、
 // sigma <= 2 では k >= 4 で 1.2 倍以上速く、k = 2, 3 は到達する状態が 2 割から 3 割で遅い。
 // sigma == 3 は k >= 6 で 1.4 倍以上速く、k = 5 は到達する状態が 7 % から 13 % で負けることがある。
 // sigma == 4 は k >= 7 で 1.7 倍以上速く、k <= 6 では 6 割から 8 割の速さになる。
 // 再帰の深さは高々答え <= sum_len なので、sum_len が大きい入力 (状態の数の枠の中で本数が少なく長さが偏った入力) は
 // 下から埋める形のままにする (この上限は再帰の枠の大きさから決めた)。
 bool use_memo= false;
 if(k >= 4 && sum_len <= memo_sum_limit) {
  const int alpha_limit= k >= 7 ? 4 : (k >= 6 ? 3 : 2);
  bool present[256]= {};
  int sigma= 0;
  for(int i= 0; i < k && sigma <= alpha_limit; ++i) {
   const char* s= kept[i].p;
   for(int j= 0; j < kept[i].len && sigma <= alpha_limit; ++j) {
    const unsigned char c= (unsigned char)s[j];
    if(!present[c]) {
     present[c]= true;
     ++sigma;
    }
   }
  }
  use_memo= sigma <= alpha_limit;
 }
 if(use_memo)
  switch(k) {
   case 2: return solve_memo<2>(kept, k, states);
   case 3: return solve_memo<3>(kept, k, states);
   case 4: return solve_memo<4>(kept, k, states);
   case 5: return solve_memo<5>(kept, k, states);
   case 6: return solve_memo<6>(kept, k, states);
   case 7: return solve_memo<7>(kept, k, states);
   case 8: return solve_memo<8>(kept, k, states);
   default: return solve_memo<0>(kept, k, states);
  }
 switch(k) {
  case 2: return solve_dp<2>(kept, k, states);
  case 3: return solve_dp<3>(kept, k, states);
  case 4: return solve_dp<4>(kept, k, states);
  case 5: return solve_dp<5>(kept, k, states);
  case 6: return solve_dp<6>(kept, k, states);
  case 7: return solve_dp<7>(kept, k, states);
  case 8: return solve_dp<8>(kept, k, states);
  default: return solve_dp<0>(kept, k, states);
 }
}
