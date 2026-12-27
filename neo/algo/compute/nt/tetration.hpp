#pragma once
#include <array>
#include <bit>
#include <type_traits>
#include <utility>
#include "neo/algo/compute/nt/factorize.hpp"
#include "neo/base/core/algebra/ModIntExp.hpp"
#include "neo/base/core/algebra/ZMod.hpp"
#include "neo/base/core/nt/factors.hpp"
#include "neo/base/core/nt/gcd.hpp"
#include "neo/base/core/nt/is_prime.hpp"
// a ↑↑ b (a の b 回のテトレーション) を m で割った余り。0^0 = 1、b = 0 は 1、m = 1 は 0。
//   a ↑↑ 1 = a、a ↑↑ b = a^(a ↑↑ (b-1))
//
// 指数をそのまま作れないので、指数を L(m) で割った余りに落とす。L は、2^e では e <= 3 のとき φ(2^e)、
// e >= 4 のとき λ(2^e) = 2^(e-2)、奇数の素数べきでは φ(p^e) とし、素数べきごとの値を lcm で束ねたもの。
// L(m) は log2(m) 以上なので、a と m が互いに素でなくても、指数が L 以上なら a^E mod m は E mod L で決まる。
// 再帰の結果が 0 のときは、真の指数が L の正の倍数なので L を使う。
// 今の Library の mod_tetration と同じ算法。
//
// 実行時の λ は、m < 2^32 の因数分解を 65536 未満の素数の表で確保なしに試し割りする。テトレーションの
// 再帰では法が 2 のべきの段を何段も通るので、2 のべきは試し割りの前に ctz で抜き、残りの試し割りは
// 32 bit の割り算で行う。素数は先に is_prime で分ける。表は inline constexpr で定数評価のうちに組み、
// 実行のときは読むだけにする。定数評価のときは表を作らず、factorize_pairs の道を通す。
//
// 累乗は、m < 2^30 の段では法ごとに 1 回だけ求めた Barrett の前計算で還元し、64 bit の割り算を
// 掛け算に置き換える。m >= 2^30 では u128 の % で回す。
namespace tetration_internal {
using u64= unsigned long long;
using u128= unsigned __int128;
struct PrimeTable {
 static constexpr int LIM= 1 << 16, CAP= 7000;
 std::array<unsigned, CAP> p{};
 int n= 0;
};
// 表は inline constexpr で組む。関数の中の static にすると、gcc は毎プロセスの最初の呼び出しで組み立てるので、
// 1 ケース 1 プロセスの実行では、その時間 (176 us ほど) が計測区間に入る。
// 定数評価の上限 (gcc の -fconstexpr-ops-limit=2097152、clang の -fconstexpr-steps=524288) に収めるため、
// 奇数 2i + 1 の篩を 4096 個ずつの区間に分け、区間ごとに別の定数式として評価してから 1 本の表に詰める
// (1 回の評価で 32768 個を篩うと、gcc は演算の数が上限を超える)。
struct SmallPrimes {
 std::array<unsigned, 64> p{};
 int n= 0;
};
// 篩って消すのに使う 256 未満の素数 (256 より大きい素数の平方は 65536 以上で、表の範囲に入らない)。
inline constexpr SmallPrimes small_primes= [] {
 SmallPrimes r{};
 for(unsigned q= 3; q * q < unsigned(1 << 16); q+= 2) {
  bool pr= true;
  for(unsigned d= 3; d * d <= q; d+= 2) pr= pr && q % d != 0;
  if(pr) r.p[r.n++]= q;
 }
 return r;
}();
struct SievedChunk {
 std::array<unsigned, 1600> p{};
 int n= 0;
};
// 奇数 2i + 1 (i は [lo, hi)) のうち素数なものを c に詰める。合成数は 256 未満の素数の倍数として先に消す。
constexpr SievedChunk sieve_chunk(int lo, int hi) {
 SievedChunk c{};
 bool comp[4096]= {};
 for(int k= 0; k < small_primes.n; ++k) {
  const long long q= small_primes.p[k];
  long long j= q * q / 2;  // q の最初の奇数倍 q * q の位置
  if(j < lo) {             // 区間の外なら、区間の中で最初の q の奇数倍へ進める
   long long t= (2LL * lo + 1 + q - 1) / q;
   if((t & 1) == 0) ++t;
   j= (t * q - 1) / 2;
  }
  for(; j < hi; j+= q) comp[j - lo]= true;
 }
 for(int i= lo; i < hi; ++i)
  if(!comp[i - lo]) c.p[c.n++]= 2u * unsigned(i) + 1;
 return c;
}
inline constexpr SievedChunk CHUNK0= sieve_chunk(1, 4096), CHUNK1= sieve_chunk(4096, 8192);
inline constexpr SievedChunk CHUNK2= sieve_chunk(8192, 12288), CHUNK3= sieve_chunk(12288, 16384);
inline constexpr SievedChunk CHUNK4= sieve_chunk(16384, 20480), CHUNK5= sieve_chunk(20480, 24576);
inline constexpr SievedChunk CHUNK6= sieve_chunk(24576, 28672), CHUNK7= sieve_chunk(28672, 32768);
constexpr void append_primes(PrimeTable& r, const SievedChunk& c) {
 for(int i= 0; i < c.n; ++i) r.p[r.n++]= c.p[i];
}
inline constexpr PrimeTable build_prime_table() {
 PrimeTable r{};
 r.p[r.n++]= 2;
 append_primes(r, CHUNK0), append_primes(r, CHUNK1), append_primes(r, CHUNK2), append_primes(r, CHUNK3);
 append_primes(r, CHUNK4), append_primes(r, CHUNK5), append_primes(r, CHUNK6), append_primes(r, CHUNK7);
 return r;
}
inline constexpr PrimeTable primes_table= build_prime_table();
[[gnu::always_inline]] constexpr void merge(u64& l, u64 p, int e) {
 u64 t= p - 1;
 const int ex= e - (p == 2 && e > 3 ? 1 : 0);
 for(int i= 1; i < ex; ++i) t*= p;
 l= l / gcd(l, t) * t;
}
constexpr u64 lambda_like(u64 m) {
 u64 l= 1;
 if(m < (1ull << 32) && !std::is_constant_evaluated()) {
  if(unsigned c= std::countr_zero(m); c) {
   // 2^c の λ のような値は、c <= 3 なら 2^(c-1)、c >= 4 なら 2^(c-2)。l はこの時点で 1 なので、
   // merge の lcm を経ずに置く。テトレーションの再帰の法は 2 のべきの段を何段も通るので、
   // ここで抜いて、試し割りのループで 2 を c 回割るのを避ける。
   l<<= c - (c > 3 ? 2 : 1);
   m>>= c;
   if(m == 1) return l;
  }
  if(is_prime(m)) return merge(l, m, 1), l;  // 素数を 65536 まで割らずに済ませる
  const PrimeTable& P= primes_table;
  unsigned mm= (unsigned)m;
  for(int i= 1; i < P.n; ++i) {  // 2 は上で抜いたので 3 から
   const unsigned p= P.p[i];
   if(u64(p) * p > mm) break;
   if(mm % p == 0) {
    int e= 0;
    do mm/= p, ++e;
    while(mm % p == 0);
    merge(l, p, e);
   }
  }
  if(mm > 1) merge(l, mm, 1);  // 残りは素数
  return l;
 }
 for(auto [p, e]: factorize_pairs(m)) merge(l, p, e);
 return l;
}
// a^e mod m。m < 2^30 のときは Barrett の前計算 X = floor((2^64 - 1) / m) で還元し、割り算を掛け算に
// 置き換える。値は 2m 未満のまま持ち ((2m)^2 < 2^62 なので 64 bit に収まる)、最後に 1 回だけ m 未満に直す。
[[gnu::always_inline]] constexpr u64 pow_mod(u64 a, u64 e, u64 m) {
 u64 r= 1, x= a % m;
 if(m < (1ull << 30)) {
  const u64 X= ~0ull / m;
  auto red= [X, m](u64 n) { return n - u64((u128)n * X >> 64) * m; };
  for(; e; e>>= 1, x= red(x * x))
   if(e & 1) r= red(r * x);
  return r >= m ? r - m : r;
 }
 for(; e; e>>= 1, x= (u64)((u128)x * x % m))
  if(e & 1) r= (u64)((u128)r * x % m);
 return r;
}
}
constexpr unsigned long long mod_tetration(unsigned long long a, unsigned long long b, unsigned long long m) {
 using namespace tetration_internal;
 using tetration_internal::u64;  // 利用者が先に書いた同じ名前の別名と、あいまいにしない
 if(m == 1) return 0;
 if(a == 0) return (b ^ 1) & 1;
 if(b == 0) return 1;
 if(b == 1) return a % m;
 const u64 l= tetration_internal::lambda_like(m);
 u64 e= b == 2 ? a : mod_tetration(a, b - 1, l);
 if(!e) e= l;
 return tetration_internal::pow_mod(a, e, m);
}
// 値と指数を同時に持つ ModIntExp で書いたテトレーション。指数の側も要るときに使う。
// mod_tetration (法を実行時に受ける) と同じ値を返す。M < 2^30 (ZMod の法の範囲)。
// 累乗のたびに指数の側も (指数の側のさらに指数の側も) 累乗するので、値だけでよいときは
// 下の mod_tetration<M> のほうが速い。
template <unsigned long long M> constexpr ModIntExp<M> tetration_exp(unsigned long long a, unsigned long long b) {
 using E= ModIntExp<M>;
 using LExp= ModIntExp<lambda_like(M)>;
 if constexpr(M == 1) return E();  // 法 1 では何段でも値は 0 (再帰を止める)
 if(b == 0) return E(1);
 if(b == 1) return E(a);
 // a ↑↑ 2 = a^a だけは指数を a そのものにする (mod_tetration と同じ。a mod λ(M) に落とすと、
 // a と M が互いに素でないときに値が変わる)。
 if(b == 2) return E(ZMod<M>(a).pow(a), tetration_exp<lambda_like(M)>(a, 2));
 // 指数 a ↑↑ (b - 1) を、法 λ(M) の ModIntExp<λ(M)> として作る。値と指数を同時に持つので、
 // 一段上では指数としてそのまま渡せる。
 return E(ZMod<M>(a), LExp(a)).pow_exp(tetration_exp<lambda_like(M)>(a, b - 1));
}
namespace tetration_internal {
// 法 M を型で固定したテトレーションの再帰。値だけをたどる。
template <unsigned long long M> constexpr u64 tetration_value(u64 a, u64 b) {
 if constexpr(M == 1) return 0;  // 法 1 では何段でも値は 0 (再帰を止める)
 if(a == 0) return (b ^ 1) & 1;
 if(b == 0) return 1;
 if(b == 1) return a % M;
 constexpr u64 L= ::lambda_like(M);
 u64 e= b == 2 ? a : tetration_value<L>(a, b - 1);
 if(!e) e= L;
 return pow_mod(a, e, M);  // M が定数なので、Barrett の前計算も定数評価のうちに決まる
}
}
// 法 M を型で固定したテトレーション。mod_tetration (法を実行時に受ける) と同じ値を返す。M < 2^30。
template <unsigned long long M> constexpr unsigned long long mod_tetration(unsigned long long a, unsigned long long b) {
 return tetration_internal::tetration_value<M>(a, b);
}
