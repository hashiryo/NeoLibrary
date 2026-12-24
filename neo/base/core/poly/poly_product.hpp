#pragma once
// 多項式の列の積。f_1, ..., f_N の積を、次数の和を D として O(M(D) log N) で作る。M は畳み込みの手間。
// 列は vector<vector<K>> で値で受けて中で動かす。空の列は 1 を返し、次数 0 の多項式が混ざってもよい。
// 係数を 1 本の配列に並べて持っているときは、部分列の並び vector<span<const K>> を渡せる (多項式ごとの vector を作らずに済む)。
// 多項式は末尾の 0 を取り除いて扱い、0 は空の vector にする (1 本でも 0 があれば積は空)。戻り値も末尾の 0 を取り除く。
// 積の先頭 n 項 (0 次から n - 1 次まで、n は項の数) を作る形も持つ。掛ける前と後で n 次以上を切り、戻り値はいつも n 項。
// 核はテンプレート引数 Conv で受ける。
// 核が変換の口を持つとき (convolve.hpp の has_transform) は、次数の大きい順に並べた列を、次数の和がほぼ半分になる所で分けた木で掛ける。節の積は変換のまま持ち、
// 親の長さの変換を、積の結果から核の doubling で作る (係数に戻して変換し直すより、変換の計算が 2/3 になる)。
// 次数の近い多項式を核の LANES 本ずつ並べて 1 枚の葉にするので、下の段は LANES 組の木を同時に回し、次数の小さい節の学校式の積もベクトルになる。
// 残った LANES 本と、1 本だけで次数の和の 1/64 を超える多項式は、並べない木で掛ける。
// 変換の口を持たない核と、次数の和や n が小さいとき (和が大きすぎるときも) は、次数の小さい 2 本を組にして掛けていく (組の作り方は Huffman と同じ)。
#include <algorithm>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"
#include "neo/base/core/convolve/ntt_tree.hpp"
#include "neo/base/core/util/alloc.hpp"

namespace poly_product_internal {
template <class K> using Buffer= std::vector<K, alloc_internal::AllocNoInit<K>>;
// 部分積の木。葉は W 本ずつ並べた多項式 (i 次の係数を W 個続けて置く) で、次数の大きい順に並んでいること。葉の次数は W 本の最大で、1 以上。
// load(k, dst) は、葉 k の係数を (次数 + 1) W 個書く。
template <class Kern, int W, class K, class Load> struct Tree {
 using Tr= NttTree<Kern>;
 static constexpr int BASE= 32;  // 次数がこれ以下の節は学校式で掛ける
 struct Lead {
  K v[W];  // いちばん上の次数の係数
 };
 const std::vector<int>& pre;  // 葉の次数の累積和
 const Load& load;
 // 次数 d の節の積を変換で持つときの長さ (係数の数)。x^d の係数だけは x^0 に折り返してよい。
 static int length(int d) {
  int l= std::max(2, 16 / W);
  while (l < d) l*= 2;
  return l;
 }
 // 作業の配列の大きさ。大きい方の子の次数は親の 2/3 以下なので、同じ長さの節は 2 段までしか続かない。
 static std::size_t work(int d) { return std::size_t(8) * W * (length(d) + 64); }
 int split(int lo, int hi) const {
  const int half= pre[lo] + (pre[hi] - pre[lo]) / 2;
  int m= int(std::lower_bound(pre.begin() + lo + 1, pre.begin() + hi - 1, half) - pre.begin());
  if (m > lo + 1 && half - pre[m - 1] < pre[m] - half) --m;
  return m;
 }
 // 葉 lo, ..., hi - 1 の積の係数を out に書く。
 Lead coeffs(int lo, int hi, K* out, K* ws) const {
  const int d= pre[hi] - pre[lo];
  if (hi - lo == 1) load(lo, out);
  else {
   const int m= split(lo, hi), x= pre[m] - pre[lo] + 1, y= pre[hi] - pre[m] + 1;
   K *a= ws, *b= a + x * W;
   ws= b + y * W;
   coeffs(lo, m, a, ws), coeffs(m, hi, b, ws);
   Tr::template range<W>(a, x, b, y, 0, d + 1, out);
  }
  Lead r;
  std::copy(out + d * W, out + (d + 1) * W, r.v);
  return r;
 }
 // 葉 lo, ..., hi - 1 の積の、長さ len の変換を out に置く。len は節の次数より大きいこと。
 Lead build(int lo, int hi, K* out, int len, K* ws) const {
  const int d= pre[hi] - pre[lo];
  if (hi - lo == 1 || d <= BASE) {
   const Lead r= coeffs(lo, hi, out, ws);
   const int top= d < len / 2 ? len / 2 : len;
   std::fill(out + (d + 1) * W, out + top * W, K());
   return Kern::forward(out, len * W, top < len ? top * W : 0), r;
  }
  const int h= length(d), l= h * W, m= split(lo, hi);
  K *a= out + l, *b= ws;
  ws+= l;
  if (len < 2 * h) a= ws, ws+= l;
  Lead r= build(lo, m, a, h, ws);
  const Lead s= build(m, hi, b, h, ws);
  for (int i= 0; i < W; ++i) r.v[i]*= s.v[i];
  Tr::template mul<W>(b, a, b, l);
  if (len == h) return Tr::lift(out, b, l), r;
  Tr::template doubling<W>(out, b, l, d == h ? r.v : nullptr);
  for (int k= 2 * h; k < len; k*= 2) {  // 親の長さが 4 倍以上なら、残りは係数から作る
   K* p= out + k * W;
   std::copy(b, b + l, p), std::fill(p + l, p + k * W, K());
   if (d == h) std::copy(r.v, r.v + W, p + l);
   Tr::forward_upper(p, p, k * W);
  }
  return r;
 }
 // 全部の積の係数を out に書く。out は (length(次数の和) + 1) W 個の広さがあること。
 void run(K* out, K* ws) const {
  const int n= int(pre.size()) - 1, d= pre[n];
  if (n == 1 || d <= BASE) return coeffs(0, n, out, ws), void();
  const int h= length(d), l= h * W, m= split(0, n);
  K* a= ws;
  ws+= l;
  const Lead r= build(0, m, a, h, ws), s= build(m, n, out, h, ws);
  Tr::template mul<W>(out, a, out, l), Kern::inverse(out, l);
  if (d == h)
   for (int i= 0; i < W; ++i) out[l + i]= r.v[i] * s.v[i], out[i]-= out[l + i];
 }
};
template <class K> struct Item {
 const K* p;
 int d;
};
// it[0..cnt) (次数 1 以上、次数の大きい順) の積の係数を返す。
template <class Kern, class K> std::vector<K> tree_product(const Item<K>* it, int cnt) {
 constexpr int L= Kern::LANES;
 int total= 0;
 for (int i= 0; i < cnt; ++i) total+= it[i].d;
 // big 本目までは、残りの次数の和の 1/64 を超えるもの。
 int big= 0, rest= total;
 while (big < cnt && 64LL * it[big].d > rest - it[big].d) rest-= it[big++].d;
 if (cnt - big < 2 * L || L == 1) big= cnt;
 std::vector<Item<K>> top(it, it + big);
 Buffer<K> lanes, out, ws;
 if (big < cnt) {
  it+= big, cnt-= big;
  const int slots= (cnt + L - 1) / L;
  std::vector<int> pre(slots + 1), deg(L);
  for (int k= 0; k < slots; ++k) pre[k + 1]= pre[k] + it[L * k].d;
  for (int i= 0; i < cnt; ++i) deg[i % L]+= it[i].d;
  const auto load= [&](int k, K* dst) {
   const int d= pre[k + 1] - pre[k];
   for (int t= 0; t < L; ++t) {
    const int i= L * k + t, e= i < cnt ? it[i].d : 0;
    dst[t]= i < cnt ? it[i].p[0] : K(1);  // 余ったレーンは 1
    for (int j= 1; j <= d; ++j) dst[L * j + t]= j <= e ? it[i].p[j] : K();
   }
  };
  const Tree<Kern, L, K, decltype(load)> tree{pre, load};
  const int d= pre[slots];
  out.resize(std::size_t(L) * (tree.length(d) + 1)), ws.resize(tree.work(d)), lanes.resize(std::size_t(L) * (d + 1));
  tree.run(out.data(), ws.data());
  for (int t= 0; t < L; ++t) {
   K* p= lanes.data() + std::size_t(d + 1) * t;
   for (int j= 0; j <= deg[t]; ++j) p[j]= out[std::size_t(L) * j + t];
   top.push_back({p, deg[t]});
  }
  std::stable_sort(top.begin(), top.end(), [](const Item<K>& a, const Item<K>& b) { return a.d > b.d; });
 }
 std::vector<int> pre(top.size() + 1);
 for (std::size_t i= 0; i < top.size(); ++i) pre[i + 1]= pre[i] + top[i].d;
 const auto load= [&](int k, K* dst) { std::copy(top[k].p, top[k].p + top[k].d + 1, dst); };
 const Tree<Kern, 1, K, decltype(load)> tree{pre, load};
 out.resize(tree.length(total) + 1);
 if (ws.size() < tree.work(total)) ws.resize(tree.work(total));
 tree.run(out.data(), ws.data());
 return std::vector<K>(out.begin(), out.begin() + total + 1);
}
// 次数の小さい 2 本を組にして掛けていく。作った積も大きさの昇順に並ぶので、残りのうち小さい 2 本は、元の列と作った列の先頭どうしを比べれば取れる。
// n が 0 以上なら、積の先頭 n 項までで切る。
template <class Conv, class K> std::vector<K> pair_product(std::vector<std::vector<K>> p, int n) {
 std::sort(p.begin(), p.end(), [](const std::vector<K>& a, const std::vector<K>& b) { return a.size() < b.size(); });
 std::vector<std::vector<K>> q;
 q.reserve(p.size() - 1);
 std::size_t i= 0, j= 0;
 const auto take= [&] { return std::move(i < p.size() && (j == q.size() || p[i].size() <= q[j].size()) ? p[i++] : q[j++]); };
 for (std::size_t k= 1; k < p.size(); ++k) {
  const std::vector<K> a= take(), b= take();
  const int full= int(a.size() + b.size()) - 1;
  q.push_back(convolve_range<Conv>(a, b, 0, n < 0 ? full : std::min(full, n)));
 }
 return std::move(q.empty() ? p[0] : q.back());
}
// 次数 1 以上の多項式の列 p (各要素は data() と size() を持つ) を、次数の大きい順に並べた変換の木で掛けた係数の列。
// 木 1 本に収めるか、n で切りながら掛けるために数本に分ける。変換の口の無い核や、小さい入力では空を返す。
template <class Conv, class K, class Polys> std::vector<std::vector<K>> tree_parts(const Polys& p, int n) {
 std::vector<std::vector<K>> parts;
 using Kern= kernel_t<Conv, K>;
 if constexpr (convolve_internal::has_transform<Kern, K>) {
  long long total= 0;
  int top= 0;
  for (const auto& f : p) total+= int(f.size()) - 1, top= std::max(top, int(f.size()) - 1);
  // 木 1 つで掛ける次数の和。先頭 n 項だけでよく、和が n よりずっと大きいときは、この大きさずつに区切り、できた積どうしは n 項で切りながら掛ける。
  const long long unit= n < 0 ? total : std::min<long long>(total, std::max(n, 1024));
  if (const long long limit= (K::mod() - 1) & -(K::mod() - 1); p.size() > 1 && total >= 64 && (n < 0 || n >= 256) && 4 * unit <= limit) {
   // 次数の大きい順に、数え上げで並べる。
   std::vector<int> at(top + 2);
   for (const auto& f : p) ++at[top - int(f.size()) + 2];
   for (int d= 1; d <= top + 1; ++d) at[d]+= at[d - 1];
   std::vector<Item<K>> it(p.size());
   for (const auto& f : p) it[at[top - int(f.size()) + 1]++]= {f.data(), int(f.size()) - 1};
   for (int l= 0, r= 0, m= int(it.size()); l < m; l= r) {
    for (long long sum= 0; r < m && sum < unit; ++r) sum+= it[r].d;
    parts.push_back(tree_product<Kern, K>(it.data() + l, r - l));
    if (n >= 0 && int(parts.back().size()) > n) parts.back().resize(n);
   }
  }
 }
 return parts;
}
// 次数 1 以上の多項式の列 (空でない) の積。n が 0 以上なら先頭 n 項まで。
template <class Conv, class K> std::vector<K> product(std::vector<std::vector<K>> p, int n) {
 if (std::vector<std::vector<K>> parts= tree_parts<Conv, K>(p, n); !parts.empty()) p= std::move(parts);
 return pair_product<Conv, K>(std::move(p), n);
}
template <class Conv, class K> std::vector<K> product(const std::vector<std::span<const K>>& s, int n) {
 std::vector<std::vector<K>> p= tree_parts<Conv, K>(s, n);
 if (p.empty())
  for (const auto& f : s) p.emplace_back(f.begin(), f.end());
 return pair_product<Conv, K>(std::move(p), n);
}
// 定数の積を掛けて、末尾の 0 を落とす。
template <class K> std::vector<K> finish(std::vector<K> res, K c) {
 if (c != K(1))
  for (auto& x: res) x*= c;
 while (!res.empty() && res.back() == K()) res.pop_back();  // 零因子のある環では、積の先頭が 0 になりうる
 return res;
}
// 末尾の 0 を落とし、定数を c に掛け、次数 1 以上の部分列だけを残す。0 が混ざっていれば false。
template <class K> bool take_spans(std::vector<std::span<const K>>& fs, K& c, int n) {
 std::size_t m= 0;
 for (std::span<const K> f: fs) {
  while (!f.empty() && f.back() == K()) f= f.first(f.size() - 1);
  if (f.empty()) return false;
  if (n > 0 && f.size() > std::size_t(n)) f= f.first(n);  // 掛ける前に n 次以上を切る
  if (f.size() == 1) c*= f[0];
  else fs[m++]= f;
 }
 fs.resize(m);
 return true;
}
}  // namespace poly_product_internal

// fs の全部の積。空の列は {1} を返し、0 を含む列は空 (= 0) を返す。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> poly_product(std::vector<std::vector<K>> fs) {
 // 末尾の 0 を落とし、定数は 1 本にまとめ、次数 1 以上だけを残す。
 K c(1);
 std::size_t m= 0;
 for (auto& f: fs) {
  while (!f.empty() && f.back() == K()) f.pop_back();
  if (f.empty()) return {};  // 0 を含むので、積は 0
  if (f.size() == 1) c*= f[0];
  else {
   if (&fs[m] != &f) fs[m]= std::move(f);
   ++m;
  }
 }
 if (m == 0) return {c};
 fs.resize(m);
 return poly_product_internal::finish(poly_product_internal::product<Conv, K>(std::move(fs), -1), c);
}
// 部分列の並びを受ける形。結果は vector<vector<K>> の形と同じ。部分列の中身は書き換えない。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> poly_product(std::vector<std::span<const K>> fs) {
 K c(1);
 if (!poly_product_internal::take_spans(fs, c, -1)) return {};  // 0 を含むので、積は 0
 if (fs.empty()) return {c};
 return poly_product_internal::finish(poly_product_internal::product<Conv, K>(fs, -1), c);
}

// fs の積の先頭 n 項 (0 次から n - 1 次まで、n は項の数)。n が 0 以下なら空を返す。
// fps の「先頭 n 項」と同じ約束で、戻り値はいつも n 項 (積の次数が n - 1 より小さいときは 0 で埋める)。
// 掛ける前と後で n 次以上を切るので、大きい次数の多項式が混ざっていても、積 1 回の手間は n で抑えられる。
// 空の列は {1, 0, ..., 0} (n 項)、0 を含む列は 0 が n 個になる。次数 0 の多項式は、切る前と同じく最後にまとめて掛ける。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> poly_product(std::vector<std::vector<K>> fs, int n) {
 if (n <= 0) return {};
 K c(1);
 std::size_t m= 0;
 for (auto& f: fs) {
  while (!f.empty() && f.back() == K()) f.pop_back();
  if (f.empty()) return std::vector<K>(n);  // 0 を含むので、積は 0
  if (int(f.size()) > n) f.resize(n);  // 掛ける前に n 次以上を切る
  if (f.size() == 1) c*= f[0];
  else {
   if (&fs[m] != &f) fs[m]= std::move(f);
   ++m;
  }
 }
 std::vector<K> res{K(1)};
 if (fs.resize(m); m) res= poly_product_internal::product<Conv, K>(std::move(fs), n);
 if (c != K(1))
  for (auto& x: res) x*= c;
 res.resize(n);  // 積の次数が n - 1 より小さければ、残りは 0 で埋める
 return res;
}
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> poly_product(std::vector<std::span<const K>> fs, int n) {
 if (n <= 0) return {};
 K c(1);
 if (!poly_product_internal::take_spans(fs, c, n)) return std::vector<K>(n);  // 0 を含むので、積は 0
 std::vector<K> res{K(1)};
 if (!fs.empty()) res= poly_product_internal::product<Conv, K>(fs, n);
 if (c != K(1))
  for (auto& x: res) x*= c;
 res.resize(n);
 return res;
}
