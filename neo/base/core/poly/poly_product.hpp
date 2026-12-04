#pragma once
// 多項式の列の積。f_1, ..., f_N の積を、次数の小さい 2 本を組にして掛けていき、次数の和を D として O(M(D) log N) で作る。
// M は畳み込みの手間。組の作り方は Huffman と同じで、1 回の掛け算の手間が次数で抑えられるなら、掛け算の手間の合計を最小にする。
// 列は vector<vector<K>> で値で受けて中で動かす。空の列は 1 を返し、次数 0 の多項式が混ざってもよい。
// 多項式は末尾の 0 を取り除いて扱い、0 は空の vector にする (1 本でも 0 があれば積は空)。戻り値も末尾の 0 を取り除く。
// 次数 0 の多項式は最後にまとめて掛ける。
// 積の先頭 n 項 (0 次から n - 1 次まで、n は項の数) を作る形も持つ。掛ける前と後で n 次以上を切り、戻り値はいつも n 項。
// 核はテンプレート引数 Conv で受け、畳み込みの共通の口 (convolve.hpp) の convolve と convolve_range に渡す。
#include <algorithm>
#include <cstddef>
#include <utility>
#include <vector>
#include "neo/base/core/convolve/convolve.hpp"

// fs の全部の積。空の列は {1} を返し、0 を含む列は空 (= 0) を返す。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> poly_product(std::vector<std::vector<K>> fs) {
 // 末尾の 0 を落とし、定数は 1 本にまとめ、次数 1 以上だけを残す。
 K c(1);
 std::vector<std::vector<K>> p;
 p.reserve(fs.size());
 for (auto& f: fs) {
  while (!f.empty() && f.back() == K()) f.pop_back();
  if (f.empty()) return {};  // 0 を含むので、積は 0
  if (f.size() == 1) {
   c*= f[0];
   continue;
  }
  p.push_back(std::move(f));
 }
 if (p.empty()) return {c};
 // 次数の小さい順に並べ、小さい 2 本を組にする。作った積も大きさの昇順に並ぶので、
 // 残りのうち小さい 2 本は、元の列と作った列の先頭どうしを比べれば取れる。
 std::sort(p.begin(), p.end(), [](const std::vector<K>& a, const std::vector<K>& b) { return a.size() < b.size(); });
 std::vector<K> res;
 if (p.size() == 1) {
  res= std::move(p[0]);
 } else {
  std::vector<std::vector<K>> q;
  q.reserve(p.size() - 1);
  std::size_t i= 0, j= 0;
  auto take= [&]() -> std::vector<K> {
   if (i < p.size() && (j == q.size() || p[i].size() <= q[j].size())) return std::move(p[i++]);
   return std::move(q[j++]);
  };
  for (std::size_t k= 1; k < p.size(); ++k) {
   std::vector<K> a= take();
   std::vector<K> b= take();
   q.push_back(convolve<Conv>(a, b));
  }
  res= std::move(q.back());
 }
 if (c != K(1))
  for (auto& x: res) x*= c;
 while (!res.empty() && res.back() == K()) res.pop_back();  // 零因子のある環では、積の先頭が 0 になりうる
 return res;
}

// fs の積の先頭 n 項 (0 次から n - 1 次まで、n は項の数)。n が 0 以下なら空を返す。
// fps の「先頭 n 項」と同じ約束で、戻り値はいつも n 項 (積の次数が n - 1 より小さいときは 0 で埋める)。
// 掛ける前と後で n 次以上を切るので、大きい次数の多項式が混ざっていても、途中の積は n 項までに収まる。
// 空の列は {1, 0, ..., 0} (n 項)、0 を含む列は 0 が n 個になる。次数 0 の多項式は、切る前と同じく最後にまとめて掛ける。
template <class Conv= convolve_internal::Auto, class K>
std::vector<K> poly_product(std::vector<std::vector<K>> fs, int n) {
 if (n <= 0) return {};
 K c(1);
 std::vector<std::vector<K>> p;
 p.reserve(fs.size());
 for (auto& f: fs) {
  while (!f.empty() && f.back() == K()) f.pop_back();
  if (f.empty()) return std::vector<K>(n);  // 0 を含むので、積は 0
  if (int(f.size()) > n) f.resize(n);  // 掛ける前に n 次以上を切る
  if (f.size() == 1) {
   c*= f[0];
   continue;
  }
  p.push_back(std::move(f));
 }
 if (p.empty()) {
  std::vector<K> res(n);
  res[0]= c;
  return res;
 }
 std::sort(p.begin(), p.end(), [](const std::vector<K>& a, const std::vector<K>& b) { return a.size() < b.size(); });
 std::vector<K> res;
 if (p.size() == 1) {
  res= std::move(p[0]);
 } else {
  std::vector<std::vector<K>> q;
  q.reserve(p.size() - 1);
  std::size_t i= 0, j= 0;
  auto take= [&]() -> std::vector<K> {
   if (i < p.size() && (j == q.size() || p[i].size() <= q[j].size())) return std::move(p[i++]);
   return std::move(q[j++]);
  };
  for (std::size_t k= 1; k < p.size(); ++k) {
   std::vector<K> a= take();
   std::vector<K> b= take();
   const int full= int(a.size() + b.size()) - 1;
   if (full > n) q.push_back(convolve_range<Conv>(a, b, 0, n));  // 掛けた後も n 項まで
   else q.push_back(convolve<Conv>(a, b));
  }
  res= std::move(q.back());
 }
 if (c != K(1))
  for (auto& x: res) x*= c;
 res.resize(n);  // 積の次数が n - 1 より小さければ、残りは 0 で埋める
 return res;
}
