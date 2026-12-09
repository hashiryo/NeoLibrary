#pragma once
#include <cstddef>
#include <cstring>
#include <span>
#include <vector>
#include "neo/base/core/graph/EdgeRange.hpp"
// グラフの隣接 (CSR)。辺の並び (vector<Edge>、vector<array<int, 2>>、vector<pair<int, int>> など) から、頂点ごとの
// 隣接を数え上げのソートで組む。向きは組むときに選ぶ。どの向きでも、辺を後ろから置くので、頂点の隣接は辺の番号の
// 昇順になる。重みはここに持たせず、辺の番号で引く別の配列にする (csr_gather で CSR の並びに写せる)。
//   Dir:      both (無向。両端から)、forward (u から v へ)、backward (v から u へ)。
//   CSR<T>:   start (n + 1 個) と dat。adj[v] が頂点 v の隣接の範囲 (span) で、size() は頂点の数。
//   Arc:      (隣の頂点, 辺の番号)。adjacency_arc の CSR の要素。
//   build_csr: 汎用の組み立て。start に n + 1 個、dat に (both なら 2m、ほかは m) 個を書く版と、CSR<T> を返す版。
//              start の型と、辺を絞る述語 (skip_none 以外) を選べる。
//   adjacency_vertex / adjacency_edge / adjacency_arc: 隣の頂点 / 辺の番号 / (隣の頂点, 辺の番号) の CSR。
//   csr_gather: 辺ごとの値 (重みなど) を、辺の番号の CSR の並びに写した配列を作る。
enum class Dir { both, forward, backward };
template <class T> struct CSR {
 std::vector<int> start;  // n + 1 個。頂点 v の隣接は start[v] 以上 start[v + 1] 未満
 std::vector<T> dat;
 int size() const { return start.empty() ? 0 : int(start.size()) - 1; }
 std::span<const T> operator[](int v) const { return {dat.data() + start[v], std::size_t(start[v + 1] - start[v])}; }
 std::span<T> operator[](int v) { return {dat.data() + start[v], std::size_t(start[v + 1] - start[v])}; }
};
// (隣の頂点, 辺の番号)
struct Arc {
 int to, id;
};
// 数え上げのソートで CSR を組む。es の要素 e は構造化束縛で [u, v] に分けられる型。
// start に n + 1 個、dat に (both なら 2m、ほかは m) 個を書く。頂点 x の隣接は start[x] 以上 start[x + 1] 未満で、
// val(i, from, to) が dat に置く値 (頂点の CSR なら to、辺の番号の CSR なら i)。start の型 I は呼ぶ側が選ぶ
// (u32 の作業領域に書くときは unsigned)。skip(i, u, v) が真の辺は、数える所でも置く所でも飛ばす。
struct skip_none {
 bool operator()(std::size_t, int, int) const { return false; }
};
template <Dir D, class T, class I, EdgeRange Es, class Val, class Skip>
void build_csr(int n, const Es& es, Val val, Skip skip, I* start, T* dat) {
 std::memset(start, 0, std::size_t(n + 1) * sizeof(I));
 std::size_t i= 0;
 for(const auto& e: es) {
  const auto& [u, v]= e;
  if(skip(i++, u, v)) continue;
  if constexpr(D != Dir::backward) ++start[u];
  if constexpr(D != Dir::forward) ++start[v];
 }
 for(int x= 0; x < n; ++x) start[x + 1]+= start[x];
 for(i= es.size(); i--;) {
  const auto& [u, v]= es[i];
  if(skip(i, u, v)) continue;
  if constexpr(D != Dir::backward) dat[--start[u]]= val(i, u, v);
  if constexpr(D != Dir::forward) dat[--start[v]]= val(i, v, u);
 }
}
// 述語を渡さない版。どの辺も飛ばさない (skip_none)。
template <Dir D, class T, class I, EdgeRange Es, class Val>
void build_csr(int n, const Es& es, Val val, I* start, T* dat) {
 build_csr<D, T, I, Es, Val, skip_none>(n, es, val, skip_none{}, start, dat);
}
// 上の CSR を vector で持つ型で返す。
template <Dir D, class T, EdgeRange Es, class Val>
CSR<T> build_csr(int n, const Es& es, Val val) {
 CSR<T> r;
 r.start.resize(n + 1);
 r.dat.resize(std::size_t(D == Dir::both ? 2 : 1) * es.size());
 build_csr<D, T>(n, es, val, r.start.data(), r.dat.data());
 return r;
}
template <EdgeRange Es>
CSR<int> adjacency_vertex(int n, const Es& es, Dir d) {
 auto val= [](std::size_t, int, int to) { return to; };
 if(d == Dir::both) return build_csr<Dir::both, int>(n, es, val);
 if(d == Dir::forward) return build_csr<Dir::forward, int>(n, es, val);
 return build_csr<Dir::backward, int>(n, es, val);
}
template <EdgeRange Es>
CSR<int> adjacency_edge(int n, const Es& es, Dir d) {
 auto val= [](std::size_t i, int, int) { return int(i); };
 if(d == Dir::both) return build_csr<Dir::both, int>(n, es, val);
 if(d == Dir::forward) return build_csr<Dir::forward, int>(n, es, val);
 return build_csr<Dir::backward, int>(n, es, val);
}
template <EdgeRange Es>
CSR<Arc> adjacency_arc(int n, const Es& es, Dir d) {
 auto val= [](std::size_t i, int, int to) { return Arc{to, int(i)}; };
 if(d == Dir::both) return build_csr<Dir::both, Arc>(n, es, val);
 if(d == Dir::forward) return build_csr<Dir::forward, Arc>(n, es, val);
 return build_csr<Dir::backward, Arc>(n, es, val);
}
// 辺の番号で引く値 (重みなど) を、辺の番号の CSR (adjacency_edge の結果) の並びに写した配列を作る。
// 隣接をなめながら重みも読めるようにする。
template <class T>
std::vector<T> csr_gather(const CSR<int>& ids, const std::vector<T>& values) {
 std::vector<T> r(ids.dat.size());
 for(std::size_t k= 0; k < r.size(); ++k) r[k]= values[ids.dat[k]];
 return r;
}
