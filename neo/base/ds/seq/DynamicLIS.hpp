#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>
// 列の動的最長増加部分列 (fully dynamic LIS)。容量 n の列に、任意の位置 (rank) での挿入・削除・
// 置換を受け付け、そのあとの列の厳密増加の最長部分列 (LIS) の長さを返す。値は int。
// 方式は、論文 "Fully dynamic longest increasing subsequences with near-square-root update time"
// の考え (patience sorting の山の頂上をブロックの境界で持ち、ブロックの profile と入力の順位の
// 差を正規化した木で、入力の 1 要素の変化を 1 本の道で直す) を、木を jump tree ではなくキーごとの
// 配列で持つ簡略化した形で実装する。詳細は md を参照。
// - 容量 n は構築子で渡す。0 <= n。列の長さは常に 0 <= len <= n を assert で確かめる。
// - 空の列の LIS の長さは 0。
// - 置き換えた値が元の値と同じときは LIS の長さは変わらない (厳密増加)。
class DynamicLIS {
 public:
  explicit DynamicLIS(int n) : cap_(n), len_(0), ans_(0) {
    assert(n >= 0);
    base_ = std::max(16, (int)(std::sqrt((double)n) * 0.68) + 1);
    limit_ = 2 * base_;
  }
  int size() const { return len_; }
  int capacity() const { return cap_; }
  int lis_length() const { return ans_; }

  // 先頭から数えて pos 番目の位置 (0 <= pos <= size()) に x を挿入する。容量がいっぱいなら assert で止まる。
  void insert(int pos, int x) {
    assert(0 <= pos && pos <= len_);
    assert(len_ < cap_);
    int bi;
    if (blocks_.empty()) {
      blocks_.emplace_back();
      bi = 0;
    } else {
      bi = locate_insert(pos);
    }
    // locate_insert は blocks_[bi] の中の位置を返す。pos を引き直す。
    int off = pos;
    for (int i = 0; i < bi; ++i) off -= (int)blocks_[i].w.size();
    Block& b = blocks_[bi];
    assert(0 <= off && off <= (int)b.w.size());
    std::vector<int> old_out = std::move(b.out);
    b.w.insert(b.w.begin() + off, x);
    ++len_;
    finish_edit(bi, std::move(old_out));
  }

  // 先頭から数えて pos 番目の要素 (0 <= pos < size()) を消す。
  void erase(int pos) {
    assert(0 <= pos && pos < len_);
    const int bi = locate_rank(pos);
    int off = pos;
    for (int i = 0; i < bi; ++i) off -= (int)blocks_[i].w.size();
    Block& b = blocks_[bi];
    assert(0 <= off && off < (int)b.w.size());
    std::vector<int> old_out = std::move(b.out);
    b.w.erase(b.w.begin() + off);
    --len_;
    if (b.w.empty()) {
      // 空のブロックは外す。出力は入力と同じ。
      std::vector<int> tin;
      if (bi > 0) tin = blocks_[bi - 1].out;
      blocks_.erase(blocks_.begin() + bi);
      propagate_diff(bi, old_out, tin);
      update_ans();
    } else {
      finish_edit(bi, std::move(old_out));
    }
  }

  // pos 番目の要素 (0 <= pos < size()) を x に置き換える。
  void replace(int pos, int x) {
    assert(0 <= pos && pos < size());
    const int bi = locate_rank(pos);
    int off = pos;
    for (int i = 0; i < bi; ++i) off -= (int)blocks_[i].w.size();
    Block& blk = blocks_[bi];
    if (blk.w[off] == x) return;
    std::vector<int> old_out = std::move(blk.out);
    blk.w[off] = x;
    finish_edit(bi, std::move(old_out));
  }

 private:
  struct Block {
    std::vector<int> w;     // ブロックの値の列
    std::vector<int> ks;    // 値の種類 (昇順、重複なし)
    int m = 0;              // ks.size()
    std::vector<int> L;     // 静的 profile の表。L[i * m + t] = L_i(k_t) (i <= t)
    std::vector<int> prof;  // 正規化した木の内部節の profile。(内部節の数) * m
    std::vector<int> lc, rc;  // 節の子。負なら葉 -(row + 1)
    int root = -1;          // 正規化した木の根。負なら葉
    std::vector<int> out;   // 出力の frontier (山の頂上、昇順)
  };

  // 昇順の列 a で a[i] <= y の要素の数 (std::upper_bound と同じ)。分岐を予測に頼らない形。
  [[gnu::always_inline]] static int ub_count(const std::vector<int>& a, int y) {
    int lo = 0, len = (int)a.size();
    const int* __restrict p = a.data();
    while (len > 0) {
      const int half = len >> 1;
      const int mid = lo + half;
      const bool le = p[mid] <= y;
      lo = le ? mid + 1 : lo;
      len = le ? len - half - 1 : half;
    }
    return lo;
  }
  // 昇順の列 a で a[i] < y の要素の数 (std::lower_bound と同じ)。
  [[gnu::always_inline]] static int ub_count_lt(const std::vector<int>& a, int y) {
    int lo = 0, len = (int)a.size();
    const int* __restrict p = a.data();
    while (len > 0) {
      const int half = len >> 1;
      const int mid = lo + half;
      const bool lt = p[mid] < y;
      lo = lt ? mid + 1 : lo;
      len = lt ? len - half - 1 : half;
    }
    return lo;
  }
  // 3 つの昇順の列で、同時に y 以下の要素の数を求める (分岐なしの 2 分探索を重ねて遅延を隠す)。
  [[gnu::always_inline]] static void ub_three(const int* p0, int n0, const int* p1, int n1, const int* p2, int n2,
                                              int y, int& r0, int& r1, int& r2) {
    int lo0 = 0, l0 = n0, lo1 = 0, l1 = n1, lo2 = 0, l2 = n2;
    while (l0 > 0 || l1 > 0 || l2 > 0) {
      if (l0 > 0) {
        const int half = l0 >> 1, mid = lo0 + half;
        const bool le = p0[mid] <= y;
        lo0 = le ? mid + 1 : lo0;
        l0 = le ? l0 - half - 1 : half;
      }
      if (l1 > 0) {
        const int half = l1 >> 1, mid = lo1 + half;
        const bool le = p1[mid] <= y;
        lo1 = le ? mid + 1 : lo1;
        l1 = le ? l1 - half - 1 : half;
      }
      if (l2 > 0) {
        const int half = l2 >> 1, mid = lo2 + half;
        const bool le = p2[mid] <= y;
        lo2 = le ? mid + 1 : lo2;
        l2 = le ? l2 - half - 1 : half;
      }
    }
    r0 = lo0;
    r1 = lo1;
    r2 = lo2;
  }
  int cap_, len_, ans_;
  int base_, limit_;
  std::vector<Block> blocks_;

  // 挿入の位置を、境界は左のブロックに寄せて選ぶ。ブロックの添字を返す。
  int locate_insert(int pos) const {
    for (int i = 0; i < (int)blocks_.size(); ++i) {
      int sz = (int)blocks_[i].w.size();
      if (pos <= sz) return i;
      pos -= sz;
    }
    return (int)blocks_.size() - 1;
  }
  // 削除・置換の位置を選ぶ。境界は次のブロックへ送る。
  int locate_rank(int pos) const {
    for (int i = 0; i < (int)blocks_.size(); ++i) {
      int sz = (int)blocks_[i].w.size();
      if (pos < sz) return i;
      pos -= sz;
    }
    assert(false);
    return (int)blocks_.size() - 1;
  }
  void update_ans() { ans_ = blocks_.empty() ? 0 : (int)blocks_.back().out.size(); }

  // 値の列から静的 profile L を作る。L_i(y) は、値が [k_i, y] の部分列の LIS の長さ。
  // フィルタした列に patience sorting を回し、山の頂上の集合を bit 列で持つ。
  static void build_static(Block& b) {
    const int d = (int)b.w.size();
    b.ks = b.w;
    std::sort(b.ks.begin(), b.ks.end());
    b.ks.erase(std::unique(b.ks.begin(), b.ks.end()), b.ks.end());
    const int m = (int)b.ks.size();
    b.m = m;
    if (m == 0) {
      b.L.clear();
      return;
    }
    std::vector<int> idx(d);
    for (int i = 0; i < d; ++i)
      idx[i] = (int)(std::lower_bound(b.ks.begin(), b.ks.end(), b.w[i]) - b.ks.begin());
    b.L.assign((size_t)m * m, 0);
    if (m <= 128) {
      // 128 bit に収まるときは、山の頂上の集合を 1 つの unsigned __int128 で持つ。
      for (int i = 0; i < m; ++i) {
        unsigned __int128 bits = 0;
        for (int c : idx) {
          if (c < i) continue;
          const unsigned __int128 hi = bits >> c;
          if (hi != 0) {
            const uint64_t lo = (uint64_t)hi, hh = (uint64_t)(hi >> 64);
            const int off = lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll(hh);
            bits &= ~((unsigned __int128)1 << (c + off));
          }
          bits |= (unsigned __int128)1 << c;
        }
        int cnt = 0;
        int* row = b.L.data() + (size_t)i * m;
        for (int t = i; t < m; ++t) {
          if ((uint64_t)(bits >> t) & 1ULL) ++cnt;
          row[t] = cnt;
        }
      }
    } else {
      const int W = (m + 63) >> 6;
      std::vector<uint64_t> bits(W);
      for (int i = 0; i < m; ++i) {
        std::fill(bits.begin(), bits.end(), 0);
        for (int c : idx) {
          if (c < i) continue;
          const int wp = c >> 6;
          uint64_t mask = bits[wp] & (~0ULL << (c & 63));
          int succ = -1;
          if (mask) {
            succ = (wp << 6) + __builtin_ctzll(mask);
          } else {
            for (int wp2 = wp + 1; wp2 < W; ++wp2)
              if (bits[wp2]) {
                succ = (wp2 << 6) + __builtin_ctzll(bits[wp2]);
                break;
              }
          }
          if (succ >= 0) bits[succ >> 6] &= ~(1ULL << (succ & 63));
          bits[c >> 6] |= 1ULL << (c & 63);
        }
        int cnt = 0;
        int* row = b.L.data() + (size_t)i * m;
        for (int t = i; t < m; ++t) {
          if ((bits[t >> 6] >> (t & 63)) & 1ULL) ++cnt;
          row[t] = cnt;
        }
      }
    }
  }

  // 節の profile の配列の先頭。葉 (id < 0) は静的 profile の行 L[row]。
  static const int* node_ptr(const Block& b, int id) {
    if (id < 0) return b.L.data() + (size_t)(-id - 1) * b.m;
    return b.prof.data() + (size_t)id * b.m;
  }

  // 節 [l, p) と [p, r) から [l, r) の正規化した profile を計算する。
  // E_{l,r}(y) = max(0, max_{l <= j < r, k_j <= y} (a_j - a_l + L_j(y)))、a_j = |{z in T : z < k_j}|。
  static void recompute_node(Block& b, int id, int l, int p, const std::vector<int>& T, int li, int ri) {
    const int a_l = ub_count_lt(T, b.ks[l]);
    const int a_p = ub_count_lt(T, b.ks[p]);
    const int shift = a_p - a_l;
    int* __restrict dst = b.prof.data() + (size_t)id * b.m;
    const int* __restrict lp = node_ptr(b, li);
    const int* __restrict rp = node_ptr(b, ri);
    const int m = b.m;
    std::memcpy(dst, lp, (size_t)p * sizeof(int));
    for (int t = p; t < m; ++t) {
      const int rv = rp[t] + shift;
      dst[t] = lp[t] > rv ? lp[t] : rv;
    }
  }

  static int build_node(Block& b, int l, int r, const std::vector<int>& T) {
    if (r - l == 1) return -(l + 1);
    const int p = l + (r - l) / 2;
    const int li = build_node(b, l, p, T);
    const int ri = build_node(b, p, r, T);
    const int id = (int)b.lc.size();
    b.lc.push_back(li);
    b.rc.push_back(ri);
    recompute_node(b, id, l, p, T, li, ri);
    return id;
  }

  static void repair_node(Block& b, int id, int l, int r, int c, const std::vector<int>& T) {
    if (id < 0) return;
    if (c <= l || c >= r) return;
    const int p = l + (r - l) / 2;
    if (c < p) {
      repair_node(b, b.lc[id], l, p, c, T);
    } else if (c > p) {
      repair_node(b, b.rc[id], p, r, c, T);
    }
    recompute_node(b, id, l, p, T, b.lc[id], b.rc[id]);
  }

  static int query_root(const Block& b, int t) { return node_ptr(b, b.root)[t]; }

  // 入力 T からブロックの出力の frontier を求める。
  // R_out(y) = max(R_T(y), a_0 + E_{0,m}(y)) (y >= k_0)、y < k_0 では R_T(y) だけ。
  static std::vector<int> compute_output(const Block& b, const std::vector<int>& T) {
    const int m = b.m;
    if (m == 0) return T;
    const std::vector<int>& ks = b.ks;
    const int* __restrict rootp = node_ptr(b, b.root);
    const int a0 = ub_count_lt(T, ks[0]);
    std::vector<int> out;
    out.reserve(T.size() + (size_t)m);
    size_t ti = 0;
    int ki = 0;
    int prev = 0;
    int curM = 0;
    const size_t tn = T.size();
    while (ti < tn || ki < m) {
      int y;
      if (ki < m && (ti == tn || ks[ki] <= T[ti]))
        y = ks[ki];
      else
        y = T[ti];
      if (ti < tn && T[ti] == y) ++ti;
      if (ki < m && ks[ki] == y) {
        ++ki;
        curM = a0 + rootp[ki - 1];
      }
      const int rT = (int)ti;
      const int cur = rT > curM ? rT : curM;
      if (cur > prev) {
        out.push_back(y);
        prev = cur;
      }
    }
    return out;
  }

  // ブロックを値の列と入力 T から作り直す。
  static void rebuild(Block& b, const std::vector<int>& T) {
    build_static(b);
    const int m = b.m;
    b.lc.clear();
    b.rc.clear();
    if (m == 0) {
      b.root = -1;
      b.prof.clear();
      b.out.clear();
      return;
    }
    if (m == 1) {
      b.root = -1;
      b.prof.clear();
    } else {
      b.prof.resize((size_t)(m - 1) * m);
      b.root = build_node(b, 0, m, T);
      assert((int)b.lc.size() == m - 1);
    }
    b.out = compute_output(b, T);
  }

  // 入力が new_input に変わったときの出力を、古い出力 b.out との食い違いから求める。
  // 食い違いがある最小のキーを返す (無ければ false)。a0 = |{z in new_input : z < k_0}|。
  // 3 つの候補の列 (古い出力、新しい入力、ブロックのキー) のそれぞれで、食い違いの述語
  // (真が後ろの区間にだけ立つ) を 2 分探索する。述語の評価では 3 つの列の順位を同時に求める。
  static bool find_changed_output(const Block& b, const std::vector<int>& T, int a0, int& y) {
    const std::vector<int>& out = b.out;
    const std::vector<int>& ks = b.ks;
    const int m = b.m;
    const int* __restrict rootp = node_ptr(b, b.root);
    const int* __restrict outp = out.data();
    const int* __restrict tp = T.data();
    const int* __restrict ksp = ks.data();
    const int no = (int)out.size(), nt = (int)T.size();
    auto pred = [&](int yy) -> bool {
      int ro, rt, rk;
      ub_three(outp, no, tp, nt, ksp, m, yy, ro, rt, rk);
      int rnew = rt;
      if (rk > 0) {
        const int v = a0 + rootp[rk - 1];
        if (v > rnew) rnew = v;
      }
      return ro != rnew;
    };
    bool any = false;
    int best = 0;
    auto search = [&](const int* arr, int n) {
      if (n <= 0) return;
      if (!pred(arr[n - 1])) return;
      int lo = 0, hi = n - 1;
      while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (pred(arr[mid]))
          hi = mid;
        else
          lo = mid + 1;
      }
      const int yy = arr[lo];
      if (!any || yy < best) {
        best = yy;
        any = true;
      }
    };
    search(ksp, m);
    search(outp, no);
    search(tp, nt);
    if (any) y = best;
    return any;
  }

  // 入力が 1 要素増減した 1 本の変化を、next_idx から後ろのブロックへ伝える。
  // new_input は next_idx のブロックの新しい入力 (next_idx より前のブロックの新しい出力)。
  // x は変わった要素、sign は +1 (増えた) か -1 (減った)。
  void propagate_one(int next_idx, const std::vector<int>& new_input, int x, int sign) {
    const std::vector<int>* tnew = &new_input;
    for (int i = next_idx; i < (int)blocks_.size(); ++i) {
      Block& b = blocks_[i];
      assert(b.m > 0);
      const int c = (int)(std::upper_bound(b.ks.begin(), b.ks.end(), x) - b.ks.begin());
      int y = 0;
      bool changed = true;
      if (c == 0) {
        // 入力の変化がブロックの最小のキーより小さい。ブロックの文字はどれも x より大きいので x を
        // 消さず、出力の変化は x そのもの。正規化した木も変わらない。
        y = x;
      } else if (c == b.m) {
        // 入力の変化がブロックの最大のキー以上 (c == m)。正規化した木は変わらない。
        // 出力の大きさは max(|T|, M)、M = a_0 + (根の最後のキーでの値)。
        // x を除いた入力の大きさが M 以上なら、出力は 1 要素増減し、その要素は
        // max(x, x を除いた入力の M 番目に小さい要素) になる。
        const int a0 = ub_count_lt(*tnew, b.ks[0]);
        const int M = a0 + query_root(b, b.m - 1);
        const int tsize = (int)tnew->size();
        const int base_size = sign > 0 ? tsize - 1 : tsize;
        if (base_size < M) {
          changed = false;
        } else {
          int y0;
          if (sign > 0) {
            const int pos = ub_count_lt(*tnew, x);
            const int bi = M - 1 + (M - 1 >= pos ? 1 : 0);
            y0 = (*tnew)[bi];
          } else {
            y0 = (*tnew)[M - 1];
          }
          y = y0 > x ? y0 : x;
        }
      } else {
        if (b.root >= 0) repair_node(b, b.root, 0, b.m, c, *tnew);
        const int a0 = ub_count_lt(*tnew, b.ks[0]);
        changed = find_changed_output(b, *tnew, a0, y);
      }
      if (!changed) break;
      auto it = std::lower_bound(b.out.begin(), b.out.end(), y);
      if (sign > 0) {
        assert(it == b.out.end() || *it != y);
        b.out.insert(it, y);
      } else {
        assert(it != b.out.end() && *it == y);
        b.out.erase(it);
      }
      x = y;
      tnew = &b.out;
    }
  }

  // 変わったブロックの古い出力 old_out と新しい出力 new_out の差を、後ろのブロックへ伝える。
  // 1 要素の挿入・削除では片側に高々 1 要素、置換では高々 2 要素ずつしか違わない (Lemma extra)。
  // 消える要素を 1 つずつ消してから、増える要素を 1 つずつ足す。各段は 1 要素の変化の伝播。
  void propagate_diff(int next_idx, const std::vector<int>& old_out, const std::vector<int>& new_out) {
    int removed[2], added[2];
    int nr = 0, na = 0;
    size_t i = 0, j = 0;
    while (i < old_out.size() || j < new_out.size()) {
      if (j == new_out.size() || (i < old_out.size() && old_out[i] < new_out[j])) {
        assert(nr < 2);
        if (nr < 2) removed[nr++] = old_out[i];
        ++i;
      } else if (i == old_out.size() || new_out[j] < old_out[i]) {
        assert(na < 2);
        if (na < 2) added[na++] = new_out[j];
        ++j;
      } else {
        ++i;
        ++j;
      }
    }
    if (nr == 0 && na == 0) return;
    std::vector<int> cur = old_out;
    for (int k = 0; k < nr; ++k) {
      auto it = std::lower_bound(cur.begin(), cur.end(), removed[k]);
      assert(it != cur.end() && *it == removed[k]);
      cur.erase(it);
      propagate_one(next_idx, cur, removed[k], -1);
    }
    for (int k = 0; k < na; ++k) {
      auto it = std::lower_bound(cur.begin(), cur.end(), added[k]);
      cur.insert(it, added[k]);
      propagate_one(next_idx, cur, added[k], +1);
    }
  }

  // ブロックの値の列を書き換えたあとに呼ぶ。ブロックの再構築 (必要なら分割) と後ろの伝播をする。
  void finish_edit(int bi, std::vector<int> old_out) {
    const std::vector<int> empty_in;
    const std::vector<int>& tin = bi > 0 ? blocks_[bi - 1].out : empty_in;
    int final_idx = bi;
    if ((int)blocks_[bi].w.size() > limit_) {
      const int half = (int)blocks_[bi].w.size() / 2;
      Block nb;
      nb.w.assign(blocks_[bi].w.begin() + half, blocks_[bi].w.end());
      blocks_[bi].w.resize(half);
      rebuild(blocks_[bi], tin);
      rebuild(nb, blocks_[bi].out);
      final_idx = bi + 1;
      blocks_.insert(blocks_.begin() + bi + 1, std::move(nb));
    } else {
      rebuild(blocks_[bi], tin);
    }
    std::vector<int> new_out = std::move(blocks_[final_idx].out);
    propagate_diff(final_idx + 1, old_out, new_out);
    blocks_[final_idx].out = std::move(new_out);
    update_ans();
  }
};
