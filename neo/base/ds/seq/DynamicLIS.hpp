#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <utility>
#include <vector>
// 列の動的最長増加部分列 (fully dynamic LIS)。容量 n の列に、任意の位置 (rank) での挿入・削除・
// 置換を受け付け、そのあとの列の厳密増加の最長部分列 (LIS) の長さを返す。値は int。
// 方式は、論文 "Fully dynamic longest increasing subsequences with near-square-root update time"
// の考え (patience sorting の山の頂上をブロックの境界で持ち、ブロックの profile と入力の順位の
// 差を正規化した木で、入力の 1 要素の変化を 1 本の道で直す) を、木を jump tree ではなくキーごとの
// 配列で持つ簡略化した形で実装する。静的 profile は行を bit 列でまとめて計算し (m <= 64 は
// 64 bit、m <= 128 は 128 bit の 1 語)、入力の変化の探索は増減の向きで探す列を絞る。ブロックの
// 出力の frontier は、小さいうちは平坦な vector、大きくなったら塊の並びで持つ。詳細は md を参照。
// - 容量 n はコンストラクタで渡す。0 <= n。列の長さは常に 0 <= len <= n を assert で確かめる。
// - 空の列の LIS の長さは 0。
// - 置き換えた値が元の値と同じときは LIS の長さは変わらない (厳密増加)。
class DynamicLIS {
 public:
  explicit DynamicLIS(int n) : cap_(n), len_(0), ans_(0) {
    assert(n >= 0);
    base_ = std::max(16, (int)(std::sqrt((double)n) * 0.60) + 1);
    limit_ = 2 * base_;
  }
  int size() const { return len_; }
  int capacity() const { return cap_; }
  int lis_length() const { return ans_; }

  // 先頭から数えて pos 番目の位置 (0 <= pos <= size()) に x を挿入する。容量がいっぱいなら assert で止まる。
  void insert(int pos, int x) {
    assert(0 <= pos && pos <= len_);
    assert(len_ < cap_);
    int bi, off;
    if (blocks_.empty()) {
      blocks_.emplace_back();
      bi = 0;
      off = 0;
    } else {
      bi = locate_insert(pos, off);
    }
    Block& b = blocks_[bi];
    assert(0 <= off && off <= (int)b.w.size());
    Frontier old_out = std::move(b.out);
    meta_insert(b, off, x);
    vec_insert(b.w, off, x);
    ++len_;
    finish_edit(bi, std::move(old_out));
  }

  // 先頭から数えて pos 番目の要素 (0 <= pos < size()) を消す。
  void erase(int pos) {
    assert(0 <= pos && pos < len_);
    int off;
    const int bi = locate_rank(pos, off);
    Block& b = blocks_[bi];
    assert(0 <= off && off < (int)b.w.size());
    Frontier old_out = std::move(b.out);
    meta_erase(b, off);
    vec_erase(b.w, off);
    --len_;
    if (b.w.empty()) {
      // 空のブロックは外す。出力は入力と同じ。
      Frontier tin;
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
    int off;
    const int bi = locate_rank(pos, off);
    Block& blk = blocks_[bi];
    if (blk.w[off] == x) return;
    Frontier old_out = std::move(blk.out);
    meta_replace(blk, off, x);
    blk.w[off] = x;
    finish_edit(bi, std::move(old_out));
  }

 private:
  // 昇順の列を持つ frontier。|out| が TH 以下のときは平坦な vector、大きいときは塊の並びで持つ。
  // 小さいときは平坦な列のまま 2 分探索と動かす範囲を短く保ち、大きいときは 1 要素の挿入・削除で
  // 動かす範囲を塊の中だけに収める。塊は先頭から CAP 要素までで、CAP を超えたら半分に割る。
  // pref[c] は塊 c より前の要素数。
  struct Frontier {
    static constexpr int CAP = 512;
    static constexpr int TH = 2048;
    struct Chunks {
      std::vector<std::array<int, CAP + 1>> ch;
      std::vector<int> csz;
      std::vector<int> pref;
    };
    std::vector<int> v;         // 平坦な列 (chunked でないとき)
    std::unique_ptr<Chunks> ck;  // 塊の並び (chunked のとき)
    int sz = 0;

    Frontier() = default;
    Frontier(const Frontier& o) : v(o.v), sz(o.sz) {
      if (o.ck) ck = std::make_unique<Chunks>(*o.ck);
    }
    Frontier& operator=(const Frontier& o) {
      if (this == &o) return *this;
      v = o.v;
      sz = o.sz;
      if (o.ck) {
        if (ck)
          *ck = *o.ck;
        else
          ck = std::make_unique<Chunks>(*o.ck);
      } else {
        ck.reset();
      }
      return *this;
    }
    Frontier(Frontier&&) = default;
    Frontier& operator=(Frontier&&) = default;

    bool chunked() const { return ck != nullptr; }
    int size() const { return sz; }
    bool empty() const { return sz == 0; }
    void clear() {
      v.clear();
      ck.reset();
      sz = 0;
    }
    int get(int i) const {
      if (!ck) return v[i];
      return get_ch(i);
    }
    [[gnu::noinline]] int get_ch(int i) const {
      int lo = 0, hi = (int)ck->csz.size() - 1;
      while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (ck->pref[mid + 1] <= i)
          lo = mid + 1;
        else
          hi = mid;
      }
      return ck->ch[lo][i - ck->pref[lo]];
    }
    // y 以下の要素の数
    int count_le(int y) const {
      if (!ck) return ub_count_p(v.data(), sz, y);
      return count_le_ch(y);
    }
    [[gnu::noinline]] int count_le_ch(int y) const {
      const auto& ch = ck->ch;
      const auto& csz = ck->csz;
      const auto& pref = ck->pref;
      const int nc = (int)ch.size();
      if (nc == 0) return 0;
      int lo = 0, hi = nc - 1;
      while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (ch[mid][csz[mid] - 1] <= y)
          lo = mid + 1;
        else
          hi = mid;
      }
      const int c = lo;
      if (ch[c][csz[c] - 1] <= y) return sz;
      return pref[c] + ub_count_p(ch[c].data(), csz[c], y);
    }
    // y より小さい要素の数
    int count_lt(int y) const {
      if (!ck) return ub_count_lt_p(v.data(), sz, y);
      return count_lt_ch(y);
    }
    [[gnu::noinline]] int count_lt_ch(int y) const {
      const auto& ch = ck->ch;
      const auto& csz = ck->csz;
      const auto& pref = ck->pref;
      const int nc = (int)ch.size();
      if (nc == 0) return 0;
      int lo = 0, hi = nc - 1;
      while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (ch[mid][csz[mid] - 1] < y)
          lo = mid + 1;
        else
          hi = mid;
      }
      const int c = lo;
      if (ch[c][csz[c] - 1] < y) return sz;
      return pref[c] + ub_count_lt_p(ch[c].data(), csz[c], y);
    }
    // y 以下の要素の数が [lo, hi] にあると分かっているとき、その範囲だけを探す。
    int count_le_bnd(int y, int lo, int hi) const {
      if (!ck) return ub_count_p_bnd(v.data(), lo, hi, y);
      return count_le_ch_bnd(y, lo, hi);
    }
    [[gnu::noinline]] int count_le_ch_bnd(int y, int lo, int hi) const {
      if (lo >= hi) return lo;
      const auto& ch = ck->ch;
      const auto& csz = ck->csz;
      const auto& pref = ck->pref;
      const int nc = (int)csz.size();
      int a = 0, b = nc - 1;
      while (a < b) {
        const int mid = (a + b) >> 1;
        if (pref[mid + 1] <= lo)
          a = mid + 1;
        else
          b = mid;
      }
      const int cl = a;
      a = cl, b = nc - 1;
      while (a < b) {
        const int mid = (a + b) >> 1;
        if (pref[mid + 1] <= hi - 1)
          a = mid + 1;
        else
          b = mid;
      }
      const int chh = a;
      if (ch[chh][csz[chh] - 1] <= y) return hi;
      int c0 = cl, c1 = chh;
      while (c0 < c1) {
        const int mid = (c0 + c1) >> 1;
        if (ch[mid][csz[mid] - 1] <= y)
          c0 = mid + 1;
        else
          c1 = mid;
      }
      const int c = c0;
      const int olo = c == cl ? lo - pref[cl] : 0;
      const int ohi = c == chh ? hi - pref[chh] : csz[c];
      return pref[c] + ub_count_p_bnd(ch[c].data(), olo, ohi, y);
    }
    // 平坦な列から塊の並びへ移す。
    [[gnu::noinline]] void to_chunks() {
      assert(!ck);
      ck = std::make_unique<Chunks>();
      const int take0 = CAP / 2;
      for (int i = 0; i < sz; i += take0) {
        const int take = sz - i < take0 ? sz - i : take0;
        ck->ch.emplace_back();
        memcpy(ck->ch.back().data(), v.data() + i, (size_t)take * sizeof(int));
        ck->csz.push_back(take);
        ck->pref.push_back(i);
      }
      v.clear();
    }
    // 塊の並びから平坦な列へ移す。
    [[gnu::noinline]] void to_flat() {
      assert(ck);
      v.clear();
      v.reserve(sz);
      for (size_t c = 0; c < ck->ch.size(); ++c) v.insert(v.end(), ck->ch[c].data(), ck->ch[c].data() + ck->csz[c]);
      ck.reset();
    }
    // compute_output の最後で、TH を超えた出力を塊の並びにする。
    void normalize() {
      if (!ck && sz > TH) to_chunks();
    }
    [[gnu::noinline]] void split_chunk(int c) {
      auto& ch = ck->ch;
      auto& csz = ck->csz;
      auto& pref = ck->pref;
      const int s = csz[c];
      const int half = s >> 1;
      std::array<int, CAP + 1> nb;
      for (int k = 0; k < s - half; ++k) nb[k] = ch[c][half + k];
      csz[c] = half;
      ch.insert(ch.begin() + c + 1, nb);
      csz.insert(csz.begin() + c + 1, s - half);
      pref.insert(pref.begin() + c + 1, pref[c] + half);
      for (int k = c + 2; k < (int)pref.size(); ++k) pref[k] = pref[k - 1] + csz[k - 1];
    }
    void insert_val(int y) {
      if (!ck) [[likely]] {
        const int pos = ub_count_lt_p(v.data(), sz, y);
        assert(pos == sz || v[pos] != y);
        v.insert(v.begin() + pos, y);
        ++sz;
        if (sz > TH) [[unlikely]] to_chunks();
        return;
      }
      insert_val_ch(y);
    }
    [[gnu::noinline]] void insert_val_ch(int y) {
      auto& ch = ck->ch;
      auto& csz = ck->csz;
      auto& pref = ck->pref;
      if (ch.empty()) {
        ch.emplace_back();
        csz.push_back(0);
        pref.push_back(0);
      }
      const int nc = (int)ch.size();
      int lo = 0, hi = nc - 1;
      while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (ch[mid][csz[mid] - 1] < y)
          lo = mid + 1;
        else
          hi = mid;
      }
      const int c = lo;
      const int s = csz[c];
      const int pos = ub_count_lt_p(ch[c].data(), s, y);
      assert(pos == s || ch[c][pos] != y);
      for (int k = s; k > pos; --k) ch[c][k] = ch[c][k - 1];
      ch[c][pos] = y;
      csz[c] = s + 1;
      for (int k = c + 1; k < nc; ++k) ++pref[k];
      ++sz;
      if (csz[c] > CAP) split_chunk(c);
    }
    void erase_val(int y) {
      if (!ck) [[likely]] {
        const int pos = ub_count_lt_p(v.data(), sz, y);
        assert(pos < sz && v[pos] == y);
        v.erase(v.begin() + pos);
        --sz;
        return;
      }
      erase_val_ch(y);
    }
    [[gnu::noinline]] void erase_val_ch(int y) {
      auto& ch = ck->ch;
      auto& csz = ck->csz;
      auto& pref = ck->pref;
      const int nc = (int)ch.size();
      int lo = 0, hi = nc - 1;
      while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (ch[mid][csz[mid] - 1] < y)
          lo = mid + 1;
        else
          hi = mid;
      }
      const int c = lo;
      const int s = csz[c];
      const int pos = ub_count_lt_p(ch[c].data(), s, y);
      assert(pos < s && ch[c][pos] == y);
      for (int k = pos; k + 1 < s; ++k) ch[c][k] = ch[c][k + 1];
      csz[c] = s - 1;
      for (int k = c + 1; k < nc; ++k) --pref[k];
      --sz;
      if (csz[c] == 0) {
        ch.erase(ch.begin() + c);
        csz.erase(csz.begin() + c);
        pref.erase(pref.begin() + c);
      } else if (sz < TH / 2) {
        // 大きく縮んだら平坦な列へ戻す (境目での行き来を避けるため、TH の半分を下回ったとき)。
        to_flat();
      }
    }
    void push_back(int y) {
      if (!ck) {
        v.push_back(y);
        ++sz;
        return;
      }
      if (ck->ch.empty() || ck->csz.back() == CAP) {
        ck->ch.emplace_back();
        ck->csz.push_back(0);
        ck->pref.push_back(sz);
      }
      ck->ch.back()[ck->csz.back()++] = y;
      ++sz;
    }
    void append_flat(const int* p, int n) {
      if (!ck) {
        v.insert(v.end(), p, p + n);
        sz += n;
        return;
      }
      while (n > 0) {
        if (ck->ch.empty() || ck->csz.back() == CAP) {
          ck->ch.emplace_back();
          ck->csz.push_back(0);
          ck->pref.push_back(sz);
        }
        const int room = CAP - ck->csz.back();
        const int take = n < room ? n : room;
        memcpy(ck->ch.back().data() + ck->csz.back(), p, (size_t)take * sizeof(int));
        ck->csz.back() += take;
        sz += take;
        p += take;
        n -= take;
      }
    }
    // 添字 [l, r) の要素を後ろに足す。
    void append_range(const Frontier& src, int l, int r) {
      if (l >= r) return;
      if (!src.ck) {
        append_flat(src.v.data() + l, r - l);
        return;
      }
      int c = 0;
      {
        int lo = 0, hi = (int)src.ck->csz.size() - 1;
        while (lo < hi) {
          const int mid = (lo + hi) >> 1;
          if (src.ck->pref[mid + 1] <= l)
            lo = mid + 1;
          else
            hi = mid;
        }
        c = lo;
      }
      int off = l - src.ck->pref[c];
      while (l < r) {
        int take = src.ck->csz[c] - off;
        if (l + take > r) take = r - l;
        append_flat(src.ck->ch[c].data() + off, take);
        l += take;
        ++c;
        off = 0;
      }
    }
    // 位置 i から始まる、連続して並んでいる範囲を返す。
    void piece(int i, const int*& p, int& len) const {
      if (!ck) {
        p = v.data() + i;
        len = sz - i;
        return;
      }
      int lo = 0, hi = (int)ck->csz.size() - 1;
      while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (ck->pref[mid + 1] <= i)
          lo = mid + 1;
        else
          hi = mid;
      }
      const int off = i - ck->pref[lo];
      p = ck->ch[lo].data() + off;
      len = ck->csz[lo] - off;
    }
    // 先頭から lim 個の範囲 [0, lim) で、pred(値, 位置 + 1) が初めて真になる要素を返す
    // (pred は単調)。無ければ false。
    template <class Pred>
    bool find_first_lim(Pred&& pred, int lim, int& val) const {
      if (lim <= 0) return false;
      if (!ck) {
        if (!pred(v[lim - 1], lim)) return false;
        int lo = 0, hi = lim - 1;
        while (lo < hi) {
          const int mid = (lo + hi) >> 1;
          if (pred(v[mid], mid + 1))
            hi = mid;
          else
            lo = mid + 1;
        }
        val = v[lo];
        return true;
      }
      const auto& ch = ck->ch;
      const auto& csz = ck->csz;
      const auto& pref = ck->pref;
      const int nc = (int)csz.size();
      int lo = 0, hi = nc - 1;
      while (lo < hi) {
        const int mid = (lo + hi) >> 1;
        if (pref[mid + 1] <= lim - 1)
          lo = mid + 1;
        else
          hi = mid;
      }
      const int lastc = lo;
      const int lastoff = lim - pref[lastc];
      if (!pred(ch[lastc][lastoff - 1], lim)) return false;
      int l1 = 0, h1 = lastc;
      while (l1 < h1) {
        const int mid = (l1 + h1) >> 1;
        const int last = csz[mid] - 1;
        if (pred(ch[mid][last], pref[mid] + csz[mid]))
          h1 = mid;
        else
          l1 = mid + 1;
      }
      const int c = l1;
      int l2 = 0, h2 = (c == lastc ? lastoff : csz[c]) - 1;
      while (l2 < h2) {
        const int mid = (l2 + h2) >> 1;
        if (pred(ch[c][mid], pref[c] + mid + 1))
          h2 = mid;
        else
          l2 = mid + 1;
      }
      val = ch[c][l2];
      return true;
    }
  };
  struct Block {
    std::vector<int> w;     // ブロックの値の列
    std::vector<int> ks;    // 値の種類 (昇順、重複なし)
    int m = 0;              // ks.size()
    std::vector<int> L;     // 静的 profile の表。L[i * m + t] = L_i(k_t) (i <= t)
    std::vector<int> prof;  // 正規化した木の内部節の profile。(内部節の数) * m
    int root = -1;          // 正規化した木の根。負なら葉
    Frontier out;   // 出力の frontier (山の頂上、昇順)
    std::vector<int> idx;   // 各位置の値の ks での順位 (w と同じ長さ)
    std::vector<int> cnt;   // 各キーの出現数 (ks と同じ長さ)
  };

  // 昇順の配列 p[0..n) で p[i] <= y の要素の数 (std::upper_bound と同じ)。分岐を予測に頼らない形。
  [[gnu::always_inline]] static int ub_count_p(const int* __restrict p, int n, int y) {
    int lo = 0, len = n;
    while (len > 0) {
      const int half = len >> 1;
      const int mid = lo + half;
      const bool le = p[mid] <= y;
      lo = le ? mid + 1 : lo;
      len = le ? len - half - 1 : half;
    }
    return lo;
  }
  // y 以下の要素の数が [lo, hi] にあると分かっているとき、その範囲だけを探す。
  [[gnu::always_inline]] static int ub_count_p_bnd(const int* __restrict p, int lo, int hi, int y) {
    int len = hi - lo;
    int off = 0;
    const int* __restrict q = p + lo;
    while (len > 0) {
      const int half = len >> 1;
      const int mid = off + half;
      const bool le = q[mid] <= y;
      off = le ? mid + 1 : off;
      len = le ? len - half - 1 : half;
    }
    return lo + off;
  }
  [[gnu::always_inline]] static int ub_count_lt_p(const int* __restrict p, int n, int y) {
    int lo = 0, len = n;
    while (len > 0) {
      const int half = len >> 1;
      const int mid = lo + half;
      const bool lt = p[mid] < y;
      lo = lt ? mid + 1 : lo;
      len = lt ? len - half - 1 : half;
    }
    return lo;
  }
  [[gnu::always_inline]] static int ub_count_lt(const std::vector<int>& a, int y) {
    return ub_count_lt_p(a.data(), (int)a.size(), y);
  }
  int cap_, len_, ans_;
  int base_, limit_;
  std::vector<Block> blocks_;

  // 挿入の位置を、境界は左のブロックに寄せて選ぶ。ブロックの添字を返し、off に中での位置を入れる。
  int locate_insert(int pos, int& off) const {
    for (int i = 0; i < (int)blocks_.size(); ++i) {
      const int sz = (int)blocks_[i].w.size();
      if (pos <= sz) {
        off = pos;
        return i;
      }
      pos -= sz;
    }
    assert(false);
    off = 0;
    return (int)blocks_.size() - 1;
  }
  // 削除・置換の位置を選ぶ。境界は次のブロックへ送る。
  int locate_rank(int pos, int& off) const {
    for (int i = 0; i < (int)blocks_.size(); ++i) {
      const int sz = (int)blocks_[i].w.size();
      if (pos < sz) {
        off = pos;
        return i;
      }
      pos -= sz;
    }
    assert(false);
    off = 0;
    return (int)blocks_.size() - 1;
  }
  void update_ans() { ans_ = blocks_.empty() ? 0 : (int)blocks_.back().out.size(); }

  using u128 = unsigned __int128;

  // m <= 64 * W のときの 128 bit を超える版 (W = 3, 4)。行のしきい値を W 語のビット列でまとめて進める。
  template <int W>
  static void build_static_words(Block& b, int d, int m) {
    constexpr int MAXM = 64 * W;
    uint64_t le[MAXM][W];
    for (int c = 0; c < m; ++c) {
      const int cw = c >> 6, cb = c & 63;
      const uint64_t last = cb == 63 ? ~0ULL : ((1ULL << (cb + 1)) - 1);
      for (int k = 0; k < W; ++k) le[c][k] = k < cw ? ~0ULL : (k == cw ? last : 0);
    }
    uint64_t M[MAXM][W];
    std::memset(M, 0, sizeof(uint64_t) * (size_t)m * W);
    int hi = -1;  // t > hi では M[t] は 0
    for (int j = 0; j < d; ++j) {
      const int c = b.idx[j];
      uint64_t active[W];
      uint64_t any = 0;
      for (int k = 0; k < W; ++k) {
        active[k] = le[c][k] & ~M[c][k];
        any |= active[k];
      }
      for (int t = c + 1; t <= hi && any; ++t) {
        uint64_t a2 = 0;
        for (int k = 0; k < W; ++k) {
          const uint64_t hit = active[k] & M[t][k];
          M[t][k] ^= hit;
          active[k] ^= hit;
          a2 |= active[k];
        }
        any = a2;
      }
      for (int k = 0; k < W; ++k) M[c][k] |= le[c][k];
      if (c > hi) hi = c;
    }
    uint64_t rowbits[MAXM][W];
    std::memset(rowbits, 0, sizeof(uint64_t) * (size_t)m * W);
    for (int t = 0; t < m; ++t) {
      const int tw = t >> 6, tb = t & 63;
      const uint64_t bt = 1ULL << tb;
      for (int k = 0; k < W; ++k) {
        uint64_t x = M[t][k];
        while (x) {
          rowbits[(k << 6) + __builtin_ctzll(x)][tw] |= bt;
          x &= x - 1;
        }
      }
    }
    for (int i = 0; i < m; ++i) {
      int* __restrict row = b.L.data() + (size_t)i * m;
      int cnt = 0;
      const int w0 = i >> 6, b0 = i & 63;
      int t = i;
      for (int k = w0; k < W; ++k) {
        uint64_t x = rowbits[i][k];
        const int tmax = (k + 1) << 6 < m ? (k + 1) << 6 : m;
        for (int u = (k == w0 ? b0 : 0); t < tmax; ++t, ++u) {
          cnt += (int)((x >> u) & 1ULL);
          row[t] = cnt;
        }
      }
    }
  }

  // ブロックの値の列 w から、キー ks、m、各位置の順位 idx、キーの出現数 cnt を作る。
  // ブロックを割ったときの作り直しで使う。ふだんの編集では meta_insert などで差分だけ直す。
  static void build_meta(Block& b) {
    const int d = (int)b.w.size();
    b.ks.assign(b.w.begin(), b.w.end());
    std::sort(b.ks.begin(), b.ks.end());
    b.ks.erase(std::unique(b.ks.begin(), b.ks.end()), b.ks.end());
    const int m = (int)b.ks.size();
    b.m = m;
    b.idx.resize(d);
    b.cnt.assign(m, 0);
    if (m == 0) return;
    const int* __restrict ksp = b.ks.data();
    int* __restrict idxp = b.idx.data();
    int* __restrict cntp = b.cnt.data();
    for (int i = 0; i < d; ++i) {
      const int r = ub_count_lt_p(ksp, m, b.w[i]);
      idxp[i] = r;
      ++cntp[r];
    }
  }
  // w[off] に x を足したときの ks, idx, cnt の更新 (w の挿入の前に呼ぶ)。
  static void meta_insert(Block& b, int off, int x) {
    const int m = b.m;
    const int r = ub_count_lt_p(b.ks.data(), m, x);
    if (r == m || b.ks[r] != x) {
      vec_insert(b.ks, r, x);
      vec_insert(b.cnt, r, 0);
      for (int& v : b.idx)
        if (v >= r) ++v;
      b.m = m + 1;
    }
    vec_insert(b.idx, off, r);
    ++b.cnt[r];
  }
  // w[off] を消したときの ks, idx, cnt の更新 (w の削除の前に呼ぶ)。
  static void meta_erase(Block& b, int off) {
    const int r = b.idx[off];
    vec_erase(b.idx, off);
    if (--b.cnt[r] == 0) {
      vec_erase(b.ks, r);
      vec_erase(b.cnt, r);
      for (int& v : b.idx)
        if (v > r) --v;
      --b.m;
    }
  }
  // w[off] を x に置き換えたときの ks, idx, cnt の更新 (w の置換の前に呼ぶ)。
  static void meta_replace(Block& b, int off, int x) {
    const int oldr = b.idx[off];
    if (--b.cnt[oldr] == 0) {
      vec_erase(b.ks, oldr);
      vec_erase(b.cnt, oldr);
      for (int j = 0; j < (int)b.idx.size(); ++j)
        if (j != off && b.idx[j] > oldr) --b.idx[j];
      --b.m;
    }
    const int m = b.m;
    const int r = ub_count_lt_p(b.ks.data(), m, x);
    if (r == m || b.ks[r] != x) {
      vec_insert(b.ks, r, x);
      vec_insert(b.cnt, r, 0);
      for (int j = 0; j < (int)b.idx.size(); ++j)
        if (j != off && b.idx[j] >= r) ++b.idx[j];
      b.m = m + 1;
    }
    b.idx[off] = r;
    ++b.cnt[r];
  }

  // 値の列から静的 profile L を作る。L_i(y) は、値が [k_i, y] の部分列の LIS の長さ。
  // m <= 64 のときは 64 bit、m <= 128 のときは 128 bit の列で、行 (キーのしきい値) をまとめて進める。
  // M[t] の第 i bit は、行 i (値が k_i 以上の要素だけの列) の山の頂上に k_t があることを表す。
  // 位置の値 c を 1 つ読むと、行 0..c のうち c をまだ頂上に持たない行それぞれで、
  // c より大きい最小の頂上 t を探して消し、c を足す。t を c+1 から昇順に見れば、
  // まだ t に会っていない行の集合 (active) と M[t] の積が、その t を消す行になる。
  // ks, idx は直前の編集で更新されているものとして読む。
  static void build_static(Block& b) {
    const int d = (int)b.w.size();
    const int m = b.m;
    if (m == 0) {
      b.L.clear();
      return;
    }
    b.L.resize((size_t)m * m);
    if (m <= 64) {
      // 128 bit の版と同じ計算を、1 語 (64 bit) で行う。
      uint64_t M[64];
      for (int t = 0; t < m; ++t) M[t] = 0;
      int hi = -1;  // t > hi では M[t] は 0
      for (int j = 0; j < d; ++j) {
        const int c = b.idx[j];
        const uint64_t mask = c >= 63 ? ~0ULL : ((1ULL << (c + 1)) - 1);
        uint64_t active = mask & ~M[c];
        for (int t = c + 1; t <= hi && active; ++t) {
          const uint64_t hit = active & M[t];
          M[t] ^= hit;
          active ^= hit;
        }
        M[c] |= mask;
        if (c > hi) hi = c;
      }
      // 行 i は M[t] の第 i bit が立つ t を昇順に見て、そこまでの頂上の数を L に書く。
      // 4 行ずつ並べて書き、M[t] の読み出しとループの回数を 4 分の 1 にする。
      int i = 0;
      for (; i + 3 < m; i += 4) {
        int* __restrict row = b.L.data() + (size_t)i * m;
        int c0 = (int)((M[i] >> i) & 1ULL);
        row[i] = c0;
        int c1 = 0, c2 = 0, c3 = 0;
        for (int t = i + 1; t < m; ++t) {
          const uint64_t w = M[t] >> i;
          c0 += (int)(w & 1ULL);
          row[t] = c0;
          c1 += (int)((w >> 1) & 1ULL);
          row[m + t] = c1;
          c2 += (int)((w >> 2) & 1ULL);
          row[2 * m + t] = c2;
          c3 += (int)((w >> 3) & 1ULL);
          row[3 * m + t] = c3;
        }
      }
      for (; i < m; i += 2) {
        if (i + 1 < m) {
          int* __restrict row0 = b.L.data() + (size_t)i * m;
          int* __restrict row1 = row0 + m;
          int c0 = (int)((M[i] >> i) & 1ULL);
          row0[i] = c0;
          int c1 = 0;
          for (int t = i + 1; t < m; ++t) {
            const uint64_t w = M[t] >> i;
            c0 += (int)(w & 1ULL);
            row0[t] = c0;
            c1 += (int)((w >> 1) & 1ULL);
            row1[t] = c1;
          }
        } else {
          int* __restrict row = b.L.data() + (size_t)i * m;
          int cnt = 0;
          for (int t = i; t < m; ++t) {
            cnt += (int)((M[t] >> i) & 1ULL);
            row[t] = cnt;
          }
        }
      }
    } else if (m <= 128) {
      u128 M[128];
      for (int t = 0; t < m; ++t) M[t] = 0;
      int hi = -1;  // t > hi では M[t] は 0
      for (int j = 0; j < d; ++j) {
        const int c = b.idx[j];
        const u128 mask = c >= 127 ? ~(u128)0 : (((u128)1 << (c + 1)) - 1);
        u128 active = mask & ~M[c];
        for (int t = c + 1; t <= hi && active; ++t) {
          const u128 hit = active & M[t];
          M[t] ^= hit;
          active ^= hit;
        }
        M[c] |= mask;
        if (c > hi) hi = c;
      }
      // 行 i は M[t] の第 i bit が立つ t を昇順に見て、そこまでの頂上の数を L に書く。
      // 4 行ずつ並べて書き、M[t] の読み出しとループの回数を 4 分の 1 にする。
      int i = 0;
      for (; i + 3 < 64; i += 4) {
        int* __restrict row = b.L.data() + (size_t)i * m;
        int c0 = (int)(((uint64_t)M[i] >> i) & 1ULL);
        row[i] = c0;
        int c1 = 0, c2 = 0, c3 = 0;
        for (int t = i + 1; t < m; ++t) {
          const uint64_t w = (uint64_t)M[t] >> i;
          c0 += (int)(w & 1ULL);
          row[t] = c0;
          c1 += (int)((w >> 1) & 1ULL);
          row[m + t] = c1;
          c2 += (int)((w >> 2) & 1ULL);
          row[2 * m + t] = c2;
          c3 += (int)((w >> 3) & 1ULL);
          row[3 * m + t] = c3;
        }
      }
      for (; i + 3 < m; i += 4) {
        const int sh = i - 64;
        int* __restrict row = b.L.data() + (size_t)i * m;
        int c0 = (int)(((uint64_t)(M[i] >> 64) >> sh) & 1ULL);
        row[i] = c0;
        int c1 = 0, c2 = 0, c3 = 0;
        for (int t = i + 1; t < m; ++t) {
          const uint64_t w = (uint64_t)(M[t] >> 64) >> sh;
          c0 += (int)(w & 1ULL);
          row[t] = c0;
          c1 += (int)((w >> 1) & 1ULL);
          row[m + t] = c1;
          c2 += (int)((w >> 2) & 1ULL);
          row[2 * m + t] = c2;
          c3 += (int)((w >> 3) & 1ULL);
          row[3 * m + t] = c3;
        }
      }
      if (i + 1 < m) {
        const int sh = i - 64;
        int* __restrict row0 = b.L.data() + (size_t)i * m;
        int c0 = (int)(((uint64_t)(M[i] >> 64) >> sh) & 1ULL);
        row0[i] = c0;
        int c1 = 0;
        for (int t = i + 1; t < m; ++t) {
          const uint64_t w = (uint64_t)(M[t] >> 64) >> sh;
          c0 += (int)(w & 1ULL);
          row0[t] = c0;
          c1 += (int)((w >> 1) & 1ULL);
          row0[m + t] = c1;
        }
        i += 2;
      }
      if (i < m) {
        const int sh = i - 64;
        int* __restrict row = b.L.data() + (size_t)i * m;
        int cnt = 0;
        for (int t = i; t < m; ++t) {
          cnt += (int)(((uint64_t)(M[t] >> 64) >> sh) & 1ULL);
          row[t] = cnt;
        }
      }
    } else if (m <= 192) {
      build_static_words<3>(b, d, m);
    } else if (m <= 256) {
      build_static_words<4>(b, d, m);
    } else {
      const int W = (m + 63) >> 6;
      std::vector<uint64_t> bits(W);
      for (int i = 0; i < m; ++i) {
        std::fill(bits.begin(), bits.end(), 0);
        for (int c : b.idx) {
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

  // p[0..n) の pos に y を入れる (領域は n+1 以上ある)。後ろから 4 個ずつ写す。
  [[gnu::always_inline]] static void insert_shift(int* __restrict p, int n, int pos, int y) {
    int k = n;
    while (k - 4 >= pos) {
      k -= 4;
      uint64_t a, b;
      std::memcpy(&a, p + k, 8);
      std::memcpy(&b, p + k + 2, 8);
      std::memcpy(p + k + 1, &a, 8);
      std::memcpy(p + k + 3, &b, 8);
    }
    for (; k > pos; --k) p[k] = p[k - 1];
    p[pos] = y;
  }
  // p[0..n) の pos を消して pos+1..n-1 を前に寄せる。前から 4 個ずつ写す。
  [[gnu::always_inline]] static void erase_shift(int* __restrict p, int n, int pos) {
    int k = pos;
    while (k + 4 < n) {
      uint64_t a, b;
      std::memcpy(&a, p + k + 1, 8);
      std::memcpy(&b, p + k + 3, 8);
      std::memcpy(p + k, &a, 8);
      std::memcpy(p + k + 2, &b, 8);
      k += 4;
    }
    for (; k < n - 1; ++k) p[k] = p[k + 1];
  }
  [[gnu::always_inline]] static void vec_insert(std::vector<int>& v, int pos, int x) {
    const int n = (int)v.size();
    if (n == (int)v.capacity()) v.reserve(n < 8 ? 16 : n * 2);
    v.resize((size_t)n + 1);
    insert_shift(v.data(), n, pos, x);
  }
  [[gnu::always_inline]] static void vec_erase(std::vector<int>& v, int pos) {
    erase_shift(v.data(), (int)v.size(), pos);
    v.pop_back();
  }
  // 小さい範囲の int の写し。短い範囲で libc の memcpy を呼ぶ費用を避け、8 個か 4 個ずつ写す。
  [[gnu::always_inline]] static void copy_ints(int* __restrict d, const int* __restrict s, int n) {
    int k = 0;
    for (; k + 8 <= n; k += 8) {
      unsigned __int128 a, b;
      std::memcpy(&a, s + k, 16);
      std::memcpy(&b, s + k + 4, 16);
      std::memcpy(d + k, &a, 16);
      std::memcpy(d + k + 4, &b, 16);
    }
    for (; k + 4 <= n; k += 4) {
      uint64_t x0, x1;
      std::memcpy(&x0, s + k, 8);
      std::memcpy(&x1, s + k + 2, 8);
      std::memcpy(d + k, &x0, 8);
      std::memcpy(d + k + 2, &x1, 8);
    }
    for (; k < n; ++k) d[k] = s[k];
  }

  // 節の profile の配列の先頭。葉 (id < 0) は静的 profile の行 L[row]。
  static const int* node_ptr(const Block& b, int id) {
    if (id < 0) return b.L.data() + (size_t)(-id - 1) * b.m;
    return b.prof.data() + (size_t)id * b.m;
  }

  // 節 [l, p) と [p, r) から [l, r) の正規化した profile を計算する。
  // E_{l,r}(y) = max(0, max_{l <= j < r, k_j <= y} (a_j - a_l + L_j(y))) で、a_j = |{z in T : z < k_j}|。
  // shift = a_p - a_l。左の子が区間の前半 (t < p)、右の子が後半 (t >= p) を受け持つ。
  static void recompute_node(Block& b, int id, int l, int p, int li, int ri, int shift) {
    int* __restrict dst = b.prof.data() + (size_t)id * b.m;
    const int* __restrict lp = node_ptr(b, li);
    const int* __restrict rp = node_ptr(b, ri);
    const int m = b.m;
    // この節の左端 l より左の t は祖先から読まれないので、l..p だけを写す。
    copy_ints(dst + l, lp + l, p - l);
    for (int t = p; t < m; ++t) {
      const int rv = rp[t] + shift;
      dst[t] = lp[t] > rv ? lp[t] : rv;
    }
  }

  // a_l は節の左端 l での |{z in T : z < k_l}|。右の子へは、この節で求めた a_p を渡す。
  // 内部節の番号は木の形だけで決まる (後順に base から振る)。葉は -(row + 1)。
  // 節 [l, r) の根は base + (r - l) - 2、左の子は base + (p - l) - 2、右の子は base + (r - l) - 3。
  // a_r は節の右端 r での |{z in T : z < k}| (r == m では |T|)。平坦な T では a_p を [a_l, a_r) で探す。
  template <bool CH>
  static void build_node(Block& b, int l, int r, int base, const Frontier& T, int a_l, int a_r) {
    if (r - l == 1) return;
    const int p = l + (r - l) / 2;
    const int a_p = CH ? T.count_lt_ch(b.ks[p]) : a_l + ub_count_lt_p(T.v.data() + a_l, a_r - a_l, b.ks[p]);
    build_node<CH>(b, l, p, base, T, a_l, a_p);
    build_node<CH>(b, p, r, base + (p - l - 1), T, a_p, a_r);
    const int li = p - l == 1 ? -(l + 1) : base + (p - l) - 2;
    const int ri = r - p == 1 ? -(p + 1) : base + (r - l) - 3;
    recompute_node(b, base + (r - l) - 2, l, p, li, ri, a_p - a_l);
  }

  template <bool CH>
  static void repair_node(Block& b, int base, int l, int r, int c, const Frontier& T, int a_l) {
    if (c <= l || c >= r) return;
    const int p = l + (r - l) / 2;
    const int a_p = CH ? T.count_lt_ch(b.ks[p]) : ub_count_lt_p(T.v.data(), T.sz, b.ks[p]);
    if (c < p) {
      repair_node<CH>(b, base, l, p, c, T, a_l);
    } else if (c > p) {
      repair_node<CH>(b, base + (p - l - 1), p, r, c, T, a_p);
    }
    const int li = p - l == 1 ? -(l + 1) : base + (p - l) - 2;
    const int ri = r - p == 1 ? -(p + 1) : base + (r - l) - 3;
    recompute_node(b, base + (r - l) - 2, l, p, li, ri, a_p - a_l);
  }

  static int query_root(const Block& b, int t) { return node_ptr(b, b.root)[t]; }

  // 入力 T からブロックの出力の frontier を求める。
  // R_out(y) = max(R_T(y), a_0 + E_{0,m}(y)) (y >= k_0)、y < k_0 では R_T(y) だけ。
  // T が長いときはキーごとに区切り、T の飛ばす範囲を 2 分探索して残りをまとめて写す。
  static Frontier compute_output(const Block& b, const Frontier& T) {
    return T.chunked() ? compute_output_chunk(b, T) : compute_output_flat(b, T);
  }

  // 入力 T が平坦な列のとき。
  static Frontier compute_output_flat(const Block& b, const Frontier& T) {
    const int m = b.m;
    if (m == 0) return T;
    const std::vector<int>& ks = b.ks;
    const int* __restrict rootp = node_ptr(b, b.root);
    const int* __restrict ksp = ks.data();
    const int* __restrict tp = T.v.data();
    const int tn = T.sz;
    const int a0 = ub_count_lt_p(tp, tn, ksp[0]);
    Frontier out;
    out.v.reserve((size_t)tn + (size_t)m);
    if (tn > 8 * m + 64) {
      out.v.insert(out.v.end(), tp, tp + a0);
      int prev = a0;
      int a = a0;  // |{z in T : z < k_r}|
      for (int r = 0; r < m; ++r) {
        const int bcnt = a + (a < tn && tp[a] == ksp[r] ? 1 : 0);  // |{z in T : z <= k_r}|
        const int Mr = a0 + rootp[r];
        // キーは昇順なので、前のキーまでの要素 (a 個) は数え直さない。
        const int nexta = r + 1 < m ? ub_count_lt_p(tp + a, tn - a, ksp[r + 1]) + a : tn;
        const int cur = bcnt > Mr ? bcnt : Mr;
        if (cur > prev) out.v.push_back(ksp[r]);
        if (cur > prev) prev = cur;
        const int start = bcnt > Mr ? bcnt : Mr;  // 頂上になる T の要素は p >= Mr
        if (start < nexta) {
          out.v.insert(out.v.end(), tp + start, tp + nexta);
          prev = nexta;
        } else {
          prev = nexta > Mr ? nexta : Mr;
        }
        a = nexta;
      }
    } else {
      int ti = 0;
      int ki = 0;
      int prev = 0;
      int curM = 0;
      while (ti < tn || ki < m) {
        int y;
        if (ki < m && (ti == tn || ksp[ki] <= tp[ti]))
          y = ksp[ki];
        else
          y = tp[ti];
        if (ti < tn && tp[ti] == y) ++ti;
        if (ki < m && ksp[ki] == y) {
          ++ki;
          curM = a0 + rootp[ki - 1];
        }
        const int rT = ti;
        const int cur = rT > curM ? rT : curM;
        if (cur > prev) {
          out.v.push_back(y);
          prev = cur;
        }
      }
    }
    out.sz = (int)out.v.size();
    out.normalize();
    return out;
  }

  // 入力 T が塊の並びのとき。
  static Frontier compute_output_chunk(const Block& b, const Frontier& T) {
    const int m = b.m;
    if (m == 0) return T;
    const std::vector<int>& ks = b.ks;
    const int* __restrict rootp = node_ptr(b, b.root);
    const int* __restrict ksp = ks.data();
    const int a0 = T.count_lt_ch(ks[0]);
    const int tn = T.size();
    Frontier out;
    out.to_chunks();
    if (tn > 8 * m + 64) {
      out.append_range(T, 0, a0);
      int prev = a0;
      int a = a0;  // |{z in T : z < k_r}|
      for (int r = 0; r < m; ++r) {
        const int bcnt = a + (a < tn && T.get(a) == ksp[r] ? 1 : 0);  // |{z in T : z <= k_r}|
        const int Mr = a0 + rootp[r];
        const int nexta = r + 1 < m ? T.count_lt(ksp[r + 1]) : tn;
        const int cur = bcnt > Mr ? bcnt : Mr;
        if (cur > prev) out.push_back(ksp[r]);
        if (cur > prev) prev = cur;
        const int start = bcnt > Mr ? bcnt : Mr;  // 頂上になる T の要素は p >= Mr
        if (start < nexta) {
          out.append_range(T, start, nexta);
          prev = nexta;
        } else {
          prev = nexta > Mr ? nexta : Mr;
        }
        a = nexta;
      }
      return out;
    }
    int ti = 0;
    int tc = 0, toff = 0;
    int ki = 0;
    int prev = 0;
    int curM = 0;
    while (ti < tn || ki < m) {
      const int tval = ti < tn ? T.ck->ch[tc][toff] : 0;
      int y;
      if (ki < m && (ti == tn || ksp[ki] <= tval))
        y = ksp[ki];
      else
        y = tval;
      if (ti < tn && tval == y) {
        ++ti;
        ++toff;
        if (toff == T.ck->csz[tc]) {
          ++tc;
          toff = 0;
        }
      }
      if (ki < m && ksp[ki] == y) {
        ++ki;
        curM = a0 + rootp[ki - 1];
      }
      const int rT = ti;
      const int cur = rT > curM ? rT : curM;
      if (cur > prev) {
        out.push_back(y);
        prev = cur;
      }
    }
    return out;
  }

  // ブロックを値の列と入力 T から作り直す。
  static void rebuild(Block& b, const Frontier& T) {
    build_static(b);
    const int m = b.m;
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
      const int a0r = T.count_lt(b.ks[0]);
      b.root = m - 2;
      if (T.chunked())
        build_node<true>(b, 0, m, 0, T, a0r, T.size());
      else
        build_node<false>(b, 0, m, 0, T, a0r, T.sz);
    }
    b.out = compute_output(b, T);
  }

  // 入力が 1 要素増減したときの出力を、古い出力 b.out との食い違いから求める。
  // 食い違いがある最小のキーを返す (無ければ false)。a0 = |{z in new_input : z < k_0}|。
  // sign > 0 (新しい入力が 1 要素増えた) ときは、古い出力は新しい出力の部分集合で、
  // 増える頂上は新しい入力の頂上かブロックのキーのどちらかにある。だから ks と T だけを探す。
  // sign < 0 (1 要素減った) ときは、消える頂上が古い出力の中にあるので、out だけを探す。
  // 探している列の順位 (R(y)) は、2 分探索の位置からそのまま分かるので求め直さない。
  static bool find_changed_output(const Block& b, const Frontier& T, int a0, int& y, int sign) {
    if (!b.out.chunked() && !T.chunked()) return find_changed_output_flat(b, T.v.data(), T.sz, a0, y, sign);
    return find_changed_output_generic(b, T, a0, y, sign);
  }

  // 入力も出力も平坦な列のとき。tp は入力の列 (長さ nt)。
  // 探す列 (ks, T, out) 上の 2 分探索では、順位を引く内側の 2 分探索の範囲を、外側の両端で分かっている
  // 順位の間に狭める (どちらの列も値について昇順なので順位も単調)。評価は真偽に加えて内側の順位を返す。
  static bool find_changed_output_flat(const Block& b, const int* __restrict tp, int nt, int a0, int& y, int sign) {
    const std::vector<int>& out = b.out.v;
    const std::vector<int>& ks = b.ks;
    const int m = b.m;
    const int* __restrict rootp = node_ptr(b, b.root);
    const int* __restrict outp = out.data();
    const int* __restrict ksp = ks.data();
    const int no = (int)out.size();
    bool any = false;
    int best = 0;
    auto take = [&](int yy) {
      if (!any || yy < best) {
        best = yy;
        any = true;
      }
    };
    if (sign > 0) {
      if (m > 0) {
        // 探索は arr[i] について単調なので、両端で分かっている順位を内側の探索の範囲に使う。
        const int hi0 = m - 1;
        int ro_hi = ub_count_p(outp, no, ksp[hi0]);
        int rt_hi = -1;
        bool pr;
        {
          const int v = a0 + rootp[hi0];
          if (v > ro_hi) {
            pr = true;
          } else {
            rt_hi = ub_count_p(tp, nt, ksp[hi0]);
            pr = ro_hi != (v > rt_hi ? v : rt_hi);
          }
        }
        if (pr) {
          int lo = 0, hi = hi0;
          int ro_lo = 0, rt_lo = 0;
          int rt_hi_b = rt_hi >= 0 ? rt_hi : nt;
          while (lo < hi) {
            const int mid = (lo + hi) >> 1;
            const int yy = ksp[mid];
            const int ro = ub_count_p_bnd(outp, ro_lo, ro_hi, yy);
            const int v = a0 + rootp[mid];
            bool prm;
            int rt = -1;
            if (v > ro) {
              prm = true;
            } else {
              rt = ub_count_p_bnd(tp, rt_lo, rt_hi_b, yy);
              prm = ro != (v > rt ? v : rt);
            }
            if (prm) {
              hi = mid;
              ro_hi = ro;
              if (rt >= 0) {
                rt_hi = rt;
                rt_hi_b = rt;
              }
            } else {
              lo = mid + 1;
              ro_lo = ro;
              rt_lo = rt;
            }
          }
          take(ksp[lo]);
        }
      }
      if (nt > 0) {
        // ks の列で見つかった候補より大きい T の要素は、候補を更新できない。
        const int lim = any ? ub_count_lt_p(tp, nt, best) : nt;
        if (lim > 0) {
          const int hi0 = lim - 1;
          int ro_hi = ub_count_p(outp, no, tp[hi0]);
          int rk_hi = -1;
          bool pr;
          if (hi0 + 1 > ro_hi) {
            pr = true;
          } else {
            const int yy = tp[hi0];
            const int rk = ub_count_p(ksp, m, yy);
            rk_hi = rk;
            int rnew = hi0 + 1;
            if (rk > 0) {
              const int v = a0 + rootp[rk - 1];
              if (v > rnew) rnew = v;
            }
            pr = ro_hi != rnew;
          }
          if (pr) {
            int lo = 0, hi = hi0;
            int ro_lo = 0, rk_lo = 0;
            int rk_hi_b = rk_hi >= 0 ? rk_hi : m;
            while (lo < hi) {
              const int mid = (lo + hi) >> 1;
              const int yy = tp[mid];
              const int ro = ub_count_p_bnd(outp, ro_lo, ro_hi, yy);
              bool prm;
              int rk = -1;
              if (mid + 1 > ro) {
                prm = true;
              } else {
                rk = ub_count_p_bnd(ksp, rk_lo, rk_hi_b, yy);
                int rnew = mid + 1;
                if (rk > 0) {
                  const int v = a0 + rootp[rk - 1];
                  if (v > rnew) rnew = v;
                }
                prm = ro != rnew;
              }
              if (prm) {
                hi = mid;
                ro_hi = ro;
                if (rk >= 0) {
                  rk_hi = rk;
                  rk_hi_b = rk;
                }
              } else {
                lo = mid + 1;
                ro_lo = ro;
                rk_lo = rk;
              }
            }
            take(tp[lo]);
          }
        }
      }
    } else {
      if (no > 0) {
        const int hi0 = no - 1;
        int rk_hi = ub_count_p(ksp, m, outp[hi0]);
        int rt_hi = -1;
        bool pr;
        {
          const int v = rk_hi > 0 ? a0 + rootp[rk_hi - 1] : 0;
          const int ro_rank = hi0 + 1;
          if (v > ro_rank) {
            pr = true;
          } else if (v == ro_rank) {
            pr = false;
          } else {
            rt_hi = ub_count_p(tp, nt, outp[hi0]);
            pr = rt_hi != ro_rank;
          }
        }
        if (pr) {
          int lo = 0, hi = hi0;
          int rk_lo = 0, rt_lo = 0;
          int rt_hi_b = rt_hi >= 0 ? rt_hi : nt;
          while (lo < hi) {
            const int mid = (lo + hi) >> 1;
            const int yy = outp[mid];
            const int rk = ub_count_p_bnd(ksp, rk_lo, rk_hi, yy);
            const int v = rk > 0 ? a0 + rootp[rk - 1] : 0;
            const int ro_rank = mid + 1;
            bool prm;
            int rt = -1;
            if (v > ro_rank) {
              prm = true;
            } else if (v == ro_rank) {
              prm = false;
            } else {
              rt = ub_count_p_bnd(tp, rt_lo, rt_hi_b, yy);
              prm = rt != ro_rank;
            }
            if (prm) {
              hi = mid;
              rk_hi = rk;
              if (rt >= 0) {
                rt_hi = rt;
                rt_hi_b = rt;
              }
            } else {
              lo = mid + 1;
              rk_lo = rk;
              if (rt >= 0) rt_lo = rt;
            }
          }
          take(outp[lo]);
        }
      }
    }
    if (any) y = best;
    return any;
  }

  // 少なくとも片方が塊の並びのとき。平坦な版と同じく、外側の 2 分探索で分かっている
  // 順位の範囲に、内側の数え上げを狭める。
  static bool find_changed_output_generic(const Block& b, const Frontier& T, int a0, int& y, int sign) {
    const Frontier& out = b.out;
    const std::vector<int>& ks = b.ks;
    const int m = b.m;
    const int* __restrict rootp = node_ptr(b, b.root);
    const int* __restrict ksp = ks.data();
    const int no = out.size(), nt = T.size();
    bool any = false;
    int best = 0;
    auto take = [&](int yy) {
      if (!any || yy < best) {
        best = yy;
        any = true;
      }
    };
    if (sign > 0) {
      if (m > 0) {
        const int hi0 = m - 1;
        int ro_hi = out.count_le(ksp[hi0]);
        int rt_hi = -1;
        bool pr;
        {
          const int v = a0 + rootp[hi0];
          if (v > ro_hi) {
            pr = true;
          } else {
            rt_hi = T.count_le(ksp[hi0]);
            pr = ro_hi != (v > rt_hi ? v : rt_hi);
          }
        }
        if (pr) {
          int lo = 0, hi = hi0;
          int ro_lo = 0, rt_lo = 0;
          int rt_hi_b = rt_hi >= 0 ? rt_hi : nt;
          while (lo < hi) {
            const int mid = (lo + hi) >> 1;
            const int yy = ksp[mid];
            const int ro = out.count_le_bnd(yy, ro_lo, ro_hi);
            const int v = a0 + rootp[mid];
            bool prm;
            int rt = -1;
            if (v > ro) {
              prm = true;
            } else {
              rt = T.count_le_bnd(yy, rt_lo, rt_hi_b);
              prm = ro != (v > rt ? v : rt);
            }
            if (prm) {
              hi = mid;
              ro_hi = ro;
              if (rt >= 0) {
                rt_hi = rt;
                rt_hi_b = rt;
              }
            } else {
              lo = mid + 1;
              ro_lo = ro;
              rt_lo = rt;
            }
          }
          take(ksp[lo]);
        }
      }
      if (nt > 0) {
        int ro_lo = 0, ro_hi = no;
        int rk_lo = 0, rk_hi = m;
        auto pred_t_val = [&](int yy, int rt_rank) -> bool {
          const int ro = out.count_le_bnd(yy, ro_lo, ro_hi);
          bool res;
          int rk = -1;
          if (rt_rank > ro) {
            res = true;
          } else {
            rk = ub_count_p_bnd(ksp, rk_lo, rk_hi, yy);
            int rnew = rt_rank;
            if (rk > 0) {
              const int v = a0 + rootp[rk - 1];
              if (v > rnew) rnew = v;
            }
            res = ro != rnew;
          }
          if (res) {
            ro_hi = ro;
            if (rk >= 0) rk_hi = rk;
          } else {
            ro_lo = ro;
            rk_lo = rk;
          }
          return res;
        };
        int val = 0;
        // ks の列で見つかった候補より大きい T の要素は、候補を更新できない。
        const int lim = any ? T.count_lt(best) : nt;
        if (T.find_first_lim(pred_t_val, lim, val)) take(val);
      }
    } else {
      if (no > 0) {
        int rk_lo = 0, rk_hi = m;
        int rt_lo = 0, rt_hi = nt;
        auto pred_out_val = [&](int yy, int ro_rank) -> bool {
          const int rk = ub_count_p_bnd(ksp, rk_lo, rk_hi, yy);
          const int v = rk > 0 ? a0 + rootp[rk - 1] : 0;
          bool res;
          int rt = -1;
          if (v > ro_rank) {
            res = true;
          } else if (v == ro_rank) {
            res = false;
          } else {
            rt = T.count_le_bnd(yy, rt_lo, rt_hi);
            res = rt != ro_rank;
          }
          if (res) {
            rk_hi = rk;
            if (rt >= 0) rt_hi = rt;
          } else {
            rk_lo = rk;
            if (rt >= 0) rt_lo = rt;
          }
          return res;
        };
        int val = 0;
        if (out.find_first_lim(pred_out_val, no, val)) take(val);
      }
    }
    if (any) y = best;
    return any;
  }

  // 平坦な入力の列を使う版の木の道の修復。根から葉までの道を覚えておき、下から節を作り直す。
  static void repair_node_vec(Block& b, int base, int l, int r, int c, const std::vector<int>& T, int a_l) {
    if (c <= l || c >= r) return;
    int st_l[24], st_r[24], st_base[24], st_p[24], st_al[24], st_ap[24];
    int dep = 0;
    while (r - l > 1) {
      const int p = l + (r - l) / 2;
      const int a_p = ub_count_lt(T, b.ks[p]);
      st_l[dep] = l;
      st_r[dep] = r;
      st_base[dep] = base;
      st_p[dep] = p;
      st_al[dep] = a_l;
      st_ap[dep] = a_p;
      ++dep;
      if (c < p) {
        r = p;
      } else if (c > p) {
        base += p - l - 1;
        l = p;
        a_l = a_p;
      } else {
        break;
      }
    }
    while (dep > 0) {
      --dep;
      const int ll = st_l[dep], rr = st_r[dep], bb = st_base[dep], p = st_p[dep];
      const int li = p - ll == 1 ? -(ll + 1) : bb + (p - ll) - 2;
      const int ri = rr - p == 1 ? -(p + 1) : bb + (rr - ll) - 3;
      recompute_node(b, bb + (rr - ll) - 2, ll, p, li, ri, st_ap[dep] - st_al[dep]);
    }
  }

  // 入力が 1 要素増減した 1 本の変化を、next_idx から後ろのブロックへ伝える。
  // new_input は next_idx のブロックの新しい入力 (next_idx より前のブロックの新しい出力)。
  // x は変わった要素、sign は +1 (増えた) か -1 (減った)。
  // 入力と通るブロックの出力が平坦な列のあいだは、vector を直接操作する。
  void propagate_one(int next_idx, const Frontier& new_input, int x, int sign) {
    int i = next_idx;
    const Frontier* tcur = &new_input;
    if (!new_input.chunked()) {
      const std::vector<int>* tnew = &new_input.v;
      bool broke_after_convert = false;
      for (; i < (int)blocks_.size(); ++i) {
        Block& b = blocks_[i];
        if (b.out.chunked()) break;
        assert(b.m > 0);
        const int c = ub_count_p(b.ks.data(), b.m, x);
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
          const int a0 = ub_count_lt(*tnew, b.ks[0]);
          if (b.root >= 0) repair_node_vec(b, 0, 0, b.m, c, *tnew, a0);
          changed = find_changed_output_flat(b, tnew->data(), (int)tnew->size(), a0, y, sign);
        }
        if (!changed) return;
        std::vector<int>& ov = b.out.v;
        const int pos = ub_count_lt_p(ov.data(), (int)ov.size(), y);
        if (sign > 0) {
          assert(pos == (int)ov.size() || ov[pos] != y);
          ov.insert(ov.begin() + pos, y);
        } else {
          assert(pos < (int)ov.size() && ov[pos] == y);
          ov.erase(ov.begin() + pos);
        }
        b.out.sz = (int)ov.size();
        x = y;
        if (b.out.sz > Frontier::TH) {
          b.out.to_chunks();
          tcur = &b.out;
          ++i;
          broke_after_convert = true;
          break;
        }
        tnew = &ov;
      }
      if (i == (int)blocks_.size()) return;
      if (!broke_after_convert) tcur = i == next_idx ? &new_input : &blocks_[i - 1].out;
    }
    // ここからは、入力または通るブロックの出力が塊の並びのとき。計算の中身は平坦な版と同じ。
    const Frontier* tnew = tcur;
    for (; i < (int)blocks_.size(); ++i) {
      Block& b = blocks_[i];
      assert(b.m > 0);
      const int c = ub_count_p(b.ks.data(), b.m, x);
      int y = 0;
      bool changed = true;
      if (c == 0) {
        y = x;
      } else if (c == b.m) {
        const int a0 = tnew->count_lt(b.ks[0]);
        const int M = a0 + query_root(b, b.m - 1);
        const int tsize = tnew->size();
        const int base_size = sign > 0 ? tsize - 1 : tsize;
        if (base_size < M) {
          changed = false;
        } else {
          int y0;
          if (sign > 0) {
            const int pos = tnew->count_lt(x);
            const int bi = M - 1 + (M - 1 >= pos ? 1 : 0);
            y0 = tnew->get(bi);
          } else {
            y0 = tnew->get(M - 1);
          }
          y = y0 > x ? y0 : x;
        }
      } else {
        const int a0 = tnew->count_lt(b.ks[0]);
        if (b.root >= 0) {
          if (tnew->chunked())
            repair_node<true>(b, 0, 0, b.m, c, *tnew, a0);
          else
            repair_node<false>(b, 0, 0, b.m, c, *tnew, a0);
        }
        changed = find_changed_output(b, *tnew, a0, y, sign);
      }
      if (!changed) break;
      if (sign > 0)
        b.out.insert_val(y);
      else
        b.out.erase_val(y);
      x = y;
      tnew = &b.out;
    }
  }

  // 昇順の配列 a, b の先頭から、a[k] == b[k] が続く長さ (k < len) を返す。
  // 8 int ずつ語をまとめて比べる。
  [[gnu::always_inline]] static int skip_equal(const int* __restrict a, const int* __restrict b, int len) {
    int k = 0;
    while (k + 8 <= len) {
      uint64_t x0, x1, x2, x3, y0, y1, y2, y3;
      std::memcpy(&x0, a + k, 8);
      std::memcpy(&x1, a + k + 2, 8);
      std::memcpy(&x2, a + k + 4, 8);
      std::memcpy(&x3, a + k + 6, 8);
      std::memcpy(&y0, b + k, 8);
      std::memcpy(&y1, b + k + 2, 8);
      std::memcpy(&y2, b + k + 4, 8);
      std::memcpy(&y3, b + k + 6, 8);
      if ((x0 ^ y0) | (x1 ^ y1) | (x2 ^ y2) | (x3 ^ y3)) break;
      k += 8;
    }
    while (k < len && a[k] == b[k]) ++k;
    return k;
  }

  // 2 つの frontier A, B の対称差を取る。要素は高々 2 個ずつ (Lemma extra)。
  static void frontier_diff(const Frontier& A, const Frontier& B, int* removed, int& nr, int* added, int& na) {
    if (!A.chunked() && !B.chunked()) {
      int i = 0, j = 0;
      const int n = A.sz, m = B.sz;
      const int* __restrict a = A.v.data();
      const int* __restrict b = B.v.data();
      while (i < n || j < m) {
        const int lim = n - i < m - j ? n - i : m - j;
        const int k = skip_equal(a + i, b + j, lim);
        i += k;
        j += k;
        if (i >= n || j >= m) break;
        if (a[i] < b[j]) {
          assert(nr < 2);
          if (nr < 2) removed[nr++] = a[i];
          ++i;
        } else {
          assert(na < 2);
          if (na < 2) added[na++] = b[j];
          ++j;
        }
      }
      while (i < n) {
        assert(nr < 2);
        if (nr < 2) removed[nr++] = a[i];
        ++i;
      }
      while (j < m) {
        assert(na < 2);
        if (na < 2) added[na++] = b[j];
        ++j;
      }
      return;
    }
    int i = 0, j = 0;
    const int n = A.sz, m = B.sz;
    while (i < n && j < m) {
      const int* pa;
      int la;
      A.piece(i, pa, la);
      const int* pb;
      int lb;
      B.piece(j, pb, lb);
      const int lim = la < lb ? la : lb;
      const int k = skip_equal(pa, pb, lim);
      i += k;
      j += k;
      if (k == lim) continue;
      const int xa = pa[k], yb = pb[k];
      if (xa < yb) {
        assert(nr < 2);
        if (nr < 2) removed[nr++] = xa;
        ++i;
      } else {
        assert(na < 2);
        if (na < 2) added[na++] = yb;
        ++j;
      }
    }
    while (i < n) {
      assert(nr < 2);
      if (nr < 2) removed[nr++] = A.get(i);
      ++i;
    }
    while (j < m) {
      assert(na < 2);
      if (na < 2) added[na++] = B.get(j);
      ++j;
    }
  }

  // 変わったブロックの古い出力 old_out と新しい出力 new_out の差を、後ろのブロックへ伝える。
  // 1 要素の挿入・削除では片側に高々 1 要素、置換では高々 2 要素ずつしか違わない (Lemma extra)。
  // 消える要素を 1 つずつ消してから、増える要素を 1 つずつ足す。各段は 1 要素の変化の伝播。
  void propagate_diff(int next_idx, const Frontier& old_out, const Frontier& new_out) {
    int removed[2], added[2];
    int nr = 0, na = 0;
    frontier_diff(old_out, new_out, removed, nr, added, na);
    if (nr == 0 && na == 0) return;
    if (nr + na == 1) {
      // 1 要素の変化だけなら、それが済んだあとの frontier は new_out そのもの。
      if (nr == 1)
        propagate_one(next_idx, new_out, removed[0], -1);
      else
        propagate_one(next_idx, new_out, added[0], +1);
      return;
    }
    Frontier cur = old_out;
    for (int k = 0; k < nr; ++k) {
      cur.erase_val(removed[k]);
      propagate_one(next_idx, cur, removed[k], -1);
    }
    for (int k = 0; k < na; ++k) {
      cur.insert_val(added[k]);
      propagate_one(next_idx, cur, added[k], +1);
    }
  }

  // ブロックの値の列を書き換えたあとに呼ぶ。ブロックの再構築 (必要なら分割) と後ろの伝播をする。
  void finish_edit(int bi, Frontier old_out) {
    const Frontier empty_in;
    const Frontier& tin = bi > 0 ? blocks_[bi - 1].out : empty_in;
    int final_idx = bi;
    if ((int)blocks_[bi].w.size() > limit_) {
      const int half = (int)blocks_[bi].w.size() / 2;
      Block nb;
      nb.w.assign(blocks_[bi].w.begin() + half, blocks_[bi].w.end());
      blocks_[bi].w.resize(half);
      build_meta(blocks_[bi]);
      build_meta(nb);
      rebuild(blocks_[bi], tin);
      rebuild(nb, blocks_[bi].out);
      final_idx = bi + 1;
      blocks_.insert(blocks_.begin() + bi + 1, std::move(nb));
    } else {
      rebuild(blocks_[bi], tin);
    }
    Frontier new_out = std::move(blocks_[final_idx].out);
    propagate_diff(final_idx + 1, old_out, new_out);
    blocks_[final_idx].out = std::move(new_out);
    update_ans();
  }
};
