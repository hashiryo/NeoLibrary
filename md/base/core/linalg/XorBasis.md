---
title: xor 基底
documentation_of: ../../neo/base/core/linalg/XorBasis.hpp
---

符号なし整数を GF(2) 上のベクトルとみて、xor で作れる値の空間 (線形空間) を扱います。1 つの基底を育てる `XorBasis`、2 つの空間の共通部分を求める `intersection`、列の区間の元が張る空間を問う `RangeXorBasis` があります。

```cpp
template <class U = std::uint64_t> class XorBasis;
bool insert(U x);                 // 張る空間が大きくなったら true
void merge(const XorBasis& o);    // o の張る空間を足す
int size() const;                 // 基底の元の数 (次元)
auto count() const;               // 張る空間の元の数 2^size()
bool contains(U x) const;
U reduce(U x) const;              // x ^ (張る空間の元) の最小
U max_xor(U x = 0) const;         // x ^ (張る空間の元) の最大
U kth(U k, U x = 0) const;        // x ^ (張る空間の元) の、小さいほうから k 番目 (0 始まり)
U operator[](int i) const;        // 基底の元 (begin() と end() でも回せる)

template <class U> XorBasis<U> intersection(const XorBasis<U>& a, const XorBasis<U>& b);
template <class U, class Range> XorBasis<U> intersection(const XorBasis<U>& a, const Range& vs);

template <class U = std::uint64_t> class RangeXorBasis;
explicit RangeXorBasis(const std::vector<U>& a);
bool contains(int l, int r, U x) const;      // x が a[l..r) の元の xor で作れるか
U max_xor(int l, int r, U x = 0) const;      // x ^ (a[l..r) の元の xor) の最大
int rank(int l, int r) const;                // a[l..r) の元が張る空間の次元
XorBasis<U> basis(int l, int r) const;       // a[l..r) の元が張る空間の基底
// 問いを全部先に受け取る版 (静的メンバ)。queries[i] = (l, r) ごとに f(i, basis) を呼ぶ
template <class Queries, class F> static void offline(const std::vector<U>& a, const Queries& queries, F&& f);
```

`U` は 128 bit までの符号なし整数です (`unsigned __int128` も使えます)。張る空間はいつも 0 を含むので、`contains(0)` は真で、`kth(0)` は 0 です。`kth` は $0 \le k < 2^{\mathrm{size}()}$ で使い、`x` を渡すと $x$ を足した値の並びの k 番目を返します (グラフの閉路の空間で、道の xor を最小や k 番目にするときの形です)。`count` は U が 64 bit 未満なら `std::uint64_t`、64 bit 以上なら `unsigned __int128` で返し、U が 128 bit で次元が 128 のときだけ 0 になります。

`XorBasis` の 1 回の操作は、`insert`、`reduce`、`contains`、`max_xor`、`kth` がどれも基底の元の数に比例する時間で、`merge` は o の元を 1 つずつ入れます。`intersection` は 2 つの次元の積に比例する時間で、`XorBasis` と値の並びを受ける版は `a` の次元と `vs` の本数の積に比例する時間です。基底の元は、入れた順に、前の元で消したものが並びます。

`RangeXorBasis` の区間は半開区間で、$0 \le l \le r \le N$ です。$l = r$ の空の区間は {0} を張るとみます。構築は $O(N L)$、1 回の問い合わせは $O(B L)$ ほどです (L は列の値の最上位の bit の位置の最大に 1 を足したもの、B は写しの間隔で、U が 64 bit なら 16、ほかは 8)。64 bit と 32 bit の値では、区間の端の残りの元を AVX2 でまとめて消します。メモリは $(N / B + 1) L$ 組の (U, int) と列の写しで、U = u64、$N = 4 \times 10^5$、$L = 60$ で 21 MB ほどです。区間の問いを全部先に受け取れるなら、下の `offline` のほうが速くなります。

`offline` は、問いを全部先に渡せるときの版です。`queries` は (l, r) の組の並び (`std::vector<std::pair<int, int>>` など) で、問いごとに `f(i, basis)` を呼びます。`basis` は `a[l..r)` の元が張る空間の `XorBasis` で、最大なら `basis.max_xor(x)`、xor で作れるかなら `basis.contains(x)`、次元なら `basis.size()` を使います。呼ぶ順は r の小さい順 (同じ r なら i の小さい順) で、`basis` は呼び出しのあいだだけ使えます。時間は $O((N + Q) L)$ で、写しを持たないので、メモリは列の長さと問いの数に比例する分だけです。procon-judge の cf-1100-f ($n = q = 5 \times 10^5$) の CI の x64 では、algo の合計が gcc で 289 ms、clang で 290 ms でした。1 問ずつ答える使い方は 484 ms と 491 ms です。

```cpp
std::vector<std::uint32_t> ans(queries.size());
RangeXorBasis<std::uint32_t>::offline(a, queries, [&](int i, const XorBasis<std::uint32_t>& b) { ans[i] = b.max_xor(); });
```

## 中身

基底の元は入れた順に持ち、あとから入った元は前の元の最上位の bit (要) をどれも持たないようにしておきます。値 z を基底で消すときは、入れた順に $z \leftarrow \min(z, z \oplus b)$ を当てます。b の要が z に立っているときだけ $z \oplus b < z$ なのでその bit が消え、あとの元はその bit を持たないので、消した bit がまた立つことはありません。残るのは z に張る空間の元を足した値のうち要がどれも 0 の唯一の値で、それがそれらの最小です。$\max$ で同じことをすると要がどれも 1 の値、つまり最大が残ります。分岐がなく、要の位置を clz で探して消す形の 3.4 倍の速さでした (procon-judge の yosupo-intersection-of-f2-vector-spaces の zassenhaus_min)。

値の大小は要の bit の並びで決まるので、`kth` は k の bit を要の位置に配った K (x86 では pdep、ほかはループ) を作り、要の bit が K になる値を `reduce` を 2 回使って求めます。

`intersection` は Zassenhaus の方法です。元の多いほうを A、少ないほうを B とし、2W bit の行 (x, t) を A の元 a から (a, 0)、B の元 b から (b, b) として並べ、x の側で消していきます。x が 0 まで消えた B の行の t は共通部分に入ります。B の元を要の小さい順に流すと、t の要は流した元の要と同じになるので、得られた t を逆に並べればそのまま基底の形になります。消すのは 2 段に分けます。先に B の元をすべて A の元で消し、あとで先に足した行で残りを消します。A の元の t は 0 なので、先の段では x だけを消し、4 本ずつ独立に消します。2W が 64 以下なら後の段の行を 1 語に詰めます。A が $2^{\dim A}$ 未満の値をすべて張り、B の元がどれも $2^{\dim A}$ 未満のときは、B をそのまま返します。返す基底は `XorBasis` の不変条件 (あとの元は前の元の要を持たず、要は異なる) を満たし、消して求める道では要が大きい順に並びます。B をそのまま返す近道では、B に入れた順のまま返します。

`intersection` には、1 つの `XorBasis` `a` と、`U` の値の並び `vs` を受ける多重定義もあります。`vs` は線形独立とは限らず、0 や重複、`a` の元、互いに従属する元が混ざっても共通部分の基底を返します。`a` の元で `vs` の元の x を、チャンクの本数が 4 本以下なら 4 本ずつ、8 本以下なら 8 本ずつ、16 本以下なら 16 本ずつ、それより多ければ 32 本ずつ消し、先に足した行で残りの x を 2 本ずつ消します。x が 0 になった行の t は 4 本ずつためて、返す基底に順に消してから入れます。U が 32 bit のときは、ためた 4 本を 1 本の 128 bit ベクタに載せて返す基底の元で消し、そのあと 4 本を順に基底に入れます。返す基底は `XorBasis` の不変条件を満たすので `reduce` と `contains` が正しく動きますが、2 つの `XorBasis` を受ける版と違って要の並びは保証しません。`a` が $2^{\dim a}$ 未満の値をすべて張り、`vs` の元がどれも $2^{\dim a}$ 未満なら、`vs` の張る空間の基底を返します。`vs` は複数回 range-for できる範囲 (`std::vector`、`std::array`、`std::span` など) を渡します。

`RangeXorBasis` は、接頭辞ごとに、要 h ごとに最も右の元を残す基底を使います。新しい元を入れるときは、上の bit から見て、その欄の元より新しいほうを欄に残し、2 つの xor を古いほうの位置で下へ流します。こうすると、位置が l 以上の欄の元が、位置 l 以上 r 未満の元の張る空間の基底になります。写しは B 個おき (U が 64 bit なら 16、ほかは 8) にだけ持ちます。問い合わせでは、r を B の倍数 kB に切り下げた写しのうち位置が l 以上の欄の元で、x と残りの元 (位置 max(kB, l) から r - 1 まで、B - 1 個以下) を上の bit から消します。消したあとの値は写しの要をどれも持たないので、残りの元を入れた順に互いに消してから x に当てれば判定できます。残りの元は、U が 64 bit なら AVX2 の 4 本、32 bit なら 1 本に持って欄ごとにまとめて消します。32 bit の値の形は procon-judge の cf-1100-f ($n = q = 5 \times 10^5$) で選び、写しを 16 個おきに持って AVX2 を使わない形の 0.67 倍から 0.92 倍の時間になりました (2 種類の x64 の CI のランナー)。構築の挿入は、x が 0 になるか空の欄に入ったら止め、欄の入れ替えはマスクの算術で書きます (三項演算子では gcc が分岐にしました)。

`offline` は、この接頭辞の基底を左から 1 本だけ育て、問いを r の順に数え上げで並べておいて、r を通るたびに位置が l 以上の欄を集めて `XorBasis` を作ります。上の bit の欄から順に集めると、あとの元が前の元の要を持たないので、そのまま `XorBasis` の不変条件を満たします。

procon-judge の 2 問を、手元の Apple M2 Max (Apple clang 21) で測りました (algo_time の最大)。

| 問題 | NeoLibrary | 比べた提出 |
| --- | ---: | ---: |
| atcoder-abc223-h ($N = 4 \times 10^5$、$Q = 2 \times 10^5$) | 133 ms | snap16_red 172 ms |
| yosupo-intersection-of-f2-vector-spaces ($T = 10^5$) | 69 ms | zassenhaus_min 89 ms |

abc223-h は、写しの欄を値の最上位の bit までに絞る分、挿入の打ち切り、残りの元の AVX2 で、首位の snap16_red より速くなりました。intersection-of-f2-vector-spaces は、A の元で B の元を消す段を 4 本ずつまとめて消すようにしたので、手元では 69 ms になり、zassenhaus_min の 89 ms より速くなりました (前の版は 116 ms でした)。zassenhaus_min は入力の元が線形独立と分かっている問題に合わせた形で、片方の基底を作らずに消し、30 本の空間なら何も計算せずに返します。記録は algo-notes の notes/linear-algebra.md にあります。

CI (run 50309687623、NeoLibrary `6b9125d`) の yosupo-intersection-of-f2-vector-spaces の 4 環境の値は次のとおりです (同じ束の記録、algo_time の最大と合計)。

| 環境 | 束 | CPU | lib-neo.hpp algo 最大 ms | lib-neo.hpp algo 合計 ms | zassenhaus_min.hpp algo 最大 ms | zassenhaus_min.hpp algo 合計 ms |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| x64-gcc | 50309687623/x64/0 | Intel Xeon 6975P-C | 53.6 | 570.2 | 71.1 | 508.5 |
| x64-clang | 50309687623/x64/0 | Intel Xeon 6975P-C | 51.9 | 571.8 | 52.1 | 375.6 |
| arm-gcc | 50309687623/arm/0 | Neoverse-N2 | 82.0 | 865.9 | 90.2 | 638.0 |
| arm-clang | 50309687623/arm/0 | Neoverse-N2 | 70.5 | 727.0 | 74.9 | 526.1 |

4 環境とも、algo 最大は lib-neo.hpp が zassenhaus_min.hpp より小さく、algo 合計は zassenhaus_min.hpp のほうが小さいです。

CI (run 50614673659、NeoLibrary `1cc4356`) の yosupo-intersection-of-f2-vector-spaces の 4 環境の値は次のとおりです (同じ束の記録、algo_time の最大と合計)。`lib-neo-range.hpp` が値の並びを直接受ける `intersection(a, vs)` を使う提出です。

| 環境 | 束 | CPU | lib-neo-range.hpp algo 最大 ms | lib-neo-range.hpp algo 合計 ms | lib-neo.hpp algo 最大 ms | lib-neo.hpp algo 合計 ms | zassenhaus_min.hpp algo 最大 ms | zassenhaus_min.hpp algo 合計 ms |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| x64-gcc | 50614673659/x64/0 | Intel Xeon Platinum 8573C | 61.1 | 486.4 | 69.0 | 718.7 | 94.6 | 650.8 |
| x64-clang | 50614673659/x64/0 | Intel Xeon Platinum 8573C | 43.2 | 369.5 | 66.8 | 745.0 | 68.8 | 492.1 |
| arm-gcc | 50614673659/arm/0 | Neoverse-N2 | 68.8 | 514.3 | 82.3 | 869.1 | 90.5 | 640.4 |
| arm-clang | 50614673659/arm/0 | Neoverse-N2 | 51.6 | 405.4 | 70.5 | 728.3 | 75.1 | 527.8 |

4 環境とも、lib-neo-range.hpp は algo 最大と合計の両方で lib-neo.hpp と zassenhaus_min.hpp より小さいです。
