# NeoLibrary のディレクトリ構成

ヘッダはすべて `neo/` の下に置きます（リポジトリ直下に `.hpp` を置かない）。その `neo/` を、次の 2 層に分けています。

- **`neo/base/`** … 問題の種類（最適化・数え上げなど）に依存しない部品
- **`neo/algo/`** … 問いの性質ごとの「終着点」になるアルゴリズム

説明用の Markdown は **`md/`** に、ヘッダと同じ相対パスで置きます（例: `neo/base/core/algebra/ZMod.hpp` と `md/base/core/algebra/ZMod.md`）。

## 依存の向き

**`algo/` から `base/` への `#include` だけ許可します。** `base/` のヘッダが `algo/` を読むことは禁止です。

## base の中の依存の向き

`base/` の中は、`core/` ← `ds/` ← `engine/` の向きにだけ `#include` してよい。`core/` は `ds/` と `engine/` を読まず、`ds/` は `engine/` を読まない。`algo/` の中は、グループ（optimize、count、decide、compute）をまたいで読んでよい（例：`count/graph/matrix_tree.hpp` が `compute/linalg/det.hpp` を読む）。

## `#include` の書き方

- 形式: `#include "neo/base/..."` または `#include "neo/algo/..."`
- 探索パス: リポジトリルート（procon-judge では `-Ineolib`）

旧い `neo/data_structure/...` や `neo/combinatorial_optimization/...` といったトップカテゴリは使いません。

## `neo/base/`

| ディレクトリ | 入れるもの |
| --- | --- |
| **`core/`** | 数学的な対象・演算の部品。`algebra/`、`convolve/`（畳み込みの実装）、`geo/`（幾何の型と算法）、`graph/`（辺の列と隣接の CSR）、`io/`（入出力の `Scanner`、`ScannerSimd`、`Printer`、`PrinterSimd`）、`linalg/`（型本体）、`matroid/`（マトロイドの型）、`nt/`、`poly/`（多項式・形式的冪級数の演算）、`set_fps/`（集合冪級数の核）、`util/`（圧縮・ソート・探索など） |
| **`ds/`** | データ構造・インデックス。`range/`（セグ木・Wavelet など）、`set/`、`hash/`、`seq/`、`string/`、`tree/`（HLD・LCA など）、`2d/`、`kd/`（KD 木） |
| **`engine/`** | データ構造ではなく、処理の枠組み。例: 全方位 DP（`engine/tree/Rerooting.hpp`）、探索の枠組み（`engine/search/alien_trick.hpp`） |

`core/`、`ds/`、`engine/` のさらに下は、ドメイン名ではなく **扱う対象**（`math` に相当する `algebra` / `nt`、`graph` に相当する `tree` など）で切ります。ファイルが 1〜2 個しかないところでは、深くフォルダを増やさなくて構いません。

## SIMD の経路

- 経路は `__x86_64__` で分ける。x86 は `<immintrin.h>`、ほかは SIMDe を読み、同じソースを同じ道で通す。`__AVX2__` や `__BMI2__` のような機能マクロでは分けない。GCC 13 以前の C++ は pragma のあとでも機能マクロが立たないため。
- SIMD を使うヘッダは `base/core/util/simd.hpp` を読み、`#if defined(NEO_SIMD)` で囲う。x86 は AVX2 を土台とし、ほかの処理系は SIMDe を入れる。
- スカラーの道は、ほかに理由があるときだけ持つ。実行時に選ぶ道 (prime_pi の車輪の表)、SIMDe ではループの実装になって速くない命令 (BMI2 の pdep と pext) の代わり、整数でない型の汎用の道の 3 つ。arm の速さのためだけの道は作らない。
- NTT の核は 1 つの翻訳単位に 1 本だけ include する。名前で選ぶ核は `ntt_simd.hpp` の `NttSimd` と `ntt_scalar.hpp` の `NttScalar` で、既定は `ntt.hpp` の `Ntt` (AVX2)。2 本目を include するとエラーになる。

## `neo/algo/`

| ディレクトリ | 入れるもの |
| --- | --- |
| **`optimize/`** | 最大・最小、フロー、マッチング、カット、マトロイド、燃やす埋める系など |
| **`count/`** | 場合の数、数え上げ、オートマトン DP、文字列の数え上げなど |
| **`decide/`** | 判定・構造解析（SCC、2-SAT、連結成分、二部性など） |
| **`compute/`** | 単体で答えを出す重量級の計算（因数分解、離散対数、行列演算の求解、多項式因数分解など） |

下には `flow/`、`burn_bury/`（燃やす埋める：`BinaryOptimization` など）、`cover/`（最小パス被覆・反鎖など）、`matching/` など、手法・対象ごとのサブディレクトリを置きます。

## 置き場所の線

- 数学の対象とその演算（代数の構造、モノイドと作用、グラフの表し方、幾何、行列、数論）は `core/` に置く。
- 問いに答える構造（セグメント木、Wavelet 行列、木のクエリなど）は `ds/` に置く。
- 処理の枠組み（全方位 DP、Mo など）は `engine/` に置く。
- 問いに答える終着点は `algo/` に置く。
- 構造体の定義と、その構造体のときの速い核は分けて置く。モノイドの定義は `core/algebra/monoid/` に、`SegmentTree` の速い木は `ds/range/segtree/` に、同じファイル名で置き、速い木のヘッダは定義のヘッダを読む。
- 名前のためだけに重いヘッダを読まない。定義だけが要るときは、定義のヘッダを読む。
- 問題の種類に依存しない探索と数論の道具は `base/` に置きます。`base/` のヘッダから `algo/` の道具を使いたくなったら、`algo/` のヘッダを読むのでも書き直すのでもなく、その道具を `base/` の小さいヘッダに切り出し、`algo/` の側もそれを読むようにします（2026-12-18 の `periodic_search.hpp` の例）。

## 小さい道具の置き場所

- 1 つの働きだけの小さい関数（`isqrt`、`inv64`、`redc`、`jacobi`、`trim`、`splitmix64` など）は、使うヘッダの中に写さず、`base/core/nt/` か `base/core/util/` の小さいヘッダに 1 つだけ置き、読む側がそこから読みます。
- 新しいヘッダを書く前に `base/core/` を grep し、読んでいるヘッダに同じ道具が無いかも見ます。
- 乱数の式は `base/core/util/splitmix64.hpp` か `base/core/util/rng.hpp` を読み、ヘッダに式を書きません。

## 広く読まれるヘッダ

`ZMod.hpp`、`concepts.hpp`、`simd.hpp`、`mmap_alloc.hpp` のように多くの提出が読むヘッダは、直すたびに読む提出が全部測り直しになります。小さい道具を足さず、切り出すときは新しい小さいヘッダにします。`ZMod.hpp` の `inv_gcd` の写しは、この理由で残している例です。

## 名前のぶつかり

コンテストでは、何本ものヘッダを好きな順に include します。どの組み合わせ、どの順でも組めるように、次の 2 つを守ります。

- 大域の関数から internal の関数を、テンプレート引数を明示して呼ぶときは、`sqrt_mod_internal::solve<Ops>(...)` のように名前空間を付けます。`using namespace` だけに頼ると、ほかのヘッダの大域の `solve` や `gcd` も候補に入り、組めなくなります。
- `using namespace` で開く internal の型には、`Dir` や `Edge` のような短い名前を付けません。

ヘッダや大域の名前を足したら、`python3 scripts/check_include_all.py` で全部のヘッダをまとめて組めることを確かめます。

## 1 つの名前にまとめる条件

同じ問いに実装が複数あり、型の情報（構造体の法則の印、値の型）からライブラリが選べるときだけ、1 つの名前にまとめて中の実装を選ぶ（例：`StaticRangeProduct<M>` は M の法則で中の構造を選ぶ）。中の実装にも名前を付けて公開し、使う人が名指しできるようにする。判定サイトのソースの上限のように、使う人しか知らない事情で選ぶものは、名前で選ばせる。問いが違うものは名前を分け（例：`RangeLIS`、`RangeMode`）、見つけやすさはディレクトリの目次（`_index.md` の本文）で持つ。

## concept を置く条件

- 使う人が書く構造体（モノイド、作用、半環など）の形は、`core/algebra/concepts.hpp` の concept で確かめる。受ける入口では `static_assert(Monoid<M>, "...")` のように concept をそのまま書く。concept を bool に直してから `||` や `&&` でつなぐと、足りないメンバをコンパイラが出さない。いくつかの concept のどれかを受けるときは、それを 1 つの concept として定義してから書く。
- 同じ判定を 2 か所以上で書くときは、concept にして `concepts.hpp` に置く。
- ライブラリの構造の concept は、その構造を受けて構造のメンバを自分で呼ぶ関数があるときだけ置く（例：`Rollbackable` と、それを受ける `offline_lifetimes` と `RollbackMo`）。演算を渡すだけで済むところは、ラムダで受ける。

## 区間の問いの口

静的な列から作り、区間を受けて 1 つの問いに答える型は、`query(l, r)` を const で答える（`RangeLIS`、`RangeMode`、`RangeInversions`、`RangeCountDistinct`）。区間の積は `prod(l, r)` で答える（`StaticRangeProduct`、`SegmentTree`）。

## C++ の版

ヘッダは C++20 で組めるように書く（C++23 にしか無い機能は使わない。CI は procon-judge にそろえて -std=gnu++23 で組む）。

## 境界の例（迷ったとき）

- **セグ木・接尾辞配列・Rolling Hash** → `base/ds/`
- **Dijkstra・最大流・凸包チャート** → `algo/optimize/`（相当するサブディレクトリへ）
- **Z algorithm・回文前処理** → インデックスとして `base/ds/string/` に置くことが多い
- **畳み込みの核（素朴・NTT・GF(2^64)）** → `base/core/convolve/`。その上の多項式の割り算や形式的冪級数の演算 → `base/core/poly/`
- **集合冪級数**: ゼータ・畳み込みなどの核は `base/core/set_fps/`。グラフ上の閉路積やハフニアンなど、問題文に近い終着点は `algo/count/` や `algo/compute/` 側に置く
- **GF(2) の行列演算**: `base/core/linalg/gf2_matrix.hpp` と `BitMatrix.hpp` の `det`、`matrix_rank`、`solve`、`inverse`、`kernel` は、`Matrix<ZMod<2>>` の特殊化と一緒に base に置く例外です。一般の版は `algo/compute/linalg/` のままです。

新規ヘッダを足すときは、上の表に当てはめ、依存が `algo → base` だけになるようにしてください。

## 旧構成からの対応

2026-11 に、旧 14 カテゴリ（`data_structure`、`graph`、`combinatorial_optimization` など）から上記ツリーへ移しました。機械的な旧→新の対応は `scripts/reorg_includes.py` の `MAPPING` にあります。