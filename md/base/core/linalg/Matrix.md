---
title: 行列
documentation_of: ../../neo/base/core/linalg/Matrix.hpp
---

大きさを実行時に決める行列です。行優先の 1 本の配列 `a` に持ち、`a[i * w + j]` が i 行 j 列です。`a` は $2^{19}$ byte 以上なら、Linux では 2 MB 境界の mmap に置いて huge page を頼みます (allocator の `linalg_internal::hvec`)。

```cpp
template <class X> struct Matrix {
 using M= structure_of<X>;           // 構造
 using T= typename M::T;             // 要素の型
 int h, w;
 linalg_internal::hvec<T> a;
 Matrix(int h, int w);               // 0 で埋める
 Matrix(int h, int w, const T& v);
 Matrix(const std::vector<std::vector<T>>& v);
 Matrix(std::initializer_list<std::initializer_list<T>> v);  // 例: Matrix<ZMod<P>> a = {{1, 1}, {1, 0}};
 static Matrix identity(int n);
 int height() const;
 int width() const;
 T* operator[](int i);               // i 行目の先頭
 Matrix submatrix(const std::vector<int>& rows, const std::vector<int>& cols) const;
 Matrix submatrix_rm(std::vector<int> rows, std::vector<int> cols) const;
 Matrix pow(uint64_t k) const;
 Matrix transpose() const;
};
Matrix operator+(Matrix l, const Matrix& r);   // -、+=、-= も
Matrix operator*(const Matrix& l, const Matrix& r);
Matrix operator*(Matrix l, const T& c);        // c * A、A *= c も
std::vector<T> operator*(const Matrix& l, const std::vector<T>& v);
bool operator==(const Matrix& l, const Matrix& r);
```

テンプレート引数 `X` は構造の場所です。`X` が値の型 `T` を持つなら `X` が構造で、要素の型は `X::T` です (`Matrix<MinPlus<int>>` の要素は `int`)。持たなければ `PlusTimes<X>` の略記で、要素の型は `X` です (`Matrix<long long>`、`Matrix<ZMod<P>>`)。読み替えは [構造の読み替え](../algebra/structure.md) にあります。構造は値の型 `T` と、和 `add`、積 `mul`、0 の `zero`、1 の `one` を持てばよく、積は可換でなくてかまいません。引き算 `sub` とスカラー倍は、構造がそれを持つときだけ使えます。

初期化子の並びは、`Matrix<ZMod<P>> a = {{1, 1}, {1, 0}};` とも `Matrix<ZMod<P>> a({{1, 1}, {1, 0}});` とも書けます。`std::vector<std::vector<T>>` を渡すコンストラクタもあるので、`std::vector<std::vector<T>>` の変数からも作れます。中括弧の並びが初期化子の並びに直せないとき (`Matrix<T> a{3, 4}` や `Matrix<T> a(3, 4)`) は `(int h, int w)` のコンストラクタが選ばれ、3 行 4 列になります。

`a.submatrix(rows, cols)` は、行の番号を並べた `rows` と列の番号を並べた `cols` を選んだ小行列を返します。`a.submatrix_rm(rows, cols)` は、その番号の行と列を除いた小行列を返します。番号は重複してもよく、`submatrix_rm` は sort と unique をしてから除きます。どちらも今の Library の `Matrix` と同じ名前で同じ意味です。

`A * B` は $h \times m$ と $m \times w$ の積、`A * v` は列ベクトルとの積、`A.pow(k)` は正方行列の $k$ 乗です。一般の構造では、積は i-k-j の順に足す $O(hmw)$、累乗は二分累乗です。積の 1 行分の更新 ($c_j \leftarrow c_j \oplus (x \otimes r_j)$) は、`c` と `r` が重ならないことを `__restrict` で伝えた関数に分けています (伝えないとベクトル化されない処理系があるため)。構造が `MinPlus` か `MaxPlus` ([semiring.hpp](../algebra/semiring.md)) で、行列の値が速い道の範囲にあれば、INF の比べのない和で掛けます。要素が `int` なら、x86 でどの辺も 16 以上のとき、4 行 × 16 列の和を 8 本の ymm に持つタイルで掛けます。

`Matrix` の閉包 `closure(a)` と `closure_with_cycle(a)` は [matrix_closure](matrix_closure.md) にあり、`neo/base/core/linalg/matrix_closure.hpp` を include すると使えます。`Matrix.hpp` は [closure](closure.md) を読まないので、閉包を使わない提出は closure.hpp を読まずに済みます。口の意味と、閉包が成り立つ条件は [matrix_closure](matrix_closure.md) にあります。

## ZMod の行列

要素の型が `ZMod` のときは、積、ベクトルとの積、累乗を専用の核で求めます。法は `ZMod` と同じく $1 \le M < 2^{30}$ で、偶奇も素数かどうかも問わず、`ZMod<0>` も使えます。

積は、値を $M$ 未満に直して u64 の和にため、最後に 1 回だけ還元します。小さい行列や細長い行列 (タイルに広げた分が 2.5 倍を超えるもの) はスカラーで掛けます。右の行列の列が 4 本以下でほかの辺も 16 以下なら、作業の配列に写さず、要素ごとに内積を取ります。それより大きければ AVX2 の 4 行 × 8 列のタイルで掛けます。$M$ が奇数で、1 辺を 2 の冪に広げても積和の数がタイルより 2 割以上少ない大きさ (256、500 から 512、1024 など) では、Strassen の再帰にします。

累乗は、$M$ が素数で、辺が 16 以上、指数も大きいとき (辺 200 なら $K \ge 2^{15}$ 程度) は Frobenius 標準形を経由して求めます。期待される手間は $O(n^3 + n^2 \log K)$ です。それ以外は二分累乗で、$M$ が奇数なら値を Montgomery の表現のまま掛け続けます。

## GF(2) の行列

要素が `ZMod<2>` のときは、`neo/base/core/linalg/gf2_matrix.hpp` を include すると、中が bit を 64 bit の語に詰めた実装になります ([BitMatrix](BitMatrix.md) と同じものです)。`SegmentTree` が構造体に合わせて速い木を選ぶのと同じ作りで、`gf2_matrix.hpp` の特殊化が中身を替えます。`gf2_matrix.hpp` を include しないで `Matrix<ZMod<2>>` を使うと、`gf2_matrix.hpp` を include するように案内する `static_assert` で止まります。法を実行時に決める `ZMod<0>` は、2 にしても要素ごとの実装のままです。

コンストラクタ (`(h, w)`、`(h, w, v)`、`vector<vector<T>>`、初期化子の並び)、`identity`、`height`、`width`、`+=`、`-=`、スカラー倍と `*=`、`+`、`-`、両側からのスカラー倍、行列の積と `*=`、`vector<ZMod<2>>` との積、`pow`、`transpose`、`submatrix`、`submatrix_rm`、`==`、`!=` は、`Matrix<X>` と同じ名前と意味で使えます。足し算と引き算は XOR で、スカラー倍は 0 なら零行列、1 ならそのままです。`a[i][j]` は bit の代理を返し、`ZMod<2>` でも `bool` でも読めて、`ZMod<2>`、`bool`、整数を代入でき、`+=` と `-=` は XOR になります。代理どうしと、代理と `ZMod<2>`、代理と整数 (bool を含む) の `+`、`-`、`*` は `ZMod<2>` を返し、単項の `-` も `ZMod<2>` を返します。要素ごとの実装で `a[i][j]` を `ZMod<2>` の値として使ったときと同じ値になります。この代理も読み書きのメンバが `&&` 付きなので、`auto x = a[i][j]; x = 1;` のようには使えません。

`BitMatrix` にしか無い口 (各行を文字列で与えるコンストラクタ、`transposed_from`、`to_strings`、`get`、`set`、`flip`、`row_words`、`words`) は、`Matrix<ZMod<2>>` からも使えます。`transitive_closure` は or と and の推移閉包で GF(2) の演算ではないので、`Matrix<ZMod<2>>` にはありません。

行列式、階数、連立方程式、核、逆行列、余因子行列、パフィアン、上 Hessenberg 形、特性多項式は、[det](../../../algo/compute/linalg/det.md)、[matrix_rank](../../../algo/compute/linalg/matrix_rank.md)、[solve](../../../algo/compute/linalg/solve.md) (`solve`、`solve_with_kernel`、`kernel`)、[inverse](../../../algo/compute/linalg/inverse.md)、[adjugate](../../../algo/compute/linalg/adjugate.md)、[pfaffian](../../../algo/compute/linalg/pfaffian.md)、[characteristic_polynomial](../../../algo/compute/linalg/characteristic_polynomial.md) (`hessenberg`、`characteristic_polynomial`) と同名の自由関数を `Matrix<ZMod<2>>` に対して呼べます。これらの多重定義は [gf2_matrix](gf2_matrix.md) が置きます。これらのヘッダと一緒に include したときも、template の汎用の版ではなく `Matrix<ZMod<2>>` を受ける版が選ばれます。

`det_of_first_degree_poly_mat` と、[matrix_closure](matrix_closure.md) の `closure`、`closure_with_cycle` は `Matrix<ZMod<2>>` では組めません (行列の中身の配列 `a` や `h` を直に読むためです)。`MinimalPolynomial` は行列を直接は受けませんが、`[&](std::vector<ZMod<2>> v) { return a * v; }` のようなラムダを渡せば使えます。

`SquareMatrix<ZMod<2>, N>` は、これまでどおり要素ごとの実装です。

## 中身

タイルの核は、procon-judge の yosupo-pow-of-matrix の zmod_tile の核を、実行時の法と長方形の行列に広げたものです。B を 8 列ずつの帯に詰め直し、B の行の 8 個を 1 回読んで、偶数番目はそのまま vpmuludq に渡します。奇数番目は、x86 では 4 byte ずらした番地から読み直して渡します。vpmuludq は 64 bit の各々の下の 32 bit しか見ないので、ずらす命令が要りません。yosupo-matrix-product の zmod_strassen_hpo で、Intel の 3 機種では 3% から 5% 速く、AMD では変わりませんでした。SIMDe の道では読み直すほうが遅いので、32 bit ずらします。和は u64 の 8 本 (4 行 × 偶奇) に足し、8 段ごとに、最上位の bit が立っていれば $2M \cdot 2^{32}$ を引いて $2^{63}$ 未満に保ちます。最後は、$M$ が奇数なら和を $2^{32}$ の位で 1 回畳んでから Montgomery の還元で $2^{32}$ で割り、$2^{64} \bmod M$ を掛けて戻します。$M$ が偶数なら和を 1 つずつ Barrett で還元します。

Strassen の再帰は yosupo-matrix-product の zmod_winograd_hpo を、実行時の奇数の法に広げたものです。1 辺 64 のブロックを Morton 順に並べ、ブロックの積を同じタイルの形で求めます。再帰の中は足し算と引き算だけなので、どのブロックも同じ $2^{-32}$ 倍を持ち、最後に戻します。7 回の積は Winograd の形で、1 段の足し算と引き算は 15 回です (Strassen の形は 18 回)。並べ方は Boyer、Dumas、Pernet、Zhou (2009) の表 1 の、作業の領域 2 つで $C = AB$ を求める順です。作業の配列 (1024 次で 16 MB) は 1 つの領域にまとめ、Linux では huge page を頼んで先にページを用意させます。頼まない領域を 4 KB のページに置く判定機では、このページを初めて触る分が 7 ms ほどかかっていました。

A の行の写し、B の帯への詰め直し、Strassen のブロックの並べ替えでは、値を AVX2 で 8 個ずつ読み、$M$ 以上なら $M$ を引いて写します。x64 の GCC 15 は、`ZMod` の配列と書き込み先の配列が重なりうるので、1 個ずつのループをベクトル化しませんでした。

行列の値を持つ配列を huge page に置くのも同じ理由です。matrix-product の lib-neo は、4 MB の行列を 3 つ (入力の 2 つと答え) 作るので、`std::vector<T>` に持つ形では写し元より 9 ms 遅くなっていました。

Frobenius 標準形の道は yosupo-pow-of-matrix の zmod_frob を、静的な素数の法と `ZMod<0>` の素数の法に広げたものです。乱数のベクトルから Krylov の鎖を作り、それまでの鎖の張る空間に入ったところで止めて、関係から鎖の多項式を読みます。前の鎖の成分が残れば、それを鎖の多項式で割って始めのベクトルから引き、鎖を作り直します。A を同伴行列を並べたブロック対角の形 $F$ に直し、$A^K = T F^K T^{-1}$ を 2 回のタイルの積で求めます。写し元は鎖ごとに乱数を選び直していましたが、法が小さいと前の鎖が最小多項式の次数を外して割り切れなくなり、法 2 の乱択の行列で 3 割ほどが二分累乗に落ちていました。そこで、法が 1024 未満なら乱数のベクトルを 4 本試して鎖の最も長いものを選び、割り切れなければ最初からやり直します (法が小さければ 8 回、大きければ 2 回まで)。それでも駄目なら二分累乗にします。法が素数かどうかは、底 2、7、61 の Miller-Rabin で調べます。静的な法ならコンパイル時に、`ZMod<0>` なら最後に調べた法の結果を覚えておきます。鎖を作る内積は、最後に 4 本の和を $2^{32}$ の位で 2 回畳んでから u64 のまま足し、剰余を 1 回だけ取ります。`ZMod` の足し算 ($2M$ 以上なら引く) と `val()` でまとめると、x64 の GCC がその比べを分岐にして予測を外します。EPYC 7763 の x64-gcc では、その形で yosupo-pow-of-matrix の合計が 7% 増えていました (procon-judge の run 42351839787)。

`MinPlus<int>` と `MaxPlus<int>` のタイルは、procon-judge の cf-147-b の maxplus_tile2 を写したものです。行と列を広げた `int` の配列に写し ($O(n^2)$、写す配列は呼び出しをまたいで使い回します)、B を 16 列の帯ごとに k の向きに読んで、答えの行列に直接書きます。k ごとに B の 2 本を読み、A の 4 個を広げて、vpaddd と vpminsd (vpmaxsd) を 8 本ずつ行います。k のループは 2 回ずつ展開し、k ごとに 8 本の和を空の asm に通します。通さないと x64 の GCC 15 は、和を毎回別のレジスタに求めてから戻す vmovdqa を 8 本付け、1 本はスタックにも書いていました。cf-147-b は、300 次の max-plus の行列の 2 の冪と、上の bit から掛ける積を求める問題です。EPYC 7763 の x64-gcc で、maxplus_tile2 は 19.68 ms、空の asm のないタイルは 28.28 ms、i-k-j の lib-neo は 39.09 ms でした (run 42356059466)。積ごとに写す配列と答えの配列を確保していた形 (115be19) の lib-neo は 32.88 ms でした (run 42358246339)。写す配列を使い回して答えの行列に直接書く今の形は、EPYC 9V74 の x64-gcc で 20.11 ms、同じ回の maxplus_tile2 は 17.92 ms です (run 42360735221)。残りの差は、積ごとの範囲の判定と、別の一巡で INF に直す分と見ています。どちらも x64 の GCC 15 が 1 個ずつのスカラーにしていたので、`neo/base/core/algebra/semiring.hpp` の中で 8 個ずつにしました。arm では、SIMDe のタイルが arm の gcc で i-k-j の 2 倍以上遅かったので (Neoverse-N2 の run 42353789021)、i-k-j のままにします。

写し元の CI の記録は、x64-gcc で次のとおりです。yosupo-matrix-product の zmod_winograd_hpo は EPYC 7763 で 49.80 ms でした (run 41412829910)。同じ回の zmod_strassen は 62.77 ms、Library Checker の首位の写しは 72.59 ms、今の Library は 887.54 ms です。yosupo-pow-of-matrix の zmod_frob は EPYC 9V45 で 6.21 ms (106 倍) でした。この行列を呼ぶ lib-neo の提出は、手元の M2 (SIMDe) で写し元と並びました。matrix-product の最大のケースは 82.1 ms と 79.8 ms、pow-of-matrix は 11.0 ms と 10.8 ms です。matrix-product の 22 ケースの合計は 370.6 ms と 477.9 ms で、辺 600 から 800 の長方形を、1024 まで広げずタイルで掛ける分だけ短くなっています。手元で決めた切り替えの大きさは、x64 では測り直していません。

C++20 以上が要ります。
