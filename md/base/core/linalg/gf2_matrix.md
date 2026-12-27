---
title: GF(2) の行列 (Matrix<ZMod<2>>)
documentation_of: ../../neo/base/core/linalg/gf2_matrix.hpp
---

`Matrix<ZMod<2>>` を、[BitMatrix](BitMatrix.md) の bit の実装で使えるようにする特殊化です。[Matrix](Matrix.md) の主のテンプレートと同じ使い方ができ、中は bit を 64 bit の語に詰めて持ちます。

```cpp
template <> struct Matrix<ZMod<2>>;
```

このヘッダを include すると、`Matrix<ZMod<2>>` の特殊化と、`det`、`matrix_rank`、`solve`、`solve_with_kernel`、`kernel`、`inverse`、`adjugate`、`pfaffian`、`hessenberg`、`characteristic_polynomial` の GF(2) 版の多重定義が使えます。`Matrix.hpp` だけを include して `Matrix<ZMod<2>>` を使うと、主のテンプレートの `static_assert` で止まります。

コンストラクタ (`(h, w)`、`(h, w, v)`、`vector<vector<T>>`、初期化子の並び)、`identity`、`height`、`width`、`+=`、`-=`、スカラー倍と `*=`、`+`、`-`、両側からのスカラー倍、行列の積と `*=`、`vector<ZMod<2>>` との積、`pow`、`transpose`、`submatrix`、`submatrix_rm`、`==`、`!=` は、`Matrix<X>` と同じ名前と意味で使えます。足し算と引き算は XOR で、スカラー倍は 0 なら零行列、1 ならそのままです。

`a[i][j]` は bit の代理を返し、`ZMod<2>` でも `bool` でも読めて、`ZMod<2>`、`bool`、整数を代入でき、`+=` と `-=` は XOR になります。代理どうしと、代理と `ZMod<2>`、代理と整数 (bool を含む) の `+`、`-`、`*` は `ZMod<2>` を返し、単項の `-` も `ZMod<2>` を返します。要素ごとの実装で `a[i][j]` を `ZMod<2>` の値として使ったときと同じ値になります。代理はその式の中でしか使えず、`auto x = a[i][j]; x = 1;` のようには使えません。

```cpp
Matrix<ZMod<2>> a, b;
ZMod<2> s = a[0][0] + b[1][2];   // XOR。要素ごとの Matrix と同じく ZMod<2>
ZMod<2> t = a[0][0] * 1;         // AND
```

`BitMatrix` にしか無い口 (各行を文字列で与えるコンストラクタ、`transposed_from`、`to_strings`、`get`、`set`、`flip`、`row_words`、`words`) は、`Matrix<ZMod<2>>` からも使えます。`transitive_closure` は or と and の推移閉包で GF(2) の演算ではないので、`Matrix<ZMod<2>>` にはありません。

行列式、階数、連立方程式、核、逆行列は、[det](../../../algo/compute/linalg/det.md)、[matrix_rank](../../../algo/compute/linalg/matrix_rank.md)、[solve](../../../algo/compute/linalg/solve.md) (`solve`、`solve_with_kernel`、`kernel`)、[inverse](../../../algo/compute/linalg/inverse.md) と同名の自由関数を `Matrix<ZMod<2>>` に対して呼べます。中は `BitMatrix` の同じ名前の関数です。これらのヘッダと一緒に include したときも、template の汎用の版ではなく `Matrix<ZMod<2>>` を受ける版が選ばれます。

余因子行列、パフィアン、特性多項式も、[adjugate](../../../algo/compute/linalg/adjugate.md)、[pfaffian](../../../algo/compute/linalg/pfaffian.md)、[characteristic_polynomial](../../../algo/compute/linalg/characteristic_polynomial.md) と同名で呼べます。どれも行を語ごとの XOR で消すので $O(n^3 / 64)$ です。

特殊化には、`using M` と、データメンバ `h`、`w`、`a`、`BitMatrix` の `det()` などのメンバは出していません。GF(2) の閉包 (`closure`) も置いていません。
