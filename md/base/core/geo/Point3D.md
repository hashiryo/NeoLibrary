---
title: 3 次元の点
documentation_of: ../../neo/base/core/geo/Point3D.hpp
---

3 次元の点 `Point3D<K>` と、その和・差・スカラー倍、内積・外積、4 点の向き `orient3d` を置きます。`K` は整数型を想定しています。整数なら向きの判定は exact になり、浮動小数の型も通りますが向きの判定は exact ではありません。

```cpp
template <class K> struct Point3D {
  K x, y, z;
  Point3D(K x = K(), K y = K(), K z = K());
  // +, -, 単項 -, スカラー倍, +=, -=, *=, /=
  bool operator<(const Point3D& p) const;   // 座標の辞書式
  bool operator==(const Point3D& p) const;  // 座標が同じ
  template <class In> static Point3D read(In& in);   // in から x、y、z の順に >>
  template <class Out> void write(Out& out) const;   // out に "x y z" の形で <<
};
template <class K> constexpr wide_t<K> dot(const Point3D<K>& p, const Point3D<K>& q);
template <class K> constexpr Point3D<wide_t<K>> cross(const Point3D<K>& p, const Point3D<K>& q);
template <class K> constexpr wide_t<K> orient3d(const Point3D<K>& a, const Point3D<K>& b, const Point3D<K>& c, const Point3D<K>& d);
```

`dot` と `orient3d` は `wide_t<K>` を返し、`cross` は成分を `wide_t<K>` で計算した 3 次元のベクトルを返します。`wide_t<K>` は `Point.hpp` の型で、`int` なら `long long`、`long long` なら `__int128` です。

`orient3d(a, b, c, d)` は $(b-a)\cdot((c-a)\times(d-a))$ で、$\det(b-a, c-a, d-a)$ に等しいです。正なら $d$ は $a$、$b$、$c$ をこの順に見て反時計回りに見える側、つまり法線 $(b-a)\times(c-a)$ が向く側にあります。$a$、$b$、$c$ が外から見て反時計回りの面なら、正が面の外側、0 が面上、負が内側です。

## 座標の上限

座標の絶対値の上限を $B$ とします。差の成分は $2B$ 以下で、行列式は 6 項の和なので上界は $6(2B)^3$ です。`K = long long` のとき `wide_t<K>` は `__int128` で、最大は $1.70 \times 10^{38}$ です。この上界で溢れないのは $B \le 1.5 \times 10^{12}$ までですが、競技プログラミングの問題では座標の絶対値を $10^9$ 以下に抑えると決めて使います。$B = 10^9$ の上界は $4.8 \times 10^{28}$ で、`__int128` に 10 桁の余裕があります。`K = int` のとき `wide_t<K>` は `long long` で、上界が $2^{63}-1$ に収まるのは $B \le 5.7 \times 10^5$ までです。このときは座標の絶対値を $5 \times 10^5$ 以下にします。

`read` と `write` は `Point` と同じ形です。`In` と `Out` をテンプレートにしているので、`Scanner` と `Printer` にも `istream` と `ostream` にも使えます。`operator<` と `operator==` は座標の比較そのもので、EPS を入れません。
