---
title: tuple の成分ごとの四則 (Pointwise)
documentation_of: ../../neo/base/core/algebra/Pointwise.hpp
---

複数の型の値を成分に持つ tuple に、成分ごとの四則を付けます。ハッシュの値を 2 つの法で持つ、といった使い方をします。

```cpp
template <class... Ks> struct Pointwise: std::tuple<Ks...> {
 static constexpr int N= sizeof...(Ks);
 using Self= Pointwise;
 using std::tuple<Ks...>::tuple;            // Pointwise(a, b) で作る
 template <class T> Pointwise(const T& v);  // 全成分を v で埋める
 Self& operator+=(const Self& r);           // -=、*=、/= も
 Self operator+(const Self& r) const;       // -、*、/ も
};
```

`std::tuple<K1, K2>` を継承しているので、`std::tuple<K1, K2>&` として `std::get<0>(x)` や `std::tie(a, b) = x` がそのまま使えます。`auto [a, b] = x;` の構造化束縛は使えません (`std::tuple_size` が `Pointwise` に対して定義されていないため)。`std::tuple<K1, K2>& t = x; auto [a, b] = t;` のように、tuple への参照に束縛してから分解してください。四則は成分ごとで、成分の型はそれぞれの演算子を持っている必要があります。

```cpp
using K= Pointwise<ZMod<998244353>, ZMod<1000000007>>;
K x= {ZMod<998244353>(2), ZMod<1000000007>(3)};
x+= K(1);  // 2 つの成分に 1 ずつ足す
```

成分の数を $k$ とすると、1 回の四則は $O(k)$ 回の演算です。どの操作も呼ぶ側に展開させます。
