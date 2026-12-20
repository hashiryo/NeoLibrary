---
title: 凸な列の min-plus 畳み込み
documentation_of: ../../neo/algo/optimize/monge/min_plus_convolution.hpp
---

`min_plus_convolution_convex_convex` などの関数は、凸な列どうし、凸と任意、凹と任意の min-plus convolution を作ります。`c[k] = min_{i+j=k} a[i] + b[j]` です。max-plus convolution の関数はありません。max は符号を反転して min で求めます (`max_{i+j=k}(a_i + b_j) = −min_{i+j=k}(−a_i − b_j)`)。

```cpp
template <class T> std::vector<T> min_plus_convolution_convex_convex(const std::vector<T>& a, const std::vector<T>& b);
template <class T> std::vector<T> min_plus_convolution_convex(const std::vector<T>& a, const std::vector<T>& b);
template <class T> std::vector<T> min_plus_convolution_concave(const std::vector<T>& a, const std::vector<T>& b);
std::vector<std::uint32_t> min_plus_convolution_concave_shifted(const std::uint32_t* a, const std::uint32_t* b, int n, int m);
```

`min_plus_convolution_convex_convex` は、a と b の両方が凸 (差分が広義単調増加) のときに使えます。差分の列を併合するので O(n + m) です。

`min_plus_convolution_convex` は、a が凸で b が任意のときに使えます。行 k 列 j の値を a[k-j] + b[j] にすると行の最小の列が行について単調になるので、[分割統治](../../../base/core/util/monotone_minima.md) で作ります。候補の範囲は、行 k の有効な列 [max(0, k-(n-1)), min(m-1, k)] に切り落とします。a[i] + b[j] が `T` に収まる必要があります。

中身は [SMAWK](../../../base/core/util/smawk.md) でも作れます。評価回数は SMAWK のほうが少ないですが、計測では 1 候補 1 評価の分割統治のほうが x64 の gcc と clang の両方で 1.6 倍速かったため、分割統治にしています (記録は algo-notes の notes/dp-optimization.md)。

`min_plus_convolution_concave` は、a が凹 (差分が広義単調減少) で b が任意のときに使えます。列 j を曲線 $f_j(x) = a_{x-j} + b_j$ とみなします。a の傾きが広義単調減少なので、2 列 $j < j'$ の値の差は x について単調になり、包絡は 1 回しか交わりません (この問題の行列は反 Monge で、有効な列の階段の上では行最小の列が行について単調になりません。反例: a = -19 -16 -13 -11 -10 -14、b = -3 -7 -6 -3)。

列を長さ n の塊に切り、塊の中の行を、列の始まりを担当する前向きの走査と、列の終わりを担当する後ろ向きの走査の 2 回で覆います。各 entry は下の entry との交差を持ち、交差は a の傾きの順位の表で挟んでから、8 行ずつの比較の二分法で詰めます。$O((n + m) \log)$ ですが、表の挟みが強いほど詰める回数が減ります。

この覆いは、a の傾きが広義単調減少であることを使っています。傾きが広義単調減少でない入力では、$n m$ が 2^20 以下のときに限り、全域の走査 $O(n m)$ で正確な答えを返します (それより大きいときは走査の答えを返し、範囲外の読み込みはしません)。

整数で値の幅が 32 bit に収まるときは、a と b をそれぞれの最小値で 0 に寄せた値を u32 に入れ、8 行ずつの比較を 8 レーンのベクトルで回します (x86 は AVX2、ほかは SIMDe で同じ道)。32 bit に収まらないときは、値をそのままの型で、傾きと閾値を 128 bit で持って比較をスカラーで回します。浮動小数点数の費用は、前の形 (階段を長いほうの辺で半分に切る分割統治と [monotone_minima](../../../base/core/util/monotone_minima.md)) のままです。

`min_plus_convolution_concave_shifted` は、呼ぶ側が型の直しを計測区間の外で済ませてあるときの口です。a と b はそれぞれの最小値 (amin, bmin) で 0 に寄せた u32 の列で、a は n 個の値の前後 8 個ずつを余白に取った先頭を渡します。返すのは 0 に寄せた答えで、呼ぶ側が amin + bmin を足すと元の値の和になります。中では `min_plus_convolution_concave` と同じ核を直に呼ぶので、最小と最大の走査と u32 への直しをしません。32 bit の道に入る条件 (a の幅 < 2^30、a の幅 + b の幅 + n + m < 2^31) を満たすことは呼ぶ側の責任で、この口では確かめません。

## 使い方

```cpp
std::vector<long long> c = min_plus_convolution_convex(a, b);            // a が凸、b は任意
std::vector<long long> d = min_plus_convolution_convex_convex(a2, b2);  // a2 も b2 も凸
std::vector<long long> e = min_plus_convolution_concave(a3, b3);        // a3 が凹、b3 は任意
// 最小値で 0 に寄せた u32 の列を持っているとき (a4 は両側 8 個の余白つき)
std::vector<std::uint32_t> f = min_plus_convolution_concave_shifted(a4, b4, n, m);
```

procon-judge の min_plus_convolution_convex_convex で、併合は今の Library の monotone_minima より 7.4 倍速かったです。記録は algo-notes の notes/dp-optimization.md にあります。
