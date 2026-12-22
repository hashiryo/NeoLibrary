---
title: 線形漸化式の第 k 項
documentation_of: ../../neo/algo/compute/poly/linear_recurrence.hpp
---

$[x^k] P(x)/Q(x)$ と、定数係数の線形漸化式の第 k 項を、Bostan–Mori の方法で求めます。同じ形で、$[x^k]$ から m 項続けて求める範囲版もあります。

```cpp
template <class T, class Conv> T div_at(std::vector<T> P, std::vector<T> Q, unsigned long long k);
template <class T, class Conv> std::vector<T> div_at_range(std::vector<T> P, std::vector<T> Q, unsigned long long k, int m);
template <class T, class Conv> T linear_recurrence(const std::vector<T>& c, const std::vector<T>& a, unsigned long long k);
template <class T, class Conv> std::vector<T> linear_recurrence_range(const std::vector<T>& c, const std::vector<T>& a, unsigned long long k, int m);
```

`div_at` と `div_at_range` には $Q(0)$ が可逆な $Q$ を渡します。`div_at_range` は $[x^k], [x^{k+1}], \ldots, [x^{k+m-1}]$ の m 項を返します。範囲版の 2 つは、$k + m \le 2^{64} - 2$ でないと assert で止まります (窓の終わり $k + m$ の次の項を、段を下ろすときの $(r + 1) / 2$ に使うため)。`linear_recurrence` は、$a_n = \sum_{j=1}^{d} c_j a_{n-j}$ ($n \ge d$) の第 k 項を返します。`c[j - 1]` が $c_j$ で、`a` には初項の $d$ 個を渡します。`a` が長ければ先頭の $d$ 個を使い、k が `a` の範囲なら `a[k]` をそのまま返します。`linear_recurrence_range` は、同じ並びで第 k 項から m 項を返します。並びは今の Library の `linear_recurrence` と同じです。

`T` は可換環で、`ZMod` の法が合成数でもかまいません。割り算は、最初に $Q(0)$ の逆元を掛けるときだけです。`Conv` は畳み込みの核で、省くと `T` の既定の核になります。

$Q$ の次数を $d$ として、$d$ が 40 以下なら $O(d^2 \log k)$ で FFT を使いません。$d$ が 41 以上なら畳み込みの共通の口 (`convolve_range`) を使って $O(M(d) \log k)$ です。範囲版は、1 項のときの $\log k$ に加えて窓の長さの分が要ります。$d$ が 41 以上のとき $O(M(d) \log k + M(d + m))$、$d$ が 40 以下のとき $O(d^2 \log k + d(d + m))$ です。

## 中身

1 段で $Q(x) Q(-x) = V(x^2)$ と、$P(x) Q(-x)$ の偶数部か奇数部を作り、k を半分にします。$Q = E(x^2) + x O(x^2)$ と $P = P_e(x^2) + x P_o(x^2)$ に分けると、$V(y) = E(y)^2 - y O(y)^2$ です。$P(x) Q(-x)$ の偶数部と奇数部は、それぞれ $P_e E - y P_o O$ と $P_o E - P_e O$ になります。半分の大きさの積 4 回で 1 段進みます。

$d$ が 41 以上で、核が変換の口を持つとき (単独の NTT の核) は、$P$ と $Q$ を長さ $l$ ($2d$ 以上の 2 冪) の変換で持ったまま段を回します。`graeffe` で $P(x) Q(-x)$ と $Q(x) Q(-x)$ の要る偶奇の項を長さ $l/2$ の変換のまま取り ([ntt_graeffe.md](../../../base/core/convolve/ntt_graeffe.md))、そこから次の段の長さ $l$ の変換を `doubling` で作ります ([ntt_tree.md](../../../base/core/convolve/ntt_tree.md))。係数に戻すのは最後だけです。1 段の変換は、$P$ と $Q$ のそれぞれについて長さ $l/2$ の変換 2 本分で、半分の大きさの積 4 回 (長さ $l$ の変換 6 本) より軽くなります。$d$ が 2 の冪のときは $Q(x) Q(-x)$ の最高次の項だけが折り返しますが、その係数は $q_d^2$ と分かっているので、引いて戻します。
核が変換の口を持たないとき (多素数の CRT など) は、4 回の積を `convolve_range` で取ります。$E^2$ と $O^2$ は同じ配列を 2 回渡して核の 2 乗の道に乗せます。
どちらの道も、k が $Q$ の次数より小さくなったら、$Q$ の逆数を k + 1 項作って内積で出します。

範囲版は、1 項のときと違って段を回すだけでは出せません。1 段は片方の偶奇の項しか残さないので、m 項の窓は両方の偶奇にまたがるからです。そこで、まず $1/Q$ の係数のうち $k - \deg P$ から $k + m - 1$ までの窓を求め、$P$ との積で m 項を取ります。$1/Q$ の窓は次のように半分ずつ下ろします。

$g = E(x^2) + x O(x^2)$、$W(y) = E(y)^2 - y O(y)^2$ とすると、$1/g$ の偶数番目は $E/W$、奇数番目は $-O/W$ で、どちらも同じ分母 $W$ を持ちます。したがって、$1/W$ の窓を 1 回再帰して求めれば、$E$ と $O$ を掛けて両方の偶奇が作れます。$E$ を掛ける分だけ分母の窓は手前から要るので、窓の始まりは半分にしたあとさらに $E$ の次数だけ戻します。窓が先頭に届いたら ($l < |g|$)、先頭 r 項の逆元を作って切ります。

$E^2$ と $y O^2$ の 2 回の積で $W$ を作り、$E T$ と $O T$ の 2 回の積で窓を埋めるので、1 段あたりの積は 4 回です。段の数は $\log(k/d)$ で、窓の長さは 1 段ごとに半分になりながら $d$ に近づくので、全部で $O(M(d) \log k + M(d + m))$ です。

$d$ が 40 以下のときは、積を `convolve_naive` と同じ核で回します。短い側が 16 以下ならスカラーの道を通ります。作業の配列は呼び出しをまたいで使い回します。次数が 15 以下なら、入口からスタックの配列だけで回し、$P(x) Q(-x)$ と $Q(x) Q(-x)$ の要る偶奇の項だけを、出力を 1 つずつ u64 の和で求めます。次数の小さい問いをたくさん聞くとき (yuki-658 は次数 4 を何万回も聞きます)、配列を取る手間と核を呼ぶ手間がかかりません。範囲版の小さい次数の道は、この速い道を通らず、素朴な積と漸化式で逆元を作ります。

procon-judge の self-poly-kth-term (次数 3000 以下、mod 998244353) で書き比べた bmo を写し、次数の小さい道を足しました。Xeon 6975P-C の x64-gcc (run 44256846647) で、この形の最大は 92.94 ms でした。写し元の bmo は 156.61 ms、今の Library は 1111.20 ms です。

範囲版は、procon-judge の yosupo-consecutive-terms-of-linear-recurrent-sequence (d は 10 万以下、k は $10^{18}$ 以下、m は 50 万以下) で写し (yosupo_391482.cpp) と比べています。写しも $1/Q$ の窓を偶奇に分けて下ろしますが、$1/(EO)$ を再帰して $E$ と $O$ を後から掛ける形で、1 段あたりの積を減らしています。
