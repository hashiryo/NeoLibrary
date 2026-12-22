#pragma once
#include <vector>
// 1/i の表 iv[i] (1 <= i < n、iv[0] = 0)。K は体で、1 から n - 1 までが逆元を持つこと (ZMod なら法は n 以上の素数)。
// 前からの積を置き、全体の積の逆元 1 つから後ろ向きに戻す。1 本の列で回すと前の積を待つ分だけ遅いので、i mod 8 ごとの 8 本に分ける。
template <class K> std::vector<K> inverse_table(int n) {
 std::vector<K> iv(n);
 K a[8];
 for (K& x: a) x= K(1);
 for (int i= 1; i < n; ++i) iv[i]= a[i % 8], a[i % 8]*= K(i);
 for (K& x: a) x= x.inv();
 for (int i= n - 1; i > 0; --i) iv[i]*= a[i % 8], a[i % 8]*= K(i);
 return iv;
}
