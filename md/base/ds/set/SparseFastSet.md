---
title: まばらな整数の集合 (64 分木)
documentation_of: ../../neo/base/ds/set/SparseFastSet.hpp
---

0 以上 n 未満の整数の集合で、n が $10^9$ ほどと大きく、要素がまばらなときの形です。口は [FastSet](FastSet.md) と同じです。

```cpp
explicit SparseFastSet(int n = 0);  // 空の集合
bool contains(int i) const;
void insert(int i);
void erase(int i);
int next(int i) const;  // i 以上で最小の要素。無ければ -1
int prev(int i) const;  // i 以下で最大の要素。無ければ -1
int xor_min(int x) const;  // y xor x が最小になる要素 y。空なら -1
int xor_max(int x) const;  // y xor x が最大になる要素 y。空なら -1
```

`contains`、`insert`、`erase` は $0 \le i < n$ で使います。`next` と `prev` には範囲の外の i も渡せます。

## メモリ

値の範囲で決まる分は $n / 128$ byte ($n = 2^{30}$ で 8 MB と、上の段の 0.3 MB) です。ほかに、値が 2 個以上入った 512 個の区切りごとに 64 byte を使います。同じ範囲の [FastSet](FastSet.md) は葉の段だけで $n / 8$ byte ($n = 2^{30}$ で 128 MB) です。

## 中身

値を 512 個ずつの塊に区切り、塊ごとの表に「空」「値が 1 つだけ (その下 9 bit)」「512 bit の塊の番号」のどれかを持ちます。値が散らばると多くの塊は値が 1 つなので、塊を作らずに表だけで済みます。空になった塊は使い回します。

空でない塊の番号は、4 段の 64 分木の bitset に持ちます。$n \le 2^{31} - 1$ なら塊は $2^{22}$ 個以下なので、4 段で足ります。`xor_min` と `xor_max` は、根から段ごとに、立っている子の番号と x の対応する bit の xor が最小 (最大) の子へ下ります。

## 測った値

procon-judge の yosupo-set-xor-min ($Q = 5 \times 10^5$、値は $2^{30}$ 未満) の CI の x64 (EPYC 9V45) の最大は、gcc で 10 ms、clang で 8 ms、メモリは 21 MB でした。[FastSet](FastSet.md) の提出は 39、38 ms と 144 MB です。同じ作りを自前で書いた提出 (bit64) は 18、12 ms でした。手元 (Apple M2) では 11〜12 ms で、FastSet は 21〜27 ms です。
