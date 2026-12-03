#pragma once
#include <algorithm>
#include <vector>
// 列を昇順に並べ、重複を除く。compress の核 (AVX2 のネットワーク) は、小さい列や 64 bit の型では std::sort より重いことが
// あるので、値の列を並べて重複を除くだけの所はこちらを使う。std::sort と std::unique と erase をその場で書いたのと同じで、
// 展開されれば機械語も変わらない。
// [first, last) を並べ、重複を除いた終わりを返す版 (残すべきでない要素は前に詰めるだけで、列は縮めない)。
template <class It> [[gnu::always_inline]] inline It sort_unique(It first, It last) {
 std::sort(first, last);
 return std::unique(first, last);
}
// 列 a を並べ、重複を除いて縮める。
template <class T> [[gnu::always_inline]] inline void sort_unique(std::vector<T>& a) {
 std::sort(a.begin(), a.end());
 a.erase(std::unique(a.begin(), a.end()), a.end());
}
// 比べ方 cmp で並べ、cmp の同値 (どちらも小さくない) どうしを同じとみなして除く。
template <class T, class Cmp> [[gnu::always_inline]] inline void sort_unique(std::vector<T>& a, Cmp cmp) {
 std::sort(a.begin(), a.end(), cmp);
 a.erase(std::unique(a.begin(), a.end(), [&](const T& x, const T& y) { return !cmp(x, y) && !cmp(y, x); }), a.end());
}
