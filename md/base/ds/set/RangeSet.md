---
title: 区間の集合
documentation_of: ../../neo/base/ds/set/RangeSet.hpp
---

閉区間 `[l, r]` の集合です。区間を入れる、除く、点や区間を含む区間を引く、本数を数える、列挙する、ができます。重なる区間は併合し、`merge` が true なら隣接する区間も併合します。

```cpp
template <class Int, bool merge = true> class RangeSet;
struct Section { Int l, r; Int length() const; operator bool() const; };  // 空なら l > r
size_t size() const;                                  // 区間の本数
Section covered_by(Int l, Int r) const;                // [l, r] を含む区間。無ければ空
Int insert(Int l, Int r);                             // 入れて、新しく覆われた点の数
Int insert(Int x);                                    // 点を入れる (insert(x, x))
Int erase(Int l, Int r);                              // 除いて、覆われなくなった点の数
Int erase(Int x);                                     // 点を消す (erase(x, x))
Int mex(Int x) const;                                 // x 以上で集合に無い最小の値
// begin() / end() で区間を列挙できる
```

`insert` と `erase` が返す点の数と `Section::length()` は、`Int` に収まらないときは折り返した値になります (座標が型の端まであっても、集合そのものは正しく保ちます)。

計算量は、どれも区間の本数を $M$ として $O(\log M)$ です (併合や分割で消える区間の分だけ、償却で $O(\log M)$)。`mex` だけは、`merge` が false で隣接する区間が続くとき、辿る区間の本数だけ余分にかかります。

`mex(x)` は x 以上で集合に無い最小の値を返します。x が区間に含まれていればその区間の右端 + 1、含まれていなければ x です。`merge` が false で隣接する区間が別々に残っているときは、右に続く区間も辿ります。

## 中身

区間を左端を鍵にした map に、重ならない形で持ちます。節の確保は [NodeAlloc](../../core/util/node_alloc.md) (同じ型の集合の全部で共有する領域) から行うので、集合を何十万個も並べて使えます。入れる区間が既存の区間に収まっているときは何もせずに返り、右へ伸ばすだけなら値を書き換えるので、確保と解放が減ります。

procon-judge の abc228-d、aoj 2880、abc256-d で、今の Library の RangeSet (std::set に前後の番兵を入れる形) と並びます。
