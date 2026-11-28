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
Int erase(Int l, Int r);                              // 除いて、覆われなくなった点の数
// begin() / end() で区間を列挙できる
```

計算量は、どれも区間の本数を $M$ として $O(\log M)$ です (併合や分割で消える区間の分だけ、償却で $O(\log M)$)。

## 中身

区間を左端を鍵にした map に、重ならない形で持ちます。ノードの確保はプール (`std::pmr`) から行います。入れる区間が既存の区間に収まっているときは何もせずに返り、右へ伸ばすだけなら値を書き換えるので、確保と解放が減ります。

procon-judge の abc228-d、aoj 2880、abc256-d で、今の Library の RangeSet (std::set に前後の番兵を入れる形) と並びます。
