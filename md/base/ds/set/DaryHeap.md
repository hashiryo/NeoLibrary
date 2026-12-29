---
title: d 分ヒープ (添字つき)
documentation_of: ../../neo/base/ds/set/DaryHeap.hpp
---

頂点に 1 つずつ鍵を持つ、添字つきの d 分ヒープです。鍵を下げる操作ができ、最小の (鍵, 頂点) から取り出せます。同じ頂点を押し直しても、ヒープの中の項目は増えません。

```cpp
template <class Key, int D = 4> class DaryHeap;  // Key は比べられる型なら何でもよい
explicit DaryHeap(int n = 0);                   // 頂点は 0 以上 n 未満
bool empty() const;
int size() const;
void push_or_decrease(int v, Key key);  // v がヒープにあれば鍵を下げ、無ければ積む
std::pair<Key, int> pop();              // 最小の (鍵, 頂点)
```

`push_or_decrease(v, key)` の `key` は、`v` がすでにヒープにあるときは今の鍵より小さくしてください。同じ鍵はかまいません (大きい鍵を渡すと `assert` で止まります)。`pop` は空のときは呼ばないでください。

`push_or_decrease` は親をたどるので $O(\log_D n)$ です。`pop` は根を最後の要素で置き換えて、子を D 個見ながら下りるので $O(D \log_D n)$ です。D を大きくすると木が浅くなり、1 段あたりは重くなります。既定の 4 は、procon-judge の yosupo-shortest-path の書き比べで 2 より速かった値です。

Dijkstra からは次のように呼びます。同じ頂点は 1 つしか入らないので、古い項目を読み飛ばす行は要りません。

```cpp
DaryHeap<unsigned long long, 4> h(n);
std::vector<unsigned long long> d(n, INF);
d[s]= 0, h.push_or_decrease(s, 0);
while(!h.empty()) {
  const auto [dv, v]= h.pop();
  for(int k= start[v]; k < start[v + 1]; ++k) {
    const int u= to[k];
    const unsigned long long nd= dv + wt[k];
    if(nd < d[u]) d[u]= nd, h.push_or_decrease(u, nd);
  }
}
```

同じ頂点を何度も押し直す形では、d 分ヒープが [RadixHeap](RadixHeap.md) より 1 割ほど速いです (procon-judge の yosupo-shortest-path の書き比べで、Xeon 6975P-C の x64-gcc の spfa_killer が 25.5 ms と 29.2 ms)。星のように中心から一度に広がる形は、radix heap のほうが 3 倍近く速いので、そちらを選びます。
