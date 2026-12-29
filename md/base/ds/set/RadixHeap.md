---
title: radix heap (符号なし整数の鍵)
documentation_of: ../../neo/base/ds/set/RadixHeap.hpp
---

符号なし整数を鍵とするヒープです。小さい鍵の項目から取り出せます。鍵を bit の桶に分けて持つので、1 回の押し込みと取り出しが、ヒープの大きさでなく鍵の bit の数 (32 か 64) にしか依りません。

```cpp
template <class Key, class Value> class RadixHeap;  // Key は 32 bit か 64 bit の符号なし整数、Value は何でもよい
bool empty() const;
int size() const;
void push(Key key, Value value);
std::pair<Key, Value> top();  // 最小の (鍵, 値)
std::pair<Key, Value> pop();
Value peek() const;  // このあと何も push しなければ、次の pop() が返す値
```

前提は、これから押す鍵が、前に取り出した鍵より小さくならないことです (小さい鍵を押すと `assert` で止まります)。Dijkstra の距離のように、取り出す順に鍵が増える場面で使います。同じ鍵の項目は、入れた順の逆に取り出されます。`pop`、`top`、`peek` は空のときは呼ばないでください。

`peek` は、次に取り出す項目の値を、桶を配り直さずに返します。桶 0 が空のときは、次に選ばれる桶を走査して、最小の鍵の項目 (同じ鍵なら最後に入れたもの) を探します。Dijkstra で次に確定させる頂点を先に読んでおく (prefetch する) ために使います。

`push` は $O(1)$ です。`pop` は、桶 0 が空のときに空でない一番下の桶を選び (bit の列から 1 回で分かります)、その桶を走査して最小の鍵を求め、配り直します。1 つの項目が桶を移る回数は鍵の bit の数を超えないので、$n$ 回の操作の合計が $O(n \log C)$ ($C$ は鍵の上限)、償却で 1 回 $O(\log C)$ です。鍵の bit の数が固定 (32 か 64) なので、1 回あたりは定数時間と見てかまいません。

Dijkstra からは次のように呼びます。押し直しで古い項目を消さないので、取り出した鍵が今の距離と違えば読み飛ばします。

```cpp
RadixHeap<unsigned long long, int> h;
std::vector<unsigned long long> d(n, INF);
d[s]= 0, h.push(0, s);
while(!h.empty()) {
  const auto [dv, v]= h.pop();
  if(dv != d[v]) continue;  // 押し直された古い項目
  for(int k= start[v]; k < start[v + 1]; ++k) {
    const int u= to[k];
    const unsigned long long nd= dv + wt[k];
    if(nd < d[u]) d[u]= nd, h.push(nd, u);
  }
}
```

星のように中心から一度に広がる形では、procon-judge の yosupo-shortest-path の書き比べで、radix heap (29.8 ms) が [DaryHeap](DaryHeap.md) の D = 4 (85.1 ms) の 3 分の 1 ほどでした (Xeon 6975P-C の x64-gcc)。同じ頂点を何度も押し直す形は DaryHeap のほうが速いので、そちらを選びます。
