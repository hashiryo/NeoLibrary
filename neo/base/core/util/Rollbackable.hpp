#pragma once
#include <concepts>
// 積んだ履歴の数 (time) と、time() が t だったときの状態に戻す (rollback) を持つ構造の判定。
// 足す操作 (add) は含めないので、構造は要素の型を知らずに済む。
// 時間の上のセグ木 (offline_lifetimes) と、RollbackMo の状態を受ける run が、この口で構造を受ける。
template <class S>
concept Rollbackable= requires(S& s, int t) {
 { s.time() } -> std::convertible_to<int>;
 s.rollback(t);
};
