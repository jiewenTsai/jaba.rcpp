// 使用者的步驟（R/own_step.R）從 C++ 呼叫 target() 時，亂數的狀態在 C++ 那邊，R 的 .Random.seed 是舊的。
// Rcpp 函數進場時都會重讀 .Random.seed，所以 target() 一呼叫到編譯的概似，使用者接下來的亂數就會重複。
// 算 target() 的期間不讓 Rcpp 讀寫亂數狀態
#include <Rcpp.h>

// [[Rcpp::export(name = ".hold_rng", rng = false)]]
void hold_rng(bool on) {
  if (on) Rcpp::internal::beginSuspendRNGSynchronization(); else Rcpp::internal::endSuspendRNGSynchronization();
}
