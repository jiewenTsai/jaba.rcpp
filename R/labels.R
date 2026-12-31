# 元素的名稱：b[3]，有標籤的模型是 b[item03]。coef()、summary()、抽樣值與訊息都用這裡的名稱。
#
# 標籤來自資料裡的 factor 或文字索引，或 cond_model(coords = )，存在 cm$labels：
# 每個變數一個 list，一軸一個（沒有標籤的軸是 NULL）。
# 矩陣寫 L[3,2]，有標籤時 L[item03,2]：沒有標籤的軸用編號。和其他引擎相同（jaba.graph::graph_name_elements()）。

# n 是元素個數。cm 省略時、或 n 不是那個變數的長度時，用編號
elem_names <- function(v, n, cm = NULL) {
  if (n == 1) return(v)
  plain <- sprintf("%s[%d]", v, seq_len(n))
  labels <- cm$labels[[v]]
  x <- cm$values[[v]]
  dims <- dim(x) %||% length(x)
  if (length(x) != n || is.null(labels) && length(dims) < 2L) return(plain)
  has <- vapply(seq_along(dims), \(a) length(labels) >= a && length(labels[[a]]) == dims[a], logical(1))
  if (!any(has) && length(dims) < 2L) return(plain)
  axes <- lapply(seq_along(dims), \(a) if (has[a]) as.character(labels[[a]]) else as.character(seq_len(dims[a])))
  sprintf("%s[%s]", v, do.call(paste, c(expand.grid(axes, stringsAsFactors = FALSE), sep = ",")))
}

element_names <- function(var, x, cm = NULL) elem_names(var, length(x), cm)

# 區塊的名稱：cond_plan() 把名稱存在 b$labels。n 不是元素個數時（log 比之類的座標）用編號
block_names <- function(b, n = b$n_elem) {
  if (length(b$labels) == n) b$labels else elem_names(b$var, n)
}

# 人的編號，有標籤時是標籤
unit_column <- function(cm, v, n) {
  labels <- cm$labels[[v]]
  if (length(labels) >= 1 && length(labels[[1]]) == n) as.character(labels[[1]]) else seq_len(n)
}
