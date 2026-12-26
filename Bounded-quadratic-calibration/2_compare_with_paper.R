# STEP 2. Compares YOUR tables (results/tables/) with the numbers printed in the paper
# (paper_tables/). Nothing is computed or changed here.  Run:  source("2_compare_with_paper.R")

local({
  tabs <- c("Table_2", "Table_3", "Table_4", "Table_5", "Table_6", "Table_S3", "Table_S4", "Table_S5")
  # numbers in a LaTeX row, without those that belong to labels such as q_i=d_i^{-2}
  numbers <- function(x) {
    x <- gsub("\\$q_i[^$]*\\$|\\$L_2\\$|\\\\multicolumn\\{[0-9]+\\}|\\\\emph\\{[^}]*\\}", "", x)
    regmatches(x, gregexpr("-?[0-9]+(\\.[0-9]+)?", x))
  }
  all_same <- TRUE
  for (t in tabs) {
    mine <- file.path("results/tables", paste0(t, ".txt"))
    if (!file.exists(mine)) { cat(sprintf("%-9s not found. Run 1_run_everything.R first.\n", t)); all_same <- FALSE; next }
    a <- readLines(mine); b <- readLines(file.path("paper_tables", paste0(t, ".txt")))
    x <- numbers(a); y <- numbers(b)
    if (length(x) != length(y) || any(lengths(x) != lengths(y))) {
      cat(sprintf("%-9s DIFFERENT LAYOUT: compare the two files by eye\n", t)); all_same <- FALSE; next }
    n <- length(unlist(y)); bad <- which(unlist(x) != unlist(y))
    cat(sprintf("%-9s %4d of %4d numbers equal%s\n", t, n - length(bad), n, if (length(bad)) "   <-- look at these:" else ""))
    if (length(bad)) {
      all_same <- FALSE; row <- rep(seq_along(y), lengths(y))[bad]
      for (j in seq_along(bad)) cat(sprintf("            row %d: yours %s, paper %s\n", row[j], unlist(x)[bad[j]], unlist(y)[bad[j]]))
    }
  }
  cat(if (all_same) "\nEvery number in these tables is the same as in the paper.\n" else
    "\nNot everything is equal. A difference of 1 in the last digit is rounding; anything larger needs a look.\n")
})
