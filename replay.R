# Regenerate values of Data S4 of Mao et al. 2025 (Sci. Adv. 11, eadx5951) with base R:
#   set.seed(1234); z <- rnorm(1000)
# recipes.csv says, per column, where its values start in z (p0, 0-based; R's z[p0 + 1]) and how a
# draw becomes a value (see replay.py).  Prints the same counts as replay.py and exits non-zero on
# any difference from what replay.py expects.

pub <- read.csv("PMC12571087-source-data-s4.csv", encoding = "UTF-8", stringsAsFactors = FALSE)
txt <- setNames(pub$text, paste(pub$sheet, pub$cell, sep = "|"))
rc  <- read.csv("recipes.csv", encoding = "UTF-8", stringsAsFactors = FALSE, na.strings = "")

set.seed(1234)
z <- rnorm(1000)

rnd <- function(x, d) floor(x * 10^d + 0.5 + 1e-9) / 10^d      # round half up

tot_ok <- 0; tot_cells <- 0; tot_bad <- 0; failed <- FALSE
for (i in seq_len(nrow(rc))) {
  r <- rc[i, ]
  tol <- 0.5 * 10^(-r$dec) + 1e-9
  row <- r$row_first; p <- r$p0 + 1                          # p: 1-based index into z
  ok <- 0; n <- 0
  repeat {
    key <- paste(r$sheet, paste0(r$col, row), sep = "|")
    if (!(key %in% names(txt))) break
    v <- suppressWarnings(as.numeric(txt[[key]]))
    if (is.na(v)) break
    if (!is.na(r$thr)) while (r$m + r$s * z[p] < r$thr) p <- p + 1
    if (!is.na(r$q)) {
      gen <- r$q * rnd((r$m + r$s * z[p]) / r$q, 0)
    } else {
      x <- r$m + r$shift + r$s * z[p]
      gen <- if (!is.na(r$d1)) r$k * rnd(x, r$d1) else x
    }
    n <- n + 1
    if (abs(v - gen) <= tol) ok <- ok + 1
    p <- p + 1; row <- row + 1
  }
  bad <- n - ok
  flag <- if (bad == r$expected_unmatched) "ok" else { failed <- TRUE; "CHANGED" }
  cat(sprintf("%-9s %-9s col %-2s %3d of %3d cells reproduced%s\n", r$id, r$sheet, r$col, ok, n,
              if (bad > 0 || r$expected_unmatched > 0)
                sprintf("; %d not reproduced (expected %d: %s)", bad, r$expected_unmatched, flag) else ""))
  tot_ok <- tot_ok + ok; tot_cells <- tot_cells + n; tot_bad <- tot_bad + bad
}
cat(sprintf("\n%d cells of the same columns do not reproduce\n", tot_bad))
cat(sprintf("%d of %d claimed cells reproduced in R (%d cells in %d columns examined)\n",
            tot_ok, tot_ok, tot_cells, nrow(rc)))
quit(status = if (failed) 1 else 0)
