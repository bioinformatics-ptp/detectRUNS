# Bugs of issue #79 (.copy_kijas() and .kijas() are in helper-bed.R)

test_that("a .bim position such as 1e+05 stops the scan instead of being read as 1", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  bim <- readLines(paste0(p, ".bim"))
  f <- strsplit(bim[1], "[ \t]+")[[1]]; f[4] <- "1e+05"
  bim[1] <- paste(f, collapse = "\t")
  writeLines(bim, paste0(p, ".bim"))
  expect_error(scanRUNS(paste0(p, ".bed"), nThreads = 1, verbose = FALSE), "not a plain integer")
})

test_that("numeric parameters that do not fit an integer stop the scan (they became NA)", {
  p <- .kijas("bed")
  for (a in list(list(maxGap = Inf), list(maxGap = 3e9), list(minLengthBps = 3e9)))
    expect_error(do.call(scanRUNS, c(list(p, nThreads = 1, verbose = FALSE), a)), "finite number")
})
