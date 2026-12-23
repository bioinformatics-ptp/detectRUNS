context("Size of the .bed checked against the .bim/.fam (issue #52)")

# A .bed shorter than the .bim/.fam imply was read past its end (R crashed with a
# bus error, or zeros were read as genotypes); a longer one was read with the
# wrong row length. Both now stop with an error before any work. The cases use a
# copy of the Kijas example data in a temp directory (.kijas(), .copy_kijas()
# and .write_kijas() are in helper-bed.R).

.cut_bed <- function(p, frac) {
  bed <- paste0(p, ".bed")
  x <- readBin(bed, "raw", file.size(bed))
  writeBin(x[seq_len(floor(length(x) * frac))], bed)
}

.edit_fam <- function(p, f) {
  fam <- paste0(p, ".fam")
  writeLines(f(readLines(fam)), fam)
}

.scan <- function(p) scanRUNS(paste0(p, ".bed"), method = "consecutive", minSNP = 15, maxOpp = 1,
                              maxMiss = 1, minLengthBps = 1e5, nThreads = 1, verbose = FALSE)

.size_error <- "does not match the .bim/.fam"

test_that("the intact file is scanned as before", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  expect_equal(nrow(.scan(p)$runs), 2206L)
})

test_that("a .bed cut at 70% stops with an error (it crashed R before)", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  .cut_bed(p, 0.7)
  expect_error(.scan(p), .size_error)
})

test_that("a .bed cut at 99% stops with an error (it returned wrong runs before)", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  .cut_bed(p, 0.99)
  expect_error(.scan(p), .size_error)
})

test_that("a .fam with fewer animals than the .bed stops with an error", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  .edit_fam(p, function(x) x[1:80])
  expect_error(.scan(p), .size_error)
})

test_that("a .fam with more animals than the .bed stops with an error (it crashed R before)", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  .edit_fam(p, function(x) c(x, "X NEW 0 0 0 -9"))
  expect_error(.scan(p), .size_error)
})

test_that("a .bed shorter than its 3-byte header stops with an error", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  writeBin(as.raw(c(0x6c, 0x1b)), paste0(p, ".bed"))
  expect_error(.scan(p), "Not a valid PLINK BED file")
})

test_that("runsIslands() stops with an error when the .bed no longer matches", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  roh <- .scan(p)
  .cut_bed(p, 0.99)
  expect_error(suppressMessages(runsIslands(roh, n_perm = 2L, seed = 1L, nThreads = 1, verbose = FALSE)),
               .size_error)
})

test_that("an individual-major .bed has its own expected size and gives the same runs", {
  # The same genotypes written one row per animal: rows are padded per animal,
  # so the file is 121103 bytes instead of 121028.
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  n_snp <- length(readLines(.kijas("bim"))); n_ind <- length(readLines(.kijas("fam")))
  .write_kijas(p, "individual")
  expect_equal(file.size(paste0(p, ".bed")), 3 + n_ind * ceiling(n_snp / 4))

  expect_identical(as.data.frame(.scan(p)$runs),
                   as.data.frame(.scan(sub("\\.bed$", "", .kijas("bed")))$runs))

  .cut_bed(p, 0.99)
  expect_error(.scan(p), .size_error)
})
