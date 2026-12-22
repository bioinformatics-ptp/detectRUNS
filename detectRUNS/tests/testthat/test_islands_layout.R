context("runsIslands() on an individual-major .bed (issue #69)")

# A .bed can be SNP-major (one row per SNP) or individual-major (one row per
# animal). runsIslands() read every file as SNP-major, so on an
# individual-major file its thresholds and islands were wrong. Both layouts of
# the same genotypes must now give the same result, as with scanRUNS(). The
# files are written from the Kijas example data by .write_kijas() (helper-bed.R).

.scan_lay <- function(bed, method = "consecutive")
  scanRUNS(bed, method = method, windowSize = 15, threshold = 0.1, minSNP = 15, maxOpp = 1,
           maxMiss = 1, minLengthBps = 1e5, nThreads = 1, verbose = FALSE)

.islands <- function(roh, nThreads = 1) {
  invisible(capture.output(x <- suppressMessages(
    runsIslands(roh, n_perm = 20L, seed = 1L, nThreads = nThreads, verbose = FALSE))))
  x
}

.expect_same_islands <- function(b, a) {
  expect_equal(b$thresholds, a$thresholds)
  expect_equal(as.data.frame(b$islands), as.data.frame(a$islands))
  expect_equal(as.data.frame(b$snp_table), as.data.frame(a$snp_table))
}

d <- tempfile("layout"); dir.create(d)
ind_bed <- .write_kijas(file.path(d, "im"), "individual")

test_that("scanRUNS() gives the same runs on both layouts", {
  expect_identical(as.data.frame(.scan_lay(ind_bed)$runs), as.data.frame(.scan_lay(.kijas("bed"))$runs))
})

test_that("runsIslands() gives the same thresholds and islands on both layouts (consecutive)", {
  a <- .islands(.scan_lay(.kijas("bed")))
  b <- .islands(.scan_lay(ind_bed))
  expect_true(nrow(a$islands) > 0)
  .expect_same_islands(b, a)
})

test_that("runsIslands() gives the same result on both layouts (sliding, 2 threads)", {
  a <- .islands(.scan_lay(.kijas("bed"), "sliding"), nThreads = 2)
  b <- .islands(.scan_lay(ind_bed, "sliding"), nThreads = 2)
  .expect_same_islands(b, a)
})

test_that("both layouts agree when the number of animals is not a multiple of 4", {
  # 99 animals: the last byte of each SNP row (SNP-major) is padded
  snp99 <- .write_kijas(file.path(d, "sm99"), "snp", animals = 1:99)
  ind99 <- .write_kijas(file.path(d, "im99"), "individual", animals = 1:99)
  a <- .islands(.scan_lay(snp99))
  b <- .islands(.scan_lay(ind99))
  expect_equal(a$n_samples, 99L)
  .expect_same_islands(b, a)
})

unlink(d, recursive = TRUE)
