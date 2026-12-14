context("Legacy ROHB binary files read by loadRUNS()")

# saveRUNS() writes RDS; loadRUNS() still reads the older ROHB binary format
# (version 3 only). These tests go away with the ROHB code (#58).

.rohb_header <- function(version) {
  c(charToRaw("ROHB"), writeBin(as.integer(version), raw(), size = 4L),
    raw(56L))                                   # rest of the 64-byte header
}

test_that("an ROHB version 3 file is read back with the same runs", {
  roh <- scanRUNS(system.file("extdata", "Kijas2016_Sheep_subset.bed", package = "detectRUNS"),
                  method = "consecutive", minSNP = 15, minLengthBps = 250000,
                  verbose = FALSE)
  runs <- as.data.frame(roh$runs)
  # non-numeric names, to check that they are stored and read unchanged
  runs$chrom <- paste0("chr", runs$chrom)
  chrom_map  <- stats::setNames(roh$chrom_map, paste0("chr", names(roh$chrom_map)))

  tmp <- tempfile(fileext = ".roh")
  on.exit(unlink(tmp), add = TRUE)
  C_save_roh(runs, chrom_map, tmp)
  back <- loadRUNS(tmp)

  expect_false(inherits(back, "RUNS"))
  # the reader also returns nHet / nMissing, which C_save_roh cannot get from R
  expect_equal(as.data.frame(back$runs)[, names(runs)], runs)
})

test_that("an ROHB file with zero runs is read back", {
  tmp <- tempfile(fileext = ".roh")
  on.exit(unlink(tmp), add = TRUE)
  empty <- data.frame(group = character(0), id = character(0), chrom = character(0),
                      nSNP = integer(0), from = integer(0), to = integer(0),
                      lengthBps = integer(0), stringsAsFactors = FALSE)
  C_save_roh(empty, c("1" = 0L), tmp)
  expect_equal(nrow(loadRUNS(tmp)$runs), 0L)
})

test_that("ROHB version 1 and 2 files stop with an error", {
  tmp <- tempfile(fileext = ".roh")
  on.exit(unlink(tmp), add = TRUE)
  for (v in 1:2) {
    writeBin(c(.rohb_header(v), as.raw(rep(1L, 100L))), tmp)
    expect_error(loadRUNS(tmp), "unsupported ROHB version")
  }
})

test_that("a file that is neither RDS nor ROHB stops with an error", {
  tmp <- tempfile(fileext = ".roh")
  on.exit(unlink(tmp), add = TRUE)
  writeBin(as.raw(1:100), tmp)
  expect_error(loadRUNS(tmp), "not a valid ROHB file")
})
