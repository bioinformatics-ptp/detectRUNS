context("Counters above 32767 (issue #54)")

# Counts of animals per SNP (runsIslands) and of opposite / missing genotypes
# inside a run (maxOppRun / maxMissRun) were stored in 16 bits and wrapped to
# negative values above 32767. Synthetic data, built in a temp directory.

.write_plink <- function(p, bed_bytes, n_snp, bp_step, n_ind) {
  writeBin(as.raw(c(0x6c, 0x1b, 0x01, bed_bytes)), paste0(p, ".bed"))   # SNP-major
  write.table(data.frame(1, paste0("s", seq_len(n_snp)), 0, seq_len(n_snp) * bp_step, "A", "G"),
              paste0(p, ".bim"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(data.frame("G1", paste0("i", seq_len(n_ind)), 0, 0, 0, -9),
              paste0(p, ".fam"), quote = FALSE, row.names = FALSE, col.names = FALSE)
}

test_that("runsIslands() threshold is between 0 and the number of animals above 32767 animals", {
  # 33000 animals, 300 SNPs, everybody homozygous everywhere (about 2.5 MB)
  n_ind <- 33000L; n_snp <- 300L
  d <- tempfile("big"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p <- file.path(d, "big")
  .write_plink(p, rep(0x00, n_snp * ceiling(n_ind / 4)), n_snp, 10000L, n_ind)   # 00 = homozygous

  roh <- scanRUNS(paste0(p, ".bed"), method = "consecutive", minSNP = 15, maxOpp = 1,
                  maxMiss = 1, minLengthBps = 100000, nThreads = 1, verbose = FALSE)
  expect_equal(nrow(roh$runs), n_ind)                 # the scan itself was already correct
  expect_true(all(roh$snp_freq == n_ind))

  isl <- suppressMessages(runsIslands(roh, n_perm = 2L, seed = 1L, nThreads = 1, verbose = FALSE))
  expect_true(all(isl$thresholds >= 0))
  expect_true(all(isl$thresholds <= n_ind))
  expect_equal(unname(isl$thresholds), n_ind)         # every permuted count is n_ind
})

test_that("maxOppRun compares the true count of a run with more than 32767 opposite genotypes", {
  # 4 animals, 40100 SNPs on one chromosome: first 15 SNPs heterozygous, the rest
  # homozygous. ROHet scan with maxOpp = 50000: one run of 40100 SNPs per animal,
  # with 40085 opposite (homozygous) genotypes.
  n_ind <- 4L; n_snp <- 40100L
  d <- tempfile("het"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p <- file.path(d, "h")
  code <- rep(0L, n_snp); code[1:15] <- 2L                    # 10 = heterozygous, 00 = homozygous
  .write_plink(p, code * sum(4^(0:(n_ind - 1))), n_snp, 1000L, n_ind)

  scan <- function(...) scanRUNS(paste0(p, ".bed"), method = "consecutive", ROHet = TRUE,
                                 minSNP = 15, maxOpp = 50000, maxMiss = 0, minLengthBps = 1,
                                 maxGap = 1e9, nThreads = 1, verbose = FALSE, ...)
  expect_equal(nrow(scan()$runs), n_ind)                       # one run per animal
  expect_equal(nrow(scan(maxOppRun = 30000)$runs), 0L)         # 40085 > 30000
  expect_equal(nrow(scan(maxOppRun = 40084)$runs), 0L)
  expect_equal(nrow(scan(maxOppRun = 40085)$runs), n_ind)      # the limit is inclusive
})

test_that("maxMissRun compares the true count of a run with more than 32767 missing genotypes", {
  # 4 animals, 40100 SNPs: first 15 SNPs homozygous, the rest missing. ROH scan
  # with maxMiss = 50000: one run of 40100 SNPs per animal, with 40085 missing
  # genotypes. Sliding method, so both scan methods are covered by this file.
  n_ind <- 4L; n_snp <- 40100L
  d <- tempfile("miss"); dir.create(d); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  p <- file.path(d, "m")
  code <- rep(1L, n_snp); code[1:15] <- 0L                    # 01 = missing, 00 = homozygous
  .write_plink(p, code * sum(4^(0:(n_ind - 1))), n_snp, 1000L, n_ind)

  scan <- function(...) scanRUNS(paste0(p, ".bed"), method = "sliding", minSNP = 15,
                                 maxOpp = 0, maxMiss = 50000, minLengthBps = 1,
                                 maxGap = 1e9, nThreads = 1, verbose = FALSE, ...)
  expect_equal(nrow(scan()$runs), n_ind)
  expect_equal(nrow(scan(maxMissRun = 30000)$runs), 0L)
  expect_equal(nrow(scan(maxMissRun = 40084)$runs), 0L)
  expect_equal(nrow(scan(maxMissRun = 40085)$runs), n_ind)
})
