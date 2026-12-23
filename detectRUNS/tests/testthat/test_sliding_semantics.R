context("Behaviour of the sliding method where 0.9.x gave different runs (issue #63)")

# Characterisation test: it pins what scanRUNS() does in situations where
# release 0.9.7 gave different runs (see "Differences from detectRUNS 0.9.x" in
# ?scanRUNS), so that these behaviours cannot change without a decision. The
# 0.9.7 results are in the comments. The .bed files are written in R: three
# identical animals, homozygous everywhere except at het_idx.

.syn_bed <- function(chrom, pos, het_idx, n_ind = 3L) {
  d <- tempfile("syn"); dir.create(d); p <- file.path(d, "syn"); n <- length(pos)
  code  <- rep(0L, n); code[het_idx] <- 2L                  # 00 = homozygous, 10 = heterozygous
  bytes <- unlist(lapply(code, function(g) as.raw(sum(g * 4^(0:(n_ind - 1))))))
  writeBin(c(as.raw(c(0x6c, 0x1b, 0x01)), bytes), paste0(p, ".bed"))
  write.table(data.frame(chrom, paste0("s", seq_len(n)), 0, as.integer(pos), "A", "G"), paste0(p, ".bim"),
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(data.frame("G1", paste0("i", seq_len(n_ind)), 0, 0, 0, -9), paste0(p, ".fam"),
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  paste0(p, ".bed")
}

.runs_i1 <- function(bed, method, threshold = 0.05, maxGap = 1e6) {
  r <- as.data.frame(scanRUNS(bed, method = method, windowSize = 15, threshold = threshold, minSNP = 15,
                              maxOpp = 0, maxMiss = 0, maxGap = maxGap, minLengthBps = 1, minDensity = 0,
                              nThreads = 1, verbose = FALSE)$runs)
  r <- r[r$id == "i1", ]
  r[order(r$chrom, r$from), c("chrom", "nSNP", "from", "to", "lengthBps")]
}

.expect_runs <- function(r, chrom, nSNP, from, to) {
  expect_equal(as.character(r$chrom), chrom)
  expect_equal(r$nSNP, nSNP)
  expect_equal(r$from, from)
  expect_equal(r$to, to)
  expect_equal(r$lengthBps, to - from + 1)                  # 0.9.x: to - from
}

test_that("windows are built per chromosome (0.9.7: windows crossed chromosome borders)", {
  # chr 1: 40 SNPs, the last 14 alternate homozygous / heterozygous; chr 2: 40 homozygous SNPs
  bed <- .syn_bed(c(rep(1, 40), rep(2, 40)), rep(seq(1000, by = 1000, length.out = 40), 2),
                  het_idx = seq(27, 40, by = 2))
  .expect_runs(.runs_i1(bed, "sliding", threshold = 0.5),
               c("1", "2"), c(19L, 40L), c(1000, 1000), c(19000, 40000))
  # 0.9.7, chr 2: nSNP = 34, from = 7000 (the heterozygotes at the end of chr 1
  # were counted in the first windows of chr 2)
})

test_that("a run is split where two SNPs are more than maxGap apart (0.9.7: one run over the gap)", {
  # 60 homozygous SNPs, a 2 Mb gap between SNP 30 and SNP 31
  bed <- .syn_bed(rep(1, 60), c(seq(1000, by = 1000, length.out = 30), seq(2031000, by = 1000, length.out = 30)),
                  het_idx = integer())
  .expect_runs(.runs_i1(bed, "sliding"),
               c("1", "1"), c(30L, 30L), c(1000, 2031000), c(30000, 2060000))
  # 0.9.7: one run, nSNP = 60, from = 1000, to = 2060000
})

test_that("a SNP whose window fraction equals the threshold is in the run (0.9.7: strictly greater)", {
  # 60 homozygous SNPs, a heterozygote at SNP 31, threshold = 1 / windowSize
  # equality is exact only because scan_roh.cpp compares both sides as float
  bed <- .syn_bed(rep(1, 60), seq(1000, by = 1000, length.out = 60), het_idx = 31)
  .expect_runs(.runs_i1(bed, "sliding", threshold = 1 / 15),
               c("1", "1"), c(30L, 29L), c(1000, 32000), c(30000, 60000))
  # 0.9.7: nSNP = 29 (1000-29000) and 28 (33000-60000): SNPs 30 and 32 were left out
})

test_that("a gap of exactly maxGap does not split a run, one bp more does (issue #78)", {
  # 60 homozygous SNPs, gap between SNP 30 and SNP 31: both methods split only at gap > maxGap (as PLINK --homozyg-gap)
  gap_bed <- function(gap) .syn_bed(rep(1, 60), c(seq(1000, by = 1000, length.out = 30),
                                                  30000 + gap + seq(0, by = 1000, length.out = 30)), het_idx = integer())
  for (m in c("consecutive", "sliding")) {
    .expect_runs(.runs_i1(gap_bed(1e6), m), "1", 60L, 1000, 1059000)
    .expect_runs(.runs_i1(gap_bed(1e6 + 1), m),
                 c("1", "1"), c(30L, 30L), c(1000, 1030001), c(30000, 1059001))
  }
})

test_that("the PED consecutive engines keep a run over a gap of exactly maxGap (issue #78)", {
  map <- data.frame(Chrom = "1", SNP = paste0("s", 1:6), cM = 0, bps = c(1:3, 1e6 + 3:5))
  ind <- list(FID = "G1", IID = "i1")
  for (f in list(consecutiveRunsCpp, detectRUNS:::consecutiveRuns)) {
    r <- f(rep(0L, 6), ind, map, ROHet = FALSE, minSNP = 3, maxOppositeGenotype = 0, maxMiss = 0,
           minLengthBps = 1, maxGap = 1e6)
    expect_equal(r$nSNP, 6)
  }
})

test_that("the runsIslands() null model keeps a run over a gap of exactly maxGap (issue #78)", {
  # identical animals, so every permutation equals the real scan; minSNP = 40 drops both 30-SNP halves of a split run
  bed <- .syn_bed(rep(1, 60), c(seq(1000, by = 1000, length.out = 30), seq(1030000, by = 1000, length.out = 30)),
                  het_idx = integer())
  roh <- scanRUNS(bed, method = "consecutive", minSNP = 40, maxOpp = 0, maxMiss = 0, maxGap = 1e6,
                  minLengthBps = 1, minDensity = 0, nThreads = 1, verbose = FALSE)
  res <- runsIslands(roh, n_perm = 2, seed = 1, nThreads = 1, verbose = FALSE)
  expect_equal(unname(res$thresholds), 3)
})
