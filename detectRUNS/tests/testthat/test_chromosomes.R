library(testthat)
library(detectRUNS)
context("Chromosome names and draft assemblies (issues #53, #34)")

# ---------------------------------------------------------------------------
# Synthetic PLINK binary fileset with many chromosomes.
# Numeric chromosomes >= 100 and hundreds of scaffolds used to collide in the
# 8-bit chromosome index of the BED engine, and were dropped by the hardcoded
# chromosome order c(0:99, "X", ...) used in statistics and plots.
# ---------------------------------------------------------------------------

.write_synthetic_bed <- function(base, chroms, n_snp_chr = 20L, n_samples = 4L) {
  n_snp <- length(chroms) * n_snp_chr
  bim <- data.frame(
    chrom = rep(chroms, each = n_snp_chr),
    snp   = sprintf("snp%05d", seq_len(n_snp)),
    cm    = 0,
    bp    = rep(seq_len(n_snp_chr) * 1000L, times = length(chroms)),
    a1    = "A",
    a2    = "G"
  )
  utils::write.table(bim, paste0(base, ".bim"), sep = "\t",
                     quote = FALSE, row.names = FALSE, col.names = FALSE)
  fam <- data.frame(fid = "POP1", iid = sprintf("ind%d", seq_len(n_samples)),
                    pat = 0, mat = 0, sex = 0, pheno = -9)
  utils::write.table(fam, paste0(base, ".fam"), sep = " ",
                     quote = FALSE, row.names = FALSE, col.names = FALSE)
  # all samples homozygous (2-bit code 00) at every SNP: one run per
  # sample and chromosome
  con <- file(paste0(base, ".bed"), "wb")
  writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
  writeBin(raw(n_snp * ceiling(n_samples / 4)), con)
  close(con)
  invisible(base)
}

.chroms <- c("1", "2", "X", "100", "300", sprintf("scaffold_%d", 1:300))
.base   <- file.path(tempdir(), "many_chroms")
.write_synthetic_bed(.base, .chroms)

.scan_many <- function(method) {
  suppressWarnings(suppressMessages(
    scanRUNS(paste0(.base, ".bed"), method = method, minSNP = 5,
             nThreads = 1L, verbose = FALSE)
  ))
}


test_that(".chrom_order sorts numeric, then known, then other names", {
  expect_equal(
    detectRUNS:::.chrom_order(c("scaffold_10", "X", "10", "2", "MT", "scaffold_2",
                                "100", "Y", "0", "chrUn", "2")),
    c("0", "2", "10", "100", "X", "Y", "MT", "chrUn", "scaffold_2", "scaffold_10")
  )
  expect_equal(detectRUNS:::.chrom_order(c(3, 1, 2)), c("1", "2", "3"))
  expect_equal(detectRUNS:::.chrom_order(character(0)), character(0))
})

test_that(".chrom_order ignores a leading 'chr' and knows M as well as MT", {
  # names are returned unchanged; only the sort key drops the prefix
  expect_equal(
    detectRUNS:::.chrom_order(c("chr10", "chr2", "chrM", "chrUn_123", "chrY",
                                "chr1", "chrX")),
    c("chr1", "chr2", "chr10", "chrX", "chrY", "chrM", "chrUn_123")
  )
  expect_equal(detectRUNS:::.chrom_order(c("M", "W", "MT", "Z", "X")),
               c("X", "MT", "M", "Z", "W"))
})

test_that("summaryRuns(snpInRuns = TRUE) lists chromosomes in chromosome order", {
  res  <- .scan_many("consecutive")
  summ <- suppressMessages(summaryRuns(res, snpInRuns = TRUE))
  expect_equal(unique(as.character(summ$SNPinRun$CHR)),
               detectRUNS:::.chrom_order(.chroms))
})

# ---------------------------------------------------------------------------
# Acceptance tests from issue #53, on the bundled Kijas example data with the
# chromosome column of the .bim renamed.
# ---------------------------------------------------------------------------

.kijas_renamed <- function(rename) {
  d <- tempfile("kijas")
  dir.create(d)
  for (e in c("bed", "bim", "fam"))
    file.copy(system.file("extdata", paste0("Kijas2016_Sheep_subset.", e),
                          package = "detectRUNS"),
              file.path(d, paste0("k.", e)))
  p   <- file.path(d, "k")
  bim <- utils::read.table(paste0(p, ".bim"), stringsAsFactors = FALSE)
  bim$V1 <- rename(bim$V1)
  utils::write.table(bim, paste0(p, ".bim"), quote = FALSE,
                     row.names = FALSE, col.names = FALSE)
  suppressMessages(scanRUNS(paste0(p, ".bed"), method = "consecutive",
                            minSNP = 15, maxOpp = 1, maxMiss = 1,
                            minLengthBps = 100000, nThreads = 1L,
                            verbose = FALSE))
}

test_that("non-ASCII or NA chromosome names stop scanRUNS() with a clear error", {
  d <- tempfile("kijas")
  dir.create(d)
  for (e in c("bed", "bim", "fam"))
    file.copy(system.file("extdata", paste0("Kijas2016_Sheep_subset.", e),
                          package = "detectRUNS"),
              file.path(d, paste0("k.", e)))
  p     <- file.path(d, "k")
  lines <- readLines(paste0(p, ".bim"))
  # "chrÜ" written as UTF-8 bytes, so the test does not depend on the locale
  non_ascii <- rawToChar(as.raw(c(0x63, 0x68, 0x72, 0xc3, 0x9c)))
  for (bad in c(non_ascii, "NA")) {
    l <- lines
    l[1:100] <- sub("^[^\t ]+", bad, l[1:100], useBytes = TRUE)
    con <- file(paste0(p, ".bim"), "wb")
    writeLines(l, con, useBytes = TRUE)
    close(con)
    expect_error(readBimFile(paste0(p, ".bim")), "ASCII characters")
    expect_error(scanRUNS(paste0(p, ".bed"), nThreads = 1L, verbose = FALSE),
                 "ASCII characters")
  }
})

test_that("chromosome names from the .bim are kept in the results (#53)", {
  chr <- .kijas_renamed(function(x) paste0("chr", x))
  expect_true(all(grepl("^chr", as.character(chr$runs$chrom))))
  # same runs as the numeric .bim: 2206 runs, 1935 on chr2 and 271 on chr24
  expect_equal(nrow(chr$runs), 2206L)
  expect_equal(as.vector(table(chr$runs$chrom)[c("chr2", "chr24")]),
               c(1935L, 271L))
})

test_that("Froh_inbreeding(genome_wide = FALSE) and summaryRuns() work with non-numeric chromosome names (#53)", {
  chr <- .kijas_renamed(function(x) paste0("chr", x))
  expect_error(suppressMessages(Froh_inbreeding(chr, genome_wide = FALSE)), NA)
  expect_error(suppressMessages(summaryRuns(chr, Class = 2)), NA)
})

test_that("a chromosome numbered above 99 is not silently dropped from the per-chromosome Froh (#53)", {
  big <- .kijas_renamed(function(x) ifelse(x == 24, 124, x))
  expect_setequal(unique(as.character(big$runs$chrom)), c("2", "124"))
  f <- suppressMessages(Froh_inbreeding(big, genome_wide = FALSE))
  expect_true("Chr_124" %in% names(f))
})

test_that("BED scan keeps every chromosome name distinct (consecutive and sliding)", {
  for (method in c("consecutive", "sliding")) {
    res <- .scan_many(method)
    expect_setequal(unique(res$runs$chrom), .chroms)
    # one run per sample and chromosome, each spanning the whole chromosome
    expect_equal(nrow(res$runs), length(.chroms) * 4L)
    expect_true(all(table(res$runs$chrom) == 4L))
    expect_true(all(res$runs$from == 1000L & res$runs$to == 20000L))
    expect_equal(sort(names(res$chrom_map)), sort(.chroms))
    expect_false(anyDuplicated(unname(res$chrom_map)) > 0L)
    # every SNP is inside a run for all 4 samples
    expect_true(all(res$snp_freq == 4L))
  }
})

test_that("chromosome lengths and Froh include all chromosomes", {
  res <- .scan_many("consecutive")
  expect_setequal(res$chrom_lengths$CHROMOSOME, .chroms)

  froh_gw <- suppressMessages(Froh_inbreeding(res))
  expect_false(anyNA(froh_gw$Froh_genome))

  froh_chr <- suppressMessages(Froh_inbreeding(res, genome_wide = FALSE))
  expect_setequal(setdiff(names(froh_chr), c("id", "group")),
                  paste0("Chr_", .chroms))
  expect_equal(names(froh_chr)[3:7], paste0("Chr_", c("1", "2", "100", "300", "X")))
})

test_that("summaryRuns works with more than 100 chromosomes", {
  res  <- .scan_many("consecutive")
  summ <- suppressMessages(summaryRuns(res))
  expect_setequal(summ$summary_ROH_mean_chr$chrom, .chroms)
  expect_setequal(rownames(summ$summary_ROH_count_chr), .chroms)
})

test_that("reorderDF keeps chromosomes outside 0-99 and X/Y/XY/MT/Z/W", {
  dfx <- data.frame(chrom = c("scaffold_2", "X", "150", "3"), v = 1:4,
                    stringsAsFactors = FALSE)
  expect_equal(reorderDF(dfx)$chrom, c("3", "150", "X", "scaffold_2"))
})
