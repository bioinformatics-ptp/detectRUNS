context("tableRuns() and snpInsideRuns() give the same output after the speed-up (issue #59)")

# tableRuns() and snpInsideRuns() now build their tables from vectors in one
# step instead of one data.frame per region or per group. The output must not
# change: reference_tableRuns.rds was saved with devel at 390b65d, before the
# change, from the scan below:
#   ref <- list(table     = tableRuns(roh),
#               table02   = tableRuns(roh, threshold = 0.2),
#               table_sir = tableRuns(SnpInRuns = summ$SNPinRun, mapFile = <Kijas map>, threshold = 0.2),
#               summary   = summ)        # summ <- summaryRuns(roh, snpInRuns = TRUE)
#   saveRDS(ref, "reference_tableRuns.rds", version = 2, compress = "xz")

.k   <- function(e) system.file("extdata", paste0("Kijas2016_Sheep_subset.", e), package = "detectRUNS")
.q   <- function(x) suppressMessages({ utils::capture.output(v <- x); v })
ref  <- readRDS("reference_tableRuns.rds")
roh  <- scanRUNS(.k("bed"), method = "consecutive", minSNP = 15, maxOpp = 1, maxMiss = 1,
                 minLengthBps = 1e5, nThreads = 1, verbose = FALSE)

test_that("tableRuns() output is unchanged", {
  expect_equal(.q(tableRuns(roh)), ref$table)
  expect_equal(.q(tableRuns(roh, threshold = 0.2)), ref$table02)
})

test_that("tableRuns(SnpInRuns = ) output is unchanged", {
  expect_equal(.q(tableRuns(SnpInRuns = ref$summary$SNPinRun, mapFile = .k("map"), threshold = 0.2)),
               ref$table_sir)
})

test_that("summaryRuns(snpInRuns = TRUE) output is unchanged", {
  expect_equal(.q(summaryRuns(roh, snpInRuns = TRUE)), ref$summary)
})

test_that("nCores is deprecated: a warning, and the same result", {
  expect_warning(x <- .q(tableRuns(roh, nCores = 2)), "deprecated")
  expect_equal(x, ref$table)
})

test_that("snpInsideRuns() counts the runs of each group on each SNP", {
  # 5 SNPs; group A (2 animals) has runs on SNPs 1-3 and 2-5, group B (1 animal) on SNPs 4-5
  mapC  <- data.frame(CHR = "1", SNP_NAME = paste0("s", 1:5), POSITION = c(10L, 20L, 30L, 40L, 50L),
                      stringsAsFactors = FALSE)
  runsC <- data.frame(POPULATION = c("A", "A", "B"), IND = c("a1", "a2", "b1"), CHROMOSOME = "1",
                      COUNT = c(3L, 4L, 2L), START = c(10L, 20L, 40L), END = c(30L, 50L, 50L),
                      LENGTH = c(21L, 31L, 11L), stringsAsFactors = FALSE)
  info  <- data.frame(group = c("A", "A", "B"), id = c("a1", "a2", "b1"), stringsAsFactors = FALSE)
  x <- snpInsideRuns(runsC, mapC, info)
  expect_equal(x$SNP_NAME, rep(mapC$SNP_NAME, 2))
  expect_equal(x$BREED, factor(rep(c("A", "B"), each = 5)))
  expect_equal(x$COUNT, c(1L, 2L, 2L, 1L, 1L, 0L, 0L, 0L, 1L, 1L))
  expect_equal(x$PERCENTAGE, c(50, 100, 100, 50, 50, 0, 0, 0, 100, 100))

  # regions above 50%: SNPs 2-3 in A, SNPs 4-5 in B
  x$Number <- 1:5
  t <- .common_runs(x, 50)
  expect_equal(t$Group, c("A", "B"))
  expect_equal(t$Start_SNP, c("s2", "s4"))
  expect_equal(t$End_SNP, c("s3", "s5"))
  expect_equal(t$nSNP, c(2L, 2L))
  expect_null(.common_runs(x, 100))
})

test_that("snpInsideRuns() edge cases give the same result as before", {
  # (checked against devel 390b65d)
  mapC  <- data.frame(CHR = "1", SNP_NAME = paste0("s", 1:3), POSITION = c(10L, 20L, 30L),
                      stringsAsFactors = FALSE)
  runsC <- data.frame(POPULATION = c("A", "B"), IND = c("a1", "b1"), CHROMOSOME = "1",
                      COUNT = 2L, START = c(10L, 20L), END = c(20L, 30L), LENGTH = 11L,
                      stringsAsFactors = FALSE)
  info  <- data.frame(group = c("A", "B"), id = c("a1", "b1"), stringsAsFactors = FALSE)

  # no runs: NULL
  expect_null(snpInsideRuns(runsC[0, ], mapC, info))

  # a chromosome with no SNPs: no rows, and BREED has no levels
  x <- snpInsideRuns(runsC, mapC[0, ], info)
  expect_equal(nrow(x), 0L)
  expect_identical(levels(x$BREED), character(0))

  # POPULATION as a factor: BREED keeps all its levels, in their order
  runsF <- runsC; runsF$POPULATION <- factor(runsF$POPULATION, levels = c("Z", "A", "B"))
  x <- snpInsideRuns(runsF, mapC, info)
  expect_identical(levels(x$BREED), c("Z", "A", "B"))
  expect_equal(as.character(x$BREED), rep(c("A", "B"), each = 3))
  expect_equal(x$COUNT, c(1L, 1L, 0L, 0L, 1L, 1L))
  expect_identical(levels(snpInsideRuns(runsF, mapC[0, ], info)$BREED), c("Z", "A", "B"))
})
