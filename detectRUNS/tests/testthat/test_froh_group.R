context("Animals are identified by group + id in the Froh functions (issue #55)")

# In PLINK an animal is identified by FID + IID (group + id): the same id can
# appear in two groups. The Froh functions grouped by id only, so two such
# animals were merged and each one got the sum of both.

.kijas <- function(e) system.file("extdata", paste0("Kijas2016_Sheep_subset.", e), package = "detectRUNS")

# Smallest case: x1 in group A with one 2 Mb run, x1 in group B with one 4 Mb run
.two <- data.frame(group = c("A", "B"), id = c("x1", "x1"), chrom = c("2", "2"), nSNP = c(20L, 40L),
                   from = c(1e6, 1e6), to = c(3e6, 5e6), lengthBps = c(2e6, 4e6), stringsAsFactors = FALSE)

test_that("smallest case: each animal gets its own sum", {
  f <- suppressMessages(Froh_inbreeding(.two, mapFile = .kijas("map")))
  expect_equal(nrow(f), 2L)
  expect_equal(f$group, c("A", "B"))
  expect_equal(f$sum, c(2e6, 4e6))
  expect_equal(f$Froh_genome[2] / f$Froh_genome[1], 2)
})

test_that("smallest case: per chromosome, per class and plot_PatternRuns() keep the two animals apart", {
  f <- suppressMessages(Froh_inbreeding(.two, mapFile = .kijas("map"), genome_wide = FALSE))
  expect_equal(nrow(f), 2L)
  expect_equal(f$Chr_2[2] / f$Chr_2[1], 2)

  f <- suppressMessages(capture.output(r <- Froh_inbreedingClass(.two, mapFile = .kijas("map"), Class = 2)))
  expect_equal(nrow(r), 2L)
  expect_equal(r$Sum_Class_2, c(2e6, NA))
  expect_equal(r$Sum_Class_4, c(NA, 4e6))

  pdf(NULL); on.exit(dev.off(), add = TRUE)
  p <- suppressMessages(plot_PatternRuns(.two, method = "sum"))
  expect_equal(p$data$group, c("A", "B"))
  expect_equal(p$data$sum, c(2, 4))
  expect_equal(p$data$freq, c(1L, 1L))
})

test_that("without repeated ids the layout is unchanged: id, group first and rows ordered by id", {
  r <- .two; r$id <- c("x2", "x1")
  f <- suppressMessages(Froh_inbreeding(r, mapFile = .kijas("map")))
  expect_equal(names(f), c("id", "group", "sum", "Froh_genome"))
  expect_equal(f$id, c("x1", "x2"))
  expect_equal(f$sum, c(4e6, 2e6))
  f <- suppressMessages(Froh_inbreeding(r, mapFile = .kijas("map"), genome_wide = FALSE))
  expect_equal(names(f), c("id", "group", "Chr_2"))
  expect_equal(f$id, c("x1", "x2"))
})

# Kijas data where the first Navajo-Churro animal gets the same IID as the
# first Jacobs animal (the case in the issue).
.dup_roh <- function() {
  d <- tempfile("kijas"); dir.create(d); p <- file.path(d, "k")
  for (e in c("bed", "bim", "fam")) file.copy(.kijas(e), paste0(p, ".", e))
  fam <- read.table(paste0(p, ".fam"), stringsAsFactors = FALSE)
  a <- which(fam$V1 == "Jacobs")[1]; b <- which(fam$V1 == "Navajo-Churro")[1]
  fam$V2[b] <- fam$V2[a]
  write.table(fam, paste0(p, ".fam"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  roh <- scanRUNS(paste0(p, ".bed"), method = "consecutive", minSNP = 15, maxOpp = 1, maxMiss = 1,
                  minLengthBps = 1e5, nThreads = 1, verbose = FALSE)
  unlink(d, recursive = TRUE)
  list(roh = roh, dup_id = fam$V2[a])
}

x <- .dup_roh(); roh <- x$roh; dup_id <- x$dup_id
own  <- tapply(roh$runs$lengthBps, paste(roh$runs$group, roh$runs$id), sum)   # each animal's own runs
want <- as.vector(own[paste(c("Jacobs", "Navajo-Churro"), dup_id)])

test_that("the test data has the same id in two groups and both animals have runs", {
  expect_equal(sum(roh$sample_info$id == dup_id), 2L)
  expect_false(anyNA(want))
  expect_false(isTRUE(all.equal(want[1], want[2])))
})

test_that("Froh_inbreeding(genome_wide = TRUE) gives each animal its own sum", {
  f <- suppressMessages(Froh_inbreeding(roh))
  expect_equal(nrow(f), nrow(roh$sample_info))
  f <- f[f$id == dup_id, ]
  expect_equal(nrow(f), 2L)
  expect_equal(f$sum[match(c("Jacobs", "Navajo-Churro"), f$group)], want)
})

test_that("Froh_inbreedingClass() gives each animal its own sums", {
  invisible(capture.output(f <- suppressMessages(Froh_inbreedingClass(roh))))
  f <- f[f$id == dup_id, ]
  expect_equal(nrow(f), 2L)
  tot <- rowSums(f[, grep("^Sum_Class", names(f))], na.rm = TRUE)
  expect_equal(unname(tot[match(c("Jacobs", "Navajo-Churro"), f$group)]), want)
})

test_that("Froh_inbreeding(genome_wide = FALSE) gives each animal its own chromosome values", {
  f <- suppressMessages(Froh_inbreeding(roh, genome_wide = FALSE))
  expect_equal(nrow(f), nrow(roh$sample_info))
  f <- f[f$id == dup_id, ]
  expect_equal(nrow(f), 2L)
  expect_false(isTRUE(all.equal(f$Chr_2[1], f$Chr_2[2])))

  # exact values: each animal's own runs on the chromosome / chromosome length
  R <- roh$runs; L <- roh$chrom_lengths
  for (g in c("Jacobs", "Navajo-Churro")) for (ch in c("2", "24")) {
    own_chr <- sum(R$lengthBps[R$group == g & R$id == dup_id & R$chrom == ch])
    expect_equal(f[f$group == g, paste0("Chr_", ch)], own_chr / L$CHR_LENGTH[L$CHROMOSOME == ch])
  }
})

test_that("an animal with no runs gets 0, not the runs of another animal with the same id", {
  roh0 <- roh
  roh0$runs <- roh0$runs[!(roh0$runs$group == "Navajo-Churro" & roh0$runs$id == dup_id), ]

  f <- suppressMessages(Froh_inbreeding(roh0)); f <- f[f$id == dup_id, ]
  expect_equal(nrow(f), 2L)
  expect_equal(f$sum[match(c("Jacobs", "Navajo-Churro"), f$group)], c(want[1], 0))
  expect_equal(f$Froh_genome[f$group == "Navajo-Churro"], 0)

  f <- suppressMessages(Froh_inbreeding(roh0, genome_wide = FALSE)); f <- f[f$id == dup_id, ]
  expect_equal(nrow(f), 2L)
  expect_equal(unlist(f[f$group == "Navajo-Churro", c("Chr_2", "Chr_24")], use.names = FALSE), c(0, 0))
  expect_true(f$Chr_2[f$group == "Jacobs"] > 0)
})

test_that("summaryRuns() reports each animal's own genome-wide sum", {
  invisible(capture.output(r <- suppressMessages(summaryRuns(roh, Class = 2))))
  f <- r$result_Froh_genome_wide; f <- f[f$id == dup_id, ]
  expect_equal(f$sum[match(c("Jacobs", "Navajo-Churro"), f$group)], want)
})

test_that("plot_PatternRuns() has one point per animal", {
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  p <- suppressMessages(plot_PatternRuns(roh, method = "sum"))
  d <- p$data[p$data$id == dup_id, ]
  expect_equal(nrow(p$data), length(own))
  expect_equal(d$sum[match(c("Jacobs", "Navajo-Churro"), d$group)], want / 1e6)
})

test_that("plot_PatternRuns(method = 'mean') averages each animal's own runs", {
  r <- rbind(.two, transform(.two[2, ], group = "A"))   # A now has a 2 Mb and a 4 Mb run
  pdf(NULL); on.exit(dev.off(), add = TRUE)
  p <- suppressMessages(plot_PatternRuns(r, method = "mean"))
  expect_equal(p$data$group, c("A", "B"))
  expect_equal(p$data$sum, c(3, 4))
  expect_equal(p$data$freq, c(2L, 1L))
})
