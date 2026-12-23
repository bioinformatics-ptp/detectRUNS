# Bugs of issue #79 (.copy_kijas() and .kijas() are in helper-bed.R)

test_that("a .bim position such as 1e+05 stops the scan instead of being read as 1", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  bim <- readLines(paste0(p, ".bim"))
  f <- strsplit(bim[1], "[ \t]+")[[1]]; f[4] <- "1e+05"
  bim[1] <- paste(f, collapse = "\t")
  writeLines(bim, paste0(p, ".bim"))
  # fread() warns that it cannot read the position as integer, then the scan stops
  expect_warning(
    expect_error(scanRUNS(paste0(p, ".bed"), nThreads = 1, verbose = FALSE), "not a plain integer"),
    "Attempt to override column 4")

  # above the integer limit: std::stoi() threw its own, unreadable, error
  f[4] <- "3000000000"
  bim[1] <- paste(f, collapse = "\t")
  writeLines(bim, paste0(p, ".bim"))
  expect_warning(
    expect_error(scanRUNS(paste0(p, ".bed"), nThreads = 1, verbose = FALSE), "not a plain integer"),
    "Attempt to override column 4")
})

test_that("numeric parameters that do not fit an integer stop the scan (they became NA)", {
  p <- .kijas("bed")
  for (a in list(list(maxGap = Inf), list(maxGap = 3e9), list(minLengthBps = 3e9)))
    expect_error(do.call(scanRUNS, c(list(p, nThreads = 1, verbose = FALSE), a)), "finite number")
})

test_that("runs removed by maxOppRun, maxMissRun and minDensity are not counted", {
  scan <- function(...) scanRUNS(.kijas("bed"), method = "sliding", minSNP = 15, minLengthBps = 1e5,
                                 nThreads = 1, verbose = FALSE, ...)
  cases <- list(list(args = list(maxOppRun = 0), n = 0L), list(args = list(maxMissRun = 0), n = 2211L),
                list(args = list(minDensity = 1/50), n = 605L))
  for (case in cases) {
    r <- do.call(scan, case$args)
    expect_equal(nrow(r$runs), case$n)
    expect_equal(sum(r$snp_freq), sum(r$runs$nSNP))
    expect_equal(sum(r$summary$n_ROH), case$n)
    expect_equal(sum(r$summary$n_snps_in_roh), sum(r$runs$nSNP))
  }
})

# scan of a Kijas copy, with a .bim whose column `col` was changed by `edit`
.scan_edited_bim <- function(p, col, edit) {
  bim <- utils::read.table(paste0(p, ".bim"), colClasses = "character")
  bim[[col]] <- edit(bim[[col]])
  utils::write.table(bim, paste0(p, ".new.bim"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  scanRUNS(paste0(p, ".bed"), bimFile = paste0(p, ".new.bim"), method = "consecutive",
           minSNP = 15, nThreads = 1, verbose = FALSE)
}

test_that("runsIslands() reads the .bim that was scanned, not the one next to the .bed", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  roh <- .scan_edited_bim(p, 1, function(x) paste0("chr", x))
  isl <- runsIslands(roh, n_perm = 3, seed = 1, nThreads = 1, verbose = FALSE)
  expect_false(anyNA(isl$snp_table$threshold))
})

test_that("runsIslands() stops when the files are not the scanned ones", {
  p <- .copy_kijas(); on.exit(unlink(dirname(p), recursive = TRUE), add = TRUE)
  roh <- .scan_edited_bim(p, 2, function(x) paste0("other_", x))
  expect_error(runsIslands(roh, bed_path = paste0(p, ".bed"), n_perm = 3, nThreads = 1, verbose = FALSE),
               "not the files that were scanned")
})

.report <- function(roh, ...) {
  d <- tempfile("report"); dir.create(d)
  suppressMessages(reportRUNS(roh, output_dir = d, prefix = "r", verbose = FALSE, ...))
}

test_that("reportRUNS() shows the SNP Manhattan plot of every group", {
  roh <- scanRUNS(.kijas("bed"), method = "sliding", minSNP = 15, minLengthBps = 1e5,
                  nThreads = 1, verbose = FALSE)
  res <- .report(roh, snp_table = FALSE)
  pages <- grep("manhattan_snp_freq", res$plots, value = TRUE)
  expect_length(pages, length(unique(roh$runs$group)))
  md <- readLines(res$report_file)
  for (f in basename(pages)) expect_true(any(grepl(f, md, fixed = TRUE)))
})

test_that("reportRUNS() writes a report when the scan has no runs", {
  roh <- scanRUNS(.kijas("bed"), minSNP = 100000, nThreads = 1, verbose = FALSE)
  for (fmt in c("markdown", "html")) {
    res <- .report(roh, format = fmt)
    expect_true(any(grepl("No runs were found", readLines(res$report_file))))
  }
})

test_that("as_RUNS() keeps a total length above 2147483647 bp", {
  runs <- data.frame(group = "A", id = "x", chrom = c("1", "2"), nSNP = 100L,
                     from = 1L, to = c(1500000000L, 1000000000L),
                     lengthBps = c(1500000000L, 1000000000L))
  map <- tempfile(fileext = ".map"); on.exit(unlink(map), add = TRUE)
  writeLines(c("1 s1 0 1", "2 s2 0 1"), map)
  expect_warning(res <- as_RUNS(runs, mapFile = map), "Neither genotypeFile nor bedFile")
  expect_equal(res$summary$total_length_bp, 2.5e9)
})

# A and B both have animals x1, x2, x3; carriers of the run: A/x1, A/x2, B/x1
.shared_ids <- data.frame(group = c("A", "A", "B"), id = c("x1", "x2", "x1"),
                          chrom = "1", from = 100, to = 200)
.pheno <- data.frame(group = rep(c("A", "B"), each = 3), id = paste0("x", 1:3),
                     pheno = c(10, 11, 1, 9, 2, 3))

test_that("runsAssociation() does not merge animals with the same id in different groups", {
  res <- suppressMessages(runsAssociation(.shared_ids, .pheno))
  expect_equal(res$n_animals, 3L)
  expect_equal(res$beta, mean(c(10, 11, 9)) - mean(c(1, 2, 3)))
})

test_that("runsAssociation() stops when ids are ambiguous and 'pheno' cannot tell them apart", {
  no_group <- .pheno[1:3, c("id", "pheno")]
  expect_error(runsAssociation(.shared_ids, no_group), "more than one group")
  expect_error(runsAssociation(.shared_ids, transform(.pheno, group = tolower(group))),
               "not groups in")
})

test_that("tableRunsCpp() gives the same regions as tableRuns()", {
  ped <- tempfile(fileext = ".ped"); map <- tempfile(fileext = ".map")
  on.exit(unlink(c(ped, map)), add = TRUE)
  writeLines(sprintf("1 s%d 0 %d", 1:10, 1:10 * 1000), map)
  writeLines(paste("A x1 0 0 0 -9", paste(rep("A A", 10), collapse = " ")), ped)
  # one run on SNPs 1-3 and one on SNP 6: the last SNP is not adjacent
  runs <- data.frame(group = "A", id = "x1", chrom = "1", nSNP = c(3L, 1L),
                     from = c(1000, 6000), to = c(3000, 6000), lengthBps = c(2001, 1))
  res <- suppressMessages(tableRunsCpp(runs, ped, map))
  expect_equal(res$nSNP, c(3, 1))
  expect_equal(res$to, c(3000, 6000))
})

test_that("runsAssociation() keeps an animal without runs, known only from sample_info", {
  runs <- data.frame(group = c("A", "B"), id = c("x1", "x2"), chrom = "1", from = 100, to = 200)
  # B/x1 has no runs: only sample_info tells that x1 is two different animals
  roh <- structure(list(runs = runs, sample_info = data.frame(group = c("A", "B", "B"),
                                                              id = c("x1", "x2", "x1"))),
                   class = "RUNS")
  pheno <- data.frame(group = c("A", "B", "B"), id = c("x1", "x2", "x1"), pheno = c(10, 8, 1))
  res <- suppressMessages(runsAssociation(roh, pheno))
  expect_equal(res$n_animals, 2L)
  expect_equal(res$beta, mean(c(10, 8)) - 1)
  expect_error(runsAssociation(roh, pheno[1:2, c("id", "pheno")]), "more than one group")
})

test_that("as_RUNS() accepts a table with no runs", {
  runs <- data.frame(group = character(), id = character(), chrom = character(), nSNP = integer(),
                     from = integer(), to = integer(), lengthBps = integer())
  map <- tempfile(fileext = ".map"); on.exit(unlink(map), add = TRUE)
  writeLines("1 s1 0 1", map)
  res <- suppressWarnings(as_RUNS(runs, mapFile = map))
  expect_equal(nrow(res$runs), 0L)
  expect_equal(sum(res$summary$n_ROH), 0)
  expect_equal(sum(res$summary$total_length_bp), 0)
})

.empty_scan <- function() scanRUNS(.kijas("bed"), minSNP = 100000, nThreads = 1, verbose = FALSE)

test_that("the report of an empty scan falls back to 'RUNS' when the type is unknown", {
  roh <- .empty_scan()
  roh$type <- NULL
  res <- .report(roh, format = "markdown")
  expect_match(readLines(res$report_file)[1], "RUNS Analysis Report")
})

test_that("reportRUNS() passes the report to rmarkdown::render() for a PDF", {
  # mocked: this runs also where LaTeX is not installed
  skip_if_not_installed("rmarkdown")
  seen <- NULL
  local_mocked_bindings(render = function(input, output_file, output_format, ...) {
    seen <<- list(md = readLines(input), format = output_format)
    writeLines("pdf", output_file)
  }, .package = "rmarkdown")
  res <- .report(.empty_scan(), format = "pdf")
  expect_equal(seen$format, "pdf_document")
  expect_true(any(grepl("No runs were found", seen$md)))
  expect_match(res$report_file, "[.]pdf$")
  expect_false(file.exists(sub("pdf$", "md", res$report_file)))
})

test_that("reportRUNS() writes a real PDF, with and without runs", {
  skip_on_cran()
  skip_if_not_installed("rmarkdown")
  skip_if_not(nzchar(Sys.which("pdflatex")) && rmarkdown::pandoc_available(), "no LaTeX or pandoc")
  full <- scanRUNS(.kijas("bed"), method = "sliding", minSNP = 15, minLengthBps = 1e5,
                   nThreads = 1, verbose = FALSE)
  for (roh in list(.empty_scan(), full)) {
    res <- .report(roh, format = "pdf")
    expect_gt(file.size(res$report_file), 1000)
  }
})

test_that("the permutation engine rejects a snp_freq of the wrong length", {
  p <- .kijas("bed")
  base <- sub("[.]bed$", "", p)
  expect_error(
    detectRUNS:::C_perm_roh_islands(p, paste0(base, ".bim"), paste0(base, ".fam"), 1:3,
                                    0L, 0L, 15L, 1L, 1L, 1000L, 1000000L, 15L, 0.05,
                                    1L, 1L, 0.99, 1L),
    "snp_freq has 3 values")
})
