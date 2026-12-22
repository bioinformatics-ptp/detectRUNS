## Tests for plotting functions
## All plots are rendered to a tempfile pdf so no Rplots.pdf is created.

library(testthat)
library(detectRUNS)

context("Plotting functions")

# Fixtures (local test files — fast, CRAN-safe)
ped_file  <- "test.ped"
map_file  <- "test.map"
runs_file <- "test.ROHet.sliding.csv"

.runs_df <- suppressMessages(
    readExternalRuns(inputFile = runs_file, program = "detectRUNS")
)

.roh_plot <- suppressWarnings(suppressMessages(
    scanRUNS(ped_file, method = "consecutive",
             minSNP = 10, maxOpp = 1, maxMiss = 1,
             minLengthBps = 50000, verbose = FALSE)
))

# Helper: redirect any stray graphics output to a tempfile
.with_null_dev <- function(expr) {
    tmp <- tempfile(fileext = ".pdf")
    grDevices::pdf(tmp)
    on.exit({ grDevices::dev.off(); unlink(tmp) }, add = TRUE)
    force(expr)
}

# ---------------------------------------------------------------------------
# plot_manhattanRuns
# ---------------------------------------------------------------------------
test_that("plot_manhattanRuns produces a file in tempdir without error", {
    out <- tempfile()
    .with_null_dev(
        expect_no_error(
            suppressWarnings(suppressMessages(
                plot_manhattanRuns(.runs_df, ped_file, map_file,
                                   savePlots = TRUE, outputName = out)
            ))
        )
    )
})

# ---------------------------------------------------------------------------
# plot_Runs — prints to device, does not return a value
# ---------------------------------------------------------------------------
test_that("plot_Runs runs without error for non-empty results", {
    skip_if(nrow(.roh_plot$runs) == 0L, "no runs in test dataset")
    .with_null_dev(
        expect_no_error(suppressWarnings(suppressMessages(
            plot_Runs(.roh_plot)
        )))
    )
})

# ---------------------------------------------------------------------------
# plot_DistributionRuns
# ---------------------------------------------------------------------------
test_that("plot_DistributionRuns runs without error", {
    skip_if(nrow(.roh_plot$runs) == 0L, "no runs in test dataset")
    .with_null_dev(
        expect_no_error(suppressWarnings(suppressMessages(
            plot_DistributionRuns(.roh_plot)
        )))
    )
})

# ---------------------------------------------------------------------------
# plot_InbreedingChr
# ---------------------------------------------------------------------------
test_that("plot_InbreedingChr runs without error", {
    .with_null_dev(
        expect_no_error(suppressWarnings(suppressMessages(
            plot_InbreedingChr(.roh_plot)
        )))
    )
})

test_that("an empty length class does not shift the labels of the next ones (issue #41)", {
    # one 1 Mb and one 24 Mb run: classes 2-4, 4-8 and 8-16 are empty
    r <- data.frame(group = "A", id = c("x1", "x2"), chrom = "2", nSNP = 20L,
                    from = 1e6, to = c(2e6, 25e6), lengthBps = c(1e6, 24e6), stringsAsFactors = FALSE)
    map <- system.file("extdata", "Kijas2016_Sheep_subset.map", package = "detectRUNS")

    invisible(capture.output(s <- suppressMessages(summaryRuns(r, mapFile = map, snpInRuns = FALSE))))
    expect_equal(as.character(s$summary_ROH_mean_class$CLASS), c("0-2", ">16"))

    pdf(NULL); on.exit(dev.off(), add = TRUE)
    suppressMessages(plot_DistributionRuns(r, mapFile = map, style = "MeanClass"))
    expect_equal(as.character(ggplot2::last_plot()$data$CLASS), c("0-2", ">16"))
})
