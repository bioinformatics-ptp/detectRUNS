# detectRUNS (development version)

## Bug fixes

* **Chromosome names from the `.bim` are kept unchanged, and any number of
  chromosomes or scaffolds is supported** (#53, #34, #24, #23). Names that were
  not plain numbers (e.g. `chr2`, scaffolds) were replaced by internal indices
  (`100`, `101`, ...), and with more than 255 chromosomes several shared one
  index, so runs could be reported on the wrong chromosome. Each name now has
  its own 32-bit index.

* Statistics, plots and reports no longer drop or misorder chromosomes outside
  `0-99` and `X`/`Y`/`XY`/`MT`/`Z`/`W`, which caused errors in `summaryRuns()`
  and missing columns in `Froh_inbreeding(genome_wide = FALSE)`. Chromosomes
  are ordered numerically, then `X`, `Y`, `XY`, `MT`, `M`, `Z`, `W`, then other
  names; a leading `chr` is ignored when sorting.

* Chromosome names in the `.bim` must use ASCII characters and cannot be empty
  or `"NA"`: `scanRUNS()` and `readBimFile()` now stop with an error that lists
  the chromosomes to rename, before scanning.

* `$chrom_map` of a `RUNS` object now lists chromosomes in BIM order with
  indices `0, 1, 2, ...`. Results for datasets that were not affected by the bug
  are unchanged.

* `runsIslands()` returned a wrong (negative) threshold with more than 32767
  animals, and `scanRUNS()` with `maxOppRun` / `maxMissRun` kept runs with more
  than 32767 opposite or missing genotypes, because these counts were stored in
  16 bits (#54). They are now 32-bit. `runsIslands()` also keeps the permuted
  counts as a histogram instead of storing every value, so its memory no longer
  grows with SNPs times permutations; thresholds are unchanged.

* The ROHB binary format used by the legacy save/load code is now version 3
  (32-bit chromosome indices and run counters). `loadRUNS()` reads only
  version 3 and stops with an error on versions 1 and 2, which were written only
  by unreleased development builds; regenerate them with `saveRUNS()`.
  `saveRUNS()` itself writes RDS files, as its help page now says.

* `scanRUNS()` and `runsIslands()` now check that the size of the `.bed` matches
  the `.bim` and `.fam`, and stop with an error before scanning if it does not
  (#52). A truncated `.bed`, or a `.fam` with a different number of animals,
  either crashed R (bus error) or silently returned wrong runs. The expected
  size of an individual-major `.bed` is now computed with its own row length.

* `Froh_inbreeding()`, `Froh_inbreedingClass()` (and so `summaryRuns()`) and
  `plot_PatternRuns()` now identify an animal by `group` + `id`, like the FID +
  IID of PLINK (#55). Two animals with the same `id` in different groups were
  merged, and each one got the sum of both. Results for data without repeated
  ids are unchanged.

* `plot_DistributionRuns()` and `summaryRuns()` no longer shift the class labels
  of the mean run length when a class is empty (#41). The fix had been lost in a
  merge.

* `runsIslands()` now reads individual-major `.bed` files (one row per animal)
  correctly (#69). It read every file as SNP-major, so on an individual-major
  file its thresholds and islands were wrong, without any message. Both layouts
  now give the same result, as with `scanRUNS()`; results for SNP-major files
  are unchanged.

* `scanRUNS()` and `runsIslands()` now stop on a `.bim` position that is not a
  plain integer (#79). A value such as `1e+05`, which `write.table()` writes for
  100000, was read as 1, so runs had wrong coordinates and lengths.

* `scanRUNS()` with binary input now stops when `minSNP`, `maxOpp`, `maxMiss`,
  `minLengthBps`, `maxGap` or `windowSize` is not finite or is larger than
  2147483647 (#79). `maxGap = Inf` or `3e9` returned zero runs without any
  message.

* `scanRUNS()` with binary input now applies `maxOppRun`, `maxMissRun` and
  `minDensity` while scanning (#79). The discarded runs were removed from
  `$runs` but still counted in `$summary` and `$snp_freq`, which
  `runsIslands()` uses. `$runs` is unchanged.

* `runsIslands()` now reads the `.bim` and `.fam` that were given to `scanRUNS()`
  (`bimFile`, `famFile`), not the ones next to the `.bed` (#79). It also stops
  when the SNPs or the number of animals differ from the scan: with another
  dataset in `bed_path` it read past the end of `snp_freq`.

* `reportRUNS()` now shows the SNP Manhattan plot of every group (#79). The
  pages overwrote each other in one PNG, so only the last group was shown. The
  files are now `manhattan_snp_freq_1.png`, `_2.png`, and so on.

* `reportRUNS()` now writes a short report saying that no runs were found when
  the scan is empty, instead of stopping with an error (#79).

* `as_RUNS()` now returns `total_length_bp` as a numeric value (#79). Totals
  above 2147483647 bp were `NA`.

* `as_RUNS()` now accepts a table with no runs when neither `genotypeFile` nor
  `bedFile` is given (#79). It stopped with an error.

* `runsAssociation()` no longer merges animals with the same `id` in different
  groups (#79). Such animals are now matched on `group` + `id`, so `pheno` needs
  a `group` column; it stops if the column is missing. Data with unique ids is
  matched on `id`, as before.

* `tableRunsCpp()` now calls `tableRuns()` and gives the same regions (#79). Its
  C++ code did not count the last SNP of a chromosome and group, and joined it
  to the open region even when not adjacent. Regions of one SNP are now listed,
  as by `tableRuns()`.

## Speed

* `tableRuns()` is much faster (#59): its tables are built from vectors in one
  step instead of one data frame per region and per group. The output is
  unchanged. `snpInsideRuns()`, used by `tableRuns()`,
  `summaryRuns(snpInRuns = TRUE)`, `plot_SnpsInRuns()` and
  `plot_manhattanRuns()`, is built the same way, with the same output.

## Deprecated

* The `nCores` argument of `tableRuns()` is deprecated and ignored (#59): it
  has not been used since the parallel version was removed, and the function
  no longer needs it. Passing it gives a warning; it will be removed in a
  future release.

## Documentation

* The help page of `scanRUNS()` has a new section, "Differences from
  detectRUNS 0.9.x" (#63). Since 1.0.0 the sliding method can give slightly
  different runs from 0.9.x, as intended: windows are built per chromosome
  (BED input), runs are split at gaps larger than `maxGap`, and a SNP whose
  fraction of passing windows equals `threshold` is in the run (`>=`, as in
  PLINK). For both methods `lengthBps` is now `to - from + 1`. The help of
  `threshold` and `maxGap` and the vignette now describe the comparisons
  correctly; a new test pins these behaviours.

## Changed results

* A gap of exactly `maxGap` between two SNPs no longer splits a run with the
  consecutive method (#78): a run is split only where the gap is larger than
  `maxGap`, as with the sliding method and PLINK. Results change only when two
  consecutive SNPs are exactly `maxGap` apart. This also applies to the null
  model of `runsIslands()`.

# detectRUNS 1.1.0

## New features

* **`runsIslands()`**: permutation-based ROH island detection (Falchi et al. 2026,
  BMC Genomics). For each chromosome, builds a null SNPROH distribution by randomly
  permuting sample identity `n_perm` times (default 1000) and re-running the ROH scan.
  SNPs whose real SNPROH exceeds the chromosome-specific 99th-percentile threshold are
  declared ROH islands. The permutation loop is fully parallelised in C++ via OpenMP.

* **`RUNS` object** now stores `$bed_path` and `$scan_params` (BED-engine scans only),
  allowing `runsIslands()` to automatically reuse the original scan parameters without
  requiring the user to re-specify them.

# detectRUNS 1.0.0

## Major new features

* **C++ BED engine**: native reader for PLINK binary (BED/BIM/FAM) files, parallelised
  via OpenMP. Replaces R-level PED parsing for large datasets. Results are validated
  to be byte-identical to PLINK `--homozyg` output.

* **`scanRUNS()`**: new unified entry point replacing the deprecated
  `slidingRUNS.run()` and `consecutiveRUNS.run()`. Auto-detects file format
  (BED or PED) from the file extension. Returns a `RUNS` S3 object.

* **`RUNS` S3 class**: `scanRUNS()` now returns a rich object that carries the
  run table, per-individual summary, chromosome lengths, sample info, and SNP map.
  All downstream functions (`summaryRuns`, `Froh_inbreeding`, all plot functions)
  accept a `RUNS` object directly — no file paths needed after the initial scan.

* **`saveRUNS()` / `loadRUNS()`**: binary serialisation of scan results to ROHB
  format. Save once, reload instantly in future sessions without re-running the scan.

* **`as_RUNS()`**: build a `RUNS` object from pre-existing results (e.g. loaded via
  `readExternalRuns()` or from an earlier session).

## Dependency removal

* Removed `plyr`, `itertools`, `iterators`, and `reshape2` from `Imports`.
  All functionality replaced with base R and `data.table` equivalents.
  Remaining imports: `ggplot2`, `Rcpp`, `gridExtra`, `data.table`.

## API changes

* `snpInsideRuns()` signature changed: third argument is now `sample_info`
  (a `data.frame` with `group`/`id` columns) instead of `genotypeFile`.
  Callers updated accordingly.

* `plot_PatternRuns()`: removed unused `mapFile` parameter.

## Bug fixes

* Fixed silent wrong output in `snpInsideRuns()`: column was named `"GROUP"`
  but callers expected `"BREED"` (affected `plot_SnpsInRuns` and
  `plot_manhattanRuns`).

* Fixed `tableRuns()` crash on empty results (`seq(1, 0)` returns `c(1, 0)`
  not an empty vector).

* Fixed `guides(fill=FALSE)` deprecation warnings across plot functions
  (changed to `guides(fill="none")`).

## New functions

* **`runsAssociation()`**: tests the association between run presence/absence and
  a quantitative phenotype using linear regression. For each run region carried by
  at least `minFreq` fraction of individuals, fits `phenotype ~ run_presence` and
  returns effect sizes with Bonferroni and Benjamini-Hochberg FDR-adjusted p-values.
  Accepts an `ROH` object or a plain data.frame of runs.

## Breaking changes

* Minimum R version raised from 3.0.0 to **4.1.0** (required for native pipe and
  lambda syntax used in the new C++ engine glue code).

* `slidingRUNS.run()` and `consecutiveRUNS.run()` are now **deprecated**. They
  still work but emit a deprecation warning. They will be removed in a future release.
  Migrate to `scanRUNS(..., method = "sliding")` and
  `scanRUNS(..., method = "consecutive")` respectively. Note: the return value is
  now a `RUNS` object instead of a plain `data.frame`; use `as.data.frame()` on the
  result if needed for backward-compatible downstream code.

* `tableRunsCpp()` (low-level C++ wrapper, previously `tableRuns` in RcppExports)
  is no longer exported. Use the public `tableRuns()` function from `Stats.R`.

## Backward compatibility

* `saveROH()`, `loadROH()`, `as_ROH()`, and `rohIslands()` are kept as deprecated
  aliases for `saveRUNS()`, `loadRUNS()`, `as_RUNS()`, and `runsIslands()`.
  They will be removed in a future release.

* All statistics and plot functions still accept a plain `data.frame` alongside
  explicit `mapFile=` / `genotypeFile=` arguments.

# detectRUNS 0.9.7

## New features

* New `classifyRuns()` method to bin ROH by size classes, replacing the previous ad-hoc approach.
* `tableRuns()` reimplemented in C++ (`tableRunsCpp`) for improved performance; threshold filtering now applied before per-breed evaluation.
* `snpInsideRunsCpp()` now returns a `Number` column; population counts computed outside the C++ loop for efficiency.
* `plot_manhattanRuns()` gains parameters to control output file type, plot width/height, reference threshold, and font size.
* `summaryRuns()` output now includes corrected mean chromosome ROH dataset descriptions.
* Added GitHub Actions CI/CD workflows (R CMD check, test coverage); removed legacy Travis CI configuration.
* Added pull request and issue templates.

## Bug fixes

* Fixed R CMD check warnings: C++ format specifier, Rd math notation, and `.Rbuildignore` entries.
* Fixed class labels in `plot_DistributionRuns()` and `summaryRuns()` (closes #41).
* Fixed threshold check in `tableRuns()`.
* Fixed bug in `tableRuns()` filtering logic.
* Fixed CHR casting to string in `snpInsideRunsCpp()`.
* `tableRuns()` now skips gracefully when no data are available for a subset.
* `plot_InbreedingChr()` and `plot_DistributionRuns()` updated for compatibility with ggplot2 `guides(fill = "none")`.

# detectRUNS 0.9.6

## Bug fixes

* Removed compilation warnings in C++ code.
* Removed outdated vignette files.

# detectRUNS 0.9.5

## Minor changes

* Updated references in `DESCRIPTION`.

# detectRUNS 0.9.4

## Bug fixes

* Functions no longer write files to the current working directory (closes security concern).

## Minor changes

* Removed examples from non-exported functions to clean up documentation.
* Updated package description.
* Added CI badges and coverage integration.

# detectRUNS 0.9.3

## Major changes

* First submission to CRAN.

# detectRUNS 0.9.2

## Major changes

* Split main entry point into two dedicated functions: `slidingRUNS.run()` and `consecutiveRUNS.run()`.
* `snpInsideRunsCpp()` implemented in C++ for performance.
* New plotting function: `plot_InbreedingChr()`.
* Added pre-calculated example runs data for use in examples and vignette.
* Renamed variables for consistency across functions and plots.

## Bug fixes

* Fixed bug in `snpInsideRuns()`.
* Fixed examples and suppressed spurious NOTEs during tests.

# detectRUNS 0.6.6

## Major changes

* `consecutiveRuns()` reimplemented in C++ (`consecutiveRunsCpp()`).
* `snpInRun()` and related sliding window functions ported to C++.
* New `plot_DistributionRuns()` function for run length distribution by size class.

## Bug fixes

* Fixed bug in `snpInsideRunsCpp()`.
* Fixed `find_Chromosome_length()` and `reorderDF()`.

# detectRUNS 0.6.2

## Major changes

* `consecutiveRuns()` fully reimplemented in C++ (`consecutiveRunsCpp()`).
* Code refactoring across sliding window and consecutive runs functions.

## Bug fixes

* Fixed `createRunDf()` bugs.
* Fixed `slidingWindowCpp()`.
* Fixed opposite/missing genotype calculation in C++.

# detectRUNS 0.6.1

## Major changes

* New example data files (`.ped`/`.map`).
* Updated and fixed `createRUNdf()` with tests.
* Fixed `reorderDF()` using `dcast()` for long-to-wide conversion.

## Bug fixes

* Fixed `snpRunCpp()`.
* Fixed `homoZygotTest()` and `heteroZygotTest()`.

# detectRUNS 0.5.0

## Major changes

* Added checks for maximum opposite genotypes and maximum missing genotypes within runs (`maxOppRun`, `maxMissRun`).
* New functions: `summaryRuns()`, `Froh_inbreeding()`, `Froh_inbreedingClass()`, `tableRuns()`.
* `consecutiveRuns()` rewritten with improved logic.
* `reorderDF()` added to sort results by chromosome.

## Bug fixes

* Fixed `Stats.R` edge cases with empty subsets.
* Fixed `SnpInRun()` indexing bug in sliding window overlap.

# detectRUNS 0.4.5

## Major changes

* Implemented `consecutiveRuns()` as a second ROH detection method.
* Added Manhattan plot for ROH.
* Fixed bugs in `consecutiveRuns()` start/end position tracking and NA handling.
* Improved documentation throughout.

# detectRUNS 0.2.5

## New features

* New `readPOPCpp()` function to extract population/ID information from ped files.
* New `readFromPlink()` function.
* Improved handling of missing genotype values.

# detectRUNS 0.2.4

## Bug fixes

* Fixed small bug in `plotSNPinside()`.
* Removed `Rcpp::function` import causing errors and warnings.
* Replaced `data.table` ped scanning with line-by-line reading for robustness.

# detectRUNS 0.2.3

## New features

* Added `pedConvert()` function for ped format conversion.
* Input file validation: missing allele pairs in ped now throw an error.

## Bug fixes

* Fixed bugs in `RUNS.run()`.
* Fixed plot functions.

# detectRUNS 0.2.2

## Experimental

* Explored loading genotypes using `bigmemory` (not retained in later versions).

# detectRUNS 0.2.1

## Major changes

* Core functions ported to C++: `genoConvert()`, `homoZygotTest()`, `heteroZygotTest()`, `slidingWindow()`.
* Switched to using C++ functions in main `RUNS.run()` pipeline.
* `prints` replaced with `messages` throughout.
* Renamed `window` parameter to `windowSize` for clarity.
* Added tests and examples for core functions.

# detectRUNS 0.2.0

## Major changes

* First C++ function added (`genoConvertCpp()`).
* Added `snpInRunCpp()` with full row testing.
* New plotting functions for performance visualization.
* Added `detected.ROHet.csv` in `inst/extdata`.
* Package made compatible with `devtools::check()`.

# detectRUNS 0.1

## Major changes

* Initial development version.
