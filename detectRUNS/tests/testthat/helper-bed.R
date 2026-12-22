# Helpers for the tests that write PLINK .bed files from the Kijas example data
# (test_bed_size.R, test_islands_layout.R).

.kijas <- function(e) system.file("extdata", paste0("Kijas2016_Sheep_subset.", e), package = "detectRUNS")

# Copy the Kijas .bed/.bim/.fam into a new temp directory; returns the prefix.
.copy_kijas <- function() {
  d <- tempfile("kijas"); dir.create(d)
  for (e in c("bed", "bim", "fam")) file.copy(.kijas(e), file.path(d, paste0("k.", e)))
  file.path(d, "k")
}

# 2-bit genotype codes of the Kijas .bed (SNP-major), as an animal x SNP matrix.
.kijas_codes <- function() {
  n_snp <- length(readLines(.kijas("bim"))); n_ind <- length(readLines(.kijas("fam")))
  rb  <- ceiling(n_ind / 4)
  raw <- as.integer(readBin(.kijas("bed"), "raw", file.size(.kijas("bed")))[-(1:3)])
  codes <- matrix(0L, n_ind, n_snp)
  for (s in seq_len(n_snp)) {
    b <- raw[((s - 1) * rb + 1):(s * rb)]
    codes[, s] <- as.vector(rbind(b %% 4L, (b %/% 4L) %% 4L, (b %/% 16L) %% 4L, b %/% 64L))[seq_len(n_ind)]
  }
  codes
}

# Write an animal x SNP matrix of 2-bit codes as a .bed. "snp": one row per SNP
# (layout byte 0x01); "individual": one row per animal (0x00). Each row is
# padded to a whole byte.
.write_bed <- function(codes, path, layout = c("snp", "individual")) {
  layout <- match.arg(layout)
  pack <- function(v) {
    v <- c(v, rep(0L, (-length(v)) %% 4)); m <- matrix(v, 4)
    as.raw(m[1, ] + 4L * m[2, ] + 16L * m[3, ] + 64L * m[4, ])
  }
  body <- if (layout == "snp") lapply(seq_len(ncol(codes)), function(s) pack(codes[, s]))
          else                 lapply(seq_len(nrow(codes)), function(i) pack(codes[i, ]))
  writeBin(c(as.raw(c(0x6c, 0x1b, if (layout == "snp") 0x01 else 0x00)), unlist(body)), path)
}

# Write the Kijas data (optionally only some animals) as prefix.bed/.bim/.fam in
# the given layout; returns the path of the .bed.
.write_kijas <- function(prefix, layout, animals = NULL) {
  codes <- .kijas_codes()
  fam   <- readLines(.kijas("fam"))
  if (!is.null(animals)) { codes <- codes[animals, , drop = FALSE]; fam <- fam[animals] }
  .write_bed(codes, paste0(prefix, ".bed"), layout)
  file.copy(.kijas("bim"), paste0(prefix, ".bim"), overwrite = TRUE)
  writeLines(fam, paste0(prefix, ".fam"))
  paste0(prefix, ".bed")
}
