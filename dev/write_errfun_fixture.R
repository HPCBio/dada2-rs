#!/usr/bin/env Rscript
# write_errfun_fixture.R
#
# Write a test fixture pinning R DADA2's noqualErrfun or makeBinnedQualErrfun
# output for one `learn-errors` JSON's `trans` matrix (#120). The functions are
# Benjamin Callahan's, from the installed dada2 package (R/errorModels.R).
# tests/errfun_r.rs checks that our port reproduces the stored rates.
#
# Run it on arm64 R: x86-64 R sums colSums in 80-bit long double, so its
# diagonals can differ from plain double arithmetic by one ulp (see
# docs/findings/errfun-r-parity.md).
#
# Usage:
#   Rscript dev/write_errfun_fixture.R <learn_errors.json> <out.json> noqual [pseudocount]
#   Rscript dev/write_errfun_fixture.R <learn_errors.json> <out.json> binned-qual <q1,q2,...>
#
# FIXTURE_SOURCE= sets the fixture's "source" text (default: the input file name).

suppressPackageStartupMessages({ library(jsonlite); library(dada2) })
a <- commandArgs(TRUE)
if (length(a) < 3) stop("usage: write_errfun_fixture.R <in.json> <out.json> noqual|binned-qual [arg]")
j <- fromJSON(a[1], simplifyMatrix = TRUE)
trans <- j$trans
storage.mode(trans) <- "integer"
nq <- ncol(trans)
dimnames(trans) <- list(
  paste0(rep(c("A", "C", "G", "T"), each = 4), "2", rep(c("A", "C", "G", "T"), 4)),
  as.character(0:(nq - 1)))

out <- list(
  errfun = a[3],
  r_version = paste(R.version$major, R.version$minor, sep = "."),
  dada2_version = as.character(packageVersion("dada2")),
  r_arch = R.version$arch,
  source = Sys.getenv("FIXTURE_SOURCE", basename(a[1])),
  trans = unname(trans))
if (a[3] == "noqual") {
  pc <- if (length(a) >= 4) as.numeric(a[4]) else 1
  out$pseudocount <- pc
  err <- noqualErrfun(trans, pseudocount = pc)
} else if (a[3] == "binned-qual") {
  bins <- as.numeric(strsplit(a[4], ",")[[1]])
  out$binned_quals <- bins
  err <- suppressWarnings(makeBinnedQualErrfun(bins)(trans))
} else stop("errfun must be noqual or binned-qual")
out$r_err <- unname(err)
# 17 significant digits round-trip every double; digits = NA gives only 15.
writeLines(toJSON(out, digits = I(17), auto_unbox = TRUE), a[2])
cat("wrote", a[2], "(", nrow(err), "x", ncol(err), ")\n")
