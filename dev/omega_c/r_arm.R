#!/usr/bin/env Rscript
# r_arm.R — one learn-time OMEGA_C arm in R DADA2, the R side of #440.
#
# learnErrors(OMEGA_C = oc) on the forward (and reverse) reads, in the order
# given (nbases takes whole samples in that order, as dada2-rs does) ->
# dada(pool = TRUE) -> mergePairs (paired) -> makeSequenceTable ->
# removeBimeraDenovo(method = "consensus"). dada's own OMEGA_C stays at its
# default (1e-40), as in run_arm.sh.
#
# Writes to out/: errF.rds (errR.rds), seqtab.csv and seqtab_nochim.csv as long
# tables (sequence,sample,count), the format dev/compare_asvs.py reads.
#
# Usage (key=value):
#   Rscript r_arm.R oc=1e-40 out=DIR threads=12 names=names.txt fwd=fwd.txt [rev=rev.txt]
#     names/fwd/rev: one sample name / FASTQ path per line, same order
#   Optional: errfun=loess|pacbio|binned-qual binned_quals=3,10,... band=32
#             min_fold=3.5 (removeBimeraDenovo minFoldParentOverAbundance)
#
# DADA2 is by Benjamin Callahan et al.; every step here calls R DADA2 as the
# reference implementation.
suppressPackageStartupMessages(library(dada2))

kv <- list()
for (a in commandArgs(trailingOnly = TRUE)) {
  p <- strsplit(a, "=", fixed = TRUE)[[1]]
  kv[[p[1]]] <- paste(p[-1], collapse = "=")
}
for (k in c("oc", "out", "names", "fwd")) if (is.null(kv[[k]])) stop("required: ", k, "=")
oc <- as.numeric(kv$oc)
out <- kv$out
threads <- if (is.null(kv$threads)) 1 else as.integer(kv$threads)
mt <- if (threads > 1) threads else FALSE
nm <- readLines(kv$names)
fwd <- setNames(readLines(kv$fwd), nm)
rev <- if (is.null(kv$rev)) NULL else setNames(readLines(kv$rev), nm)
errfun <- switch(if (is.null(kv$errfun)) "loess" else kv$errfun,
  loess = loessErrfun,
  pacbio = PacBioErrfun,
  "binned-qual" = makeBinnedQualErrfun(as.numeric(strsplit(kv$binned_quals, ",")[[1]])),
  stop("errfun must be loess, pacbio or binned-qual"))
band <- if (is.null(kv$band)) 16 else as.numeric(kv$band)
# NULL keeps R's own removeBimeraDenovo default
min_fold <- if (is.null(kv$min_fold)) NULL else as.numeric(kv$min_fold)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
step <- function(name, expr) {
  t0 <- Sys.time()
  v <- force(expr)
  cat(sprintf("%s\t%s\t%.1f s\n", name, format(Sys.time(), "%T"),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  v
}
cat(R.version.string, "| dada2", as.character(packageVersion("dada2")), "| OMEGA_C", oc, "\n")

cat("errfun", if (is.null(kv$errfun)) "loess" else kv$errfun, "| BAND_SIZE", band, "| minFold", if (is.null(min_fold)) "default" else min_fold, "\n")
errF <- step("learnErrors fwd", learnErrors(fwd, OMEGA_C = oc, errorEstimationFunction = errfun,
                                            BAND_SIZE = band, multithread = mt))
saveRDS(errF, file.path(out, "errF.rds"))
ddF <- step("dada fwd", dada(fwd, err = errF, pool = TRUE, BAND_SIZE = band, multithread = mt))
if (!is.null(rev)) {
  errR <- step("learnErrors rev", learnErrors(rev, OMEGA_C = oc, errorEstimationFunction = errfun,
                                              BAND_SIZE = band, multithread = mt))
  saveRDS(errR, file.path(out, "errR.rds"))
  ddR <- step("dada rev", dada(rev, err = errR, pool = TRUE, BAND_SIZE = band, multithread = mt))
  mg <- step("mergePairs", mergePairs(ddF, fwd, ddR, rev))
  st <- makeSequenceTable(mg)
} else {
  st <- makeSequenceTable(ddF)
}
chim_args <- list(st, method = "consensus", multithread = mt)
if (!is.null(min_fold)) chim_args$minFoldParentOverAbundance <- min_fold
nc <- step("removeBimeraDenovo", do.call(removeBimeraDenovo, chim_args))

long <- function(m, path) {
  i <- which(m > 0, arr.ind = TRUE)
  d <- data.frame(sequence = colnames(m)[i[, 2]], sample = rownames(m)[i[, 1]], count = m[i])
  # samples with no reads still declare themselves
  empty <- setdiff(rownames(m), d$sample)
  if (length(empty)) d <- rbind(d, data.frame(sequence = colnames(m)[1], sample = empty, count = 0))
  gz <- gzfile(path, "w")
  write.csv(d, gz, row.names = FALSE, quote = FALSE)
  close(gz)
}
long(st, file.path(out, "seqtab.csv.gz"))
long(nc, file.path(out, "seqtab_nochim.csv.gz"))
cat(sprintf("ASVs %d -> %d after chimeras; reads %d -> %d\n", ncol(st), ncol(nc), sum(st), sum(nc)))
