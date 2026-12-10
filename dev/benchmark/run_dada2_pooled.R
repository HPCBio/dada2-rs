#!/usr/bin/env Rscript
# run_dada2_pooled.R
# ---------------------------------------------------------------------------
# Reference R DADA2 full pipeline with POOLED denoising (pool=TRUE), used as
# the R side of the dada2-rs pooled benchmark (see bench_pooled.py).
#
# pool=TRUE is the worst case for runtime/memory: all per-sample uniques are
# pooled and denoised together, so this is the most demanding comparison.
#
# Two platforms:
#   illumina : paired-end. filterAndTrim -> learnErrors(F,R) ->
#              dada(pool=TRUE) -> mergePairs -> makeSequenceTable ->
#              removeBimeraDenovo
#   pacbio   : single-end long reads. filterAndTrim(minLen/maxLen) ->
#              learnErrors(PacBioErrfun, BAND_SIZE=32) ->
#              dada(pool=TRUE, BAND_SIZE=32, HOMOPOLYMER_GAP_PENALTY=-1) ->
#              makeSequenceTable -> removeBimeraDenovo
#
# Per-step elapsed wall time is printed in a parser-friendly form:
#   BENCH_STEP<TAB><name><TAB><elapsed_seconds>
# so the Python driver can break the run down by step. Overall process wall
# time and peak RSS are captured by the driver wrapping this whole script.
#
# Usage (key=value args, all but platform/input/outdir optional):
#   Rscript run_dada2_pooled.R platform=illumina input=/path/raw outdir=/path/out \
#       threads=1 nbases=1e8 fwd_pattern='_R1' rev_pattern='_R2' \
#       trunc_len=240,160 max_ee=2,2 trunc_q=2 max_n=0 [prefiltered=true]
#       [errfun=loess|noqual|binned-qual|pacbio] [binned_quals=2,11,25,37]
#
#   Rscript run_dada2_pooled.R platform=pacbio input=/path/raw outdir=/path/out \
#       threads=1 nbases=1e8 min_len=1000 max_len=1600 max_ee=2 trunc_q=0 \
#       band=32 homo_gap=-1
# ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(dada2))

## ---- argument parsing (key=value) ----------------------------------------
args <- commandArgs(trailingOnly = TRUE)
kv <- list()
for (a in args) {
  if (!grepl("=", a, fixed = TRUE)) stop(sprintf("bad arg (need key=value): %s", a))
  parts <- strsplit(a, "=", fixed = TRUE)[[1]]
  kv[[parts[1]]] <- paste(parts[-1], collapse = "=")
}
getv  <- function(k, default = NULL) if (!is.null(kv[[k]])) kv[[k]] else default
getn  <- function(k, default) if (!is.null(kv[[k]])) as.numeric(kv[[k]]) else default
getnv <- function(k, default) if (!is.null(kv[[k]])) as.numeric(strsplit(kv[[k]], ",")[[1]]) else default

platform <- getv("platform")
input    <- getv("input")
outdir   <- getv("outdir")
if (is.null(platform) || is.null(input) || is.null(outdir))
  stop("required: platform=, input=, outdir=")

threads <- getn("threads", 1)
nbases  <- getn("nbases", 1e8)
multithread <- if (threads > 1) threads else FALSE
# pool: "true" -> TRUE (pooled), "false" -> FALSE (per-sample), "pseudo" -> "pseudo"
pool_in   <- getv("pool", "true")
pool_flag <- if (pool_in == "pseudo") "pseudo" else !identical(pool_in, "false")
pseudo_prev  <- getn("pseudo_prevalence", 2)
pseudo_abund <- getn("pseudo_min_abundance", NA)
pseudo_abund <- if (is.na(pseudo_abund)) Inf else pseudo_abund   # R PSEUDO_ABUNDANCE default Inf

# R derep input mode: "filenames" (default) -> dada() dereps on the fly (one
# sample resident; streamed). "objects" -> derepFastq() up front and pass the
# list so dada() holds ALL derep objects resident (~ dada2-rs --cache-samples).
# See bench_step.R for the full rationale.
r_derep_mode <- getv("r_derep_mode", "filenames")
dada_input <- function(filts) {
  if (identical(r_derep_mode, "objects")) derepFastq(filts) else filts
}

# prefiltered=true: the inputs are already filtered (Illumina); no filter step.
prefiltered <- identical(tolower(getv("prefiltered", "false")), "true")
# errfun=loess|noqual|binned-qual|pacbio (+ binned_quals=a,b,c): the R function
# behind each dada2-rs --errfun value. Default is the platform's usual one.
errfun_name  <- getv("errfun", if (identical(platform, "pacbio")) "pacbio" else
                        if (!is.null(kv[["binned_quals"]])) "binned-qual" else "loess")
binned_quals <- getnv("binned_quals", NULL)
errfun <- switch(errfun_name,
  loess  = loessErrfun,
  noqual = noqualErrfun,
  pacbio = PacBioErrfun,
  "binned-qual" = {
    if (is.null(binned_quals)) stop("errfun=binned-qual needs binned_quals=a,b,c")
    makeBinnedQualErrfun(binned_quals)
  },
  stop("errfun must be loess, noqual, binned-qual or pacbio, got ", errfun_name))
cat(sprintf("errfun: %s%s\n", errfun_name,
            if (is.null(binned_quals)) "" else paste0(", anchors ", paste(binned_quals, collapse = ","))))

filt_dir <- file.path(outdir, "filtered_R")
dir.create(filt_dir, showWarnings = FALSE, recursive = TRUE)

## ---- timing helper -------------------------------------------------------
# Runs expr, prints BENCH_STEP line, returns expr's value.
timed <- function(name, expr) {
  t <- system.time(val <- force(expr))
  # Leading \n: dada(pool="pseudo") prints progress without a trailing newline,
  # which would otherwise prepend onto this line and defeat the ^-anchored parser.
  cat(sprintf("\nBENCH_STEP\t%s\t%.2f\n", name, t[["elapsed"]]))
  flush(stdout())
  val
}

## =========================================================================
if (platform == "illumina") {
  fwd_pat <- getv("fwd_pattern", "_R1")
  rev_pat <- getv("rev_pattern", "_R2")
  trunc_len <- getnv("trunc_len", c(240, 160))
  max_ee    <- getnv("max_ee", c(2, 2))
  trunc_q   <- getn("trunc_q", 2)
  max_n     <- getn("max_n", 0)

  fnFs <- sort(list.files(input, pattern = fwd_pat, full.names = TRUE))
  fnFs <- fnFs[grepl("\\.fastq(\\.gz)?$|\\.fq(\\.gz)?$", fnFs)]
  fnRs <- sub(fwd_pat, rev_pat, fnFs, fixed = TRUE)
  if (length(fnFs) == 0) stop("no forward reads found")
  if (!all(file.exists(fnRs))) stop("missing reverse reads for: ",
                                    paste(fnFs[!file.exists(fnRs)], collapse = ", "))
  sample.names <- sapply(strsplit(basename(fnFs), fwd_pat, fixed = TRUE), `[`, 1)
  cat(sprintf("illumina: %d paired samples\n", length(fnFs)))

  if (prefiltered) {
    filtFs <- fnFs; filtRs <- fnRs
  } else {
    filtFs <- file.path(filt_dir, paste0(sample.names, "_F_filt.fastq.gz"))
    filtRs <- file.path(filt_dir, paste0(sample.names, "_R_filt.fastq.gz"))

    timed("filter", filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                                  truncLen = trunc_len, maxN = max_n, maxEE = max_ee,
                                  truncQ = trunc_q, rm.phix = FALSE,
                                  compress = TRUE, multithread = multithread))
  }

  errF <- timed("learn_fwd", learnErrors(filtFs, nbases = nbases, errorEstimationFunction = errfun,
                                         multithread = multithread))
  errR <- timed("learn_rev", learnErrors(filtRs, nbases = nbases, errorEstimationFunction = errfun,
                                         multithread = multithread))

  # dada() re-fits err with errorEstimationFunction (loessErrfun unless given), and
  # pool="pseudo" denoises round 2 with that re-fit; pass learnErrors' errfun so
  # the re-fit matches the model, as dada-pseudo --reestimate-err-between-rounds does.
  ddF <- timed("dada_fwd", dada(dada_input(filtFs), err = errF, pool = pool_flag,
                                errorEstimationFunction = errfun,
                                PSEUDO_PREVALENCE = pseudo_prev, PSEUDO_ABUNDANCE = pseudo_abund,
                                multithread = multithread))
  ddR <- timed("dada_rev", dada(dada_input(filtRs), err = errR, pool = pool_flag,
                                errorEstimationFunction = errfun,
                                PSEUDO_PREVALENCE = pseudo_prev, PSEUDO_ABUNDANCE = pseudo_abund,
                                multithread = multithread))

  mergers <- timed("merge", mergePairs(ddF, filtFs, ddR, filtRs))
  seqtab  <- timed("make_table", makeSequenceTable(mergers))

} else if (platform == "pacbio") {
  min_len <- getn("min_len", 1000)
  max_len <- getn("max_len", 1600)
  max_ee  <- getn("max_ee", 2)
  trunc_q <- getn("trunc_q", 0)
  max_n   <- getn("max_n", 0)
  band    <- getn("band", 32)
  # homo_gap unset -> NULL -> R's HOMOPOLYMER_GAP_PENALTY falls back to GAP_PENALTY.
  homo    <- getn("homo_gap", NULL)
  pfwd    <- getv("primer_fwd"); prev <- getv("primer_rev")
  mm      <- getn("max_mismatch", 2)
  if (is.null(pfwd) || is.null(prev)) stop("pacbio needs primer_fwd= and primer_rev=")

  fns <- sort(list.files(input, pattern = "\\.fastq(\\.gz)?$|\\.fq(\\.gz)?$",
                         full.names = TRUE))
  if (length(fns) == 0) stop("no reads found")
  sample.names <- sub("\\.(fastq|fq)(\\.gz)?$", "", basename(fns))
  cat(sprintf("pacbio: %d samples\n", length(fns)))

  nop_dir <- file.path(outdir, "noprimers_R"); dir.create(nop_dir, showWarnings = FALSE)
  nops  <- file.path(nop_dir, paste0(sample.names, "_noprimer.fastq.gz"))
  filts <- file.path(filt_dir, paste0(sample.names, "_filt.fastq.gz"))
  rc <- utils::getFromNamespace("rc", "dada2")

  # primer.rev supplied 5'->3' (catalog); removePrimers wants it RC'd.
  timed("remove_primers", removePrimers(fns, nops, primer.fwd = pfwd,
                                        primer.rev = rc(prev), orient = TRUE,
                                        max.mismatch = mm, verbose = TRUE))

  timed("filter", filterAndTrim(nops, filts, minLen = min_len, maxLen = max_len,
                                maxN = max_n, maxEE = max_ee, truncQ = trunc_q,
                                rm.phix = FALSE, compress = TRUE,
                                multithread = multithread))

  err <- timed("learn", learnErrors(filts, nbases = nbases,
                                    errorEstimationFunction = errfun,
                                    BAND_SIZE = band, HOMOPOLYMER_GAP_PENALTY = homo,
                                    multithread = multithread))

  # As for Illumina: the pseudo re-fit uses learnErrors' errfun.
  dd <- timed("dada", dada(dada_input(filts), err = err, pool = pool_flag, BAND_SIZE = band,
                           HOMOPOLYMER_GAP_PENALTY = homo, errorEstimationFunction = errfun,
                           PSEUDO_PREVALENCE = pseudo_prev, PSEUDO_ABUNDANCE = pseudo_abund,
                           multithread = multithread))

  seqtab <- timed("make_table", makeSequenceTable(dd))

} else {
  stop(sprintf("unknown platform: %s (use illumina or pacbio)", platform))
}

seqtab.nochim <- timed("remove_bimera",
                       removeBimeraDenovo(seqtab, method = "consensus",
                                          multithread = multithread, verbose = TRUE))

## ---- report --------------------------------------------------------------
cat(sprintf("R pipeline done: %d samples x %d ASVs (%d after chimera removal)\n",
            nrow(seqtab.nochim), ncol(seqtab), ncol(seqtab.nochim)))
saveRDS(seqtab.nochim, file.path(outdir, "seqtab_nochim_R.rds"))

## ---- long-CSV export, for comparing against dada2-rs without R -----------
## Same schema as dev/concordance/write_reference.R (`sequence,sample,count`),
## which is what dev/concordance/compare_to_reference.py reads. Both the PRE- and
## post-chimera tables are written: chimera removal can mask or redistribute a
## denoising difference, so an implementation comparison should be made on the
## pre-chimera table, with the post-chimera one as the end-to-end view.
write_long_csv <- function(tab, path) {
  seqs <- colnames(tab)
  samples <- rownames(tab)
  con <- file(path, "w")
  on.exit(close(con))
  writeLines("sequence,sample,count", con)
  for (si in seq_len(nrow(tab))) {
    nz <- which(tab[si, ] > 0)
    if (length(nz)) {
      writeLines(sprintf("%s,%s,%d", seqs[nz], samples[si],
                         as.integer(tab[si, nz])), con)
    }
  }
  cat(sprintf("wrote %s: %d ASVs x %d sample(s)\n", path, ncol(tab), nrow(tab)))
}
write_long_csv(seqtab, file.path(outdir, "seqtab_R.csv"))
write_long_csv(seqtab.nochim, file.path(outdir, "seqtab_nochim_R.csv"))

cat(sprintf("\nBENCH_RESULT\tn_asv\t%d\n", ncol(seqtab.nochim)))
