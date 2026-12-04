# Run R DADA2's table operations on dada2-rs sequence-table JSONs, for parity
# checks of merge-sequence-tables (#311) and collapse-no-mismatch (#310) at scale.
#
#   Rscript dev/seqtab_ops_r.R <op> <out.json> <table.json>...
#
# ops: collapse, collapse-identical, shift, merge, merge-tryrc, merge-sum.
# `shift` runs isShiftDenovo's test over all pairs on CORES (env, default 1)
# cores, recording flags for flagSubseqs FALSE and TRUE in one pass.
# Output: {samples, sequences, counts, seconds}, or {exclude, include, seconds}.

suppressPackageStartupMessages({
  library(dada2)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
op <- args[[1]]
out <- args[[2]]
inputs <- args[-(1:2)]

read_tab <- function(path) {
  d <- fromJSON(path, simplifyMatrix = TRUE)
  m <- d$counts
  if (!is.matrix(m)) m <- matrix(m, nrow = length(d$samples), byrow = TRUE)
  storage.mode(m) <- "integer"
  dimnames(m) <- list(d$samples, d$sequences)
  m
}

write_tab <- function(tab, seconds) {
  obj <- list(samples = I(rownames(tab)), sequences = I(colnames(tab)),
              counts = unname(tab), seconds = unbox(seconds))
  write(toJSON(obj), out)
}

# isShiftDenovo's per-pair test (isShiftedPair), both flagSubseqs settings from
# one alignment; stops at the first parent that settles both.
shift_flags <- function(tab, cores) {
  tab <- collapseNoMismatch(tab, identicalOnly = TRUE) # isShiftDenovo's getUniques sums
  tot <- colSums(tab)
  seqs <- colnames(tab)
  one <- function(i) {
    sq <- seqs[[i]]
    ex <- inc <- FALSE
    for (par in seqs[tot > tot[[i]]]) {
      al <- nwalign(sq, par, band = -1)
      e <- dada2:::C_eval_pair(al[1], al[2])
      if (e[["mismatch"]] == 0 && e[["indel"]] == 0 && e[["match"]] >= 20) {
        inc <- TRUE
        if (e[["match"]] < nchar(sq) && e[["match"]] < nchar(par)) ex <- TRUE
      }
      if (ex && inc) break
    }
    c(ex, inc)
  }
  res <- do.call(rbind, parallel::mclapply(seq_along(seqs), one, mc.cores = cores))
  list(exclude = I(seqs[res[, 1]]), include = I(seqs[res[, 2]]))
}

tabs <- lapply(inputs, read_tab)
t0 <- Sys.time()
secs <- function() as.numeric(difftime(Sys.time(), t0, units = "secs"))
q <- function(x) suppressMessages(x)

if (op == "shift") {
  res <- shift_flags(tabs[[1]], as.integer(Sys.getenv("CORES", "1")))
  res$seconds <- unbox(secs())
  write(toJSON(res), out)
} else {
  tab <- switch(op,
    "collapse"           = collapseNoMismatch(tabs[[1]]),
    "collapse-identical" = collapseNoMismatch(tabs[[1]], identicalOnly = TRUE),
    "merge"              = q(mergeSequenceTables(tables = tabs)),
    "merge-tryrc"        = q(mergeSequenceTables(tables = tabs, tryRC = TRUE)),
    "merge-sum"          = q(mergeSequenceTables(tables = tabs, repeats = "sum")),
    stop("unknown op: ", op))
  write_tab(tab, secs())
}
