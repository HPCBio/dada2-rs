#!/usr/bin/env Rscript
# taxonomy_r.R
# ---------------------------------------------------------------------------
# One step of R DADA2's taxonomy assignment as a standalone process, so
# bench_taxonomy.py can capture per-step wall time and peak RSS via os.wait4(),
# the same way it measures dada2-rs. Each step reloads R + dada2, which adds a
# ~150-200 MB baseline to its RSS (the same caveat as bench_step.R).
#
# Steps:
#   taxonomy : assignTaxonomy(outputBootstraps=TRUE) on a FASTA of queries.
#              Writes <out>.rds (list(tax, boot)) and <out>.csv.
#   species  : addSpecies() on the taxonomy .rds. dada2-rs assign-species
#              mirrors addSpecies (it applies matchGenera), not assignSpecies,
#              so this is the comparable R function. Writes <out>.csv.
#
# CSV columns: sequence, one column per level, then boot_<level> per level
# (species rows carry the taxonomy step's bootstraps; addSpecies adds none).
#
# The R-side call time (proc.time around the call alone) is printed as
# "R_CALL_SECONDS <s>" so the driver can report it next to the process wall.
#
# Usage (key=value args):
#   Rscript taxonomy_r.R step=taxonomy queries=q.fa ref=train.fa.gz out=tax \
#       threads=48 min_boot=50 seed=42
#   Rscript taxonomy_r.R step=species tax=tax.rds ref=species.fa.gz out=species
# ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(dada2))

args <- commandArgs(trailingOnly = TRUE)
kv <- list()
for (a in args) {
  if (!grepl("=", a, fixed = TRUE)) stop(sprintf("bad arg (need key=value): %s", a))
  parts <- strsplit(a, "=", fixed = TRUE)[[1]]
  kv[[parts[1]]] <- paste(parts[-1], collapse = "=")
}
need <- function(k) {
  if (is.null(kv[[k]])) stop(sprintf("missing required arg: %s", k))
  kv[[k]]
}
getv <- function(k, default) if (!is.null(kv[[k]])) kv[[k]] else default

write_tax_csv <- function(tax, boot, path) {
  df <- data.frame(sequence = rownames(tax), tax, check.names = FALSE,
                   stringsAsFactors = FALSE)
  if (!is.null(boot)) {
    b <- as.data.frame(boot, check.names = FALSE)
    colnames(b) <- paste0("boot_", colnames(boot))
    df <- cbind(df, b)
  }
  write.csv(df, path, row.names = FALSE, na = "")
}

step <- need("step")
out <- need("out")
cat(R.version.string, "dada2", as.character(packageVersion("dada2")), "\n")

if (step == "taxonomy") {
  seqs <- as.character(Biostrings::readDNAStringSet(need("queries")))
  names(seqs) <- NULL
  threads <- as.integer(getv("threads", "1"))
  # set.seed() does not reach assignTaxonomy's C-side RNG (dada2#1115); it is
  # set only so the R side is as pinned as R allows. Its run-to-run spread is
  # measured by running it more than once.
  set.seed(as.integer(getv("seed", "42")))
  t0 <- proc.time()[["elapsed"]]
  res <- assignTaxonomy(seqs, need("ref"),
                        minBoot = as.integer(getv("min_boot", "50")),
                        tryRC = FALSE, outputBootstraps = TRUE,
                        multithread = if (threads > 1) threads else FALSE,
                        verbose = TRUE)
  cat(sprintf("R_CALL_SECONDS %.3f\n", proc.time()[["elapsed"]] - t0))
  saveRDS(res, paste0(out, ".rds"))
  write_tax_csv(res$tax, res$boot, paste0(out, ".csv"))
} else if (step == "species") {
  res <- readRDS(need("tax"))
  t0 <- proc.time()[["elapsed"]]
  sp <- addSpecies(res$tax, need("ref"), allowMultiple = FALSE, tryRC = FALSE,
                   verbose = TRUE)
  cat(sprintf("R_CALL_SECONDS %.3f\n", proc.time()[["elapsed"]] - t0))
  write_tax_csv(sp, res$boot, paste0(out, ".csv"))
} else {
  stop(sprintf("unknown step: %s", step))
}
