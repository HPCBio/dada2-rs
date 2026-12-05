# R oracle for merge-sequence-tables (#311) and collapse-no-mismatch (#310).
#
# Builds small sequence tables from dada2's bundled sam1F/sam2F reads, runs R's
# mergeSequenceTables, collapseNoMismatch and isShiftDenovo on them, and writes
# inputs and R's outputs to tests/fixtures/seqtab_ops/ for tests/seqtab_ops.rs.
#
# Usage (from the repo root): Rscript dev/seqtab_ops_oracle.R

suppressPackageStartupMessages({
  library(dada2)
  library(jsonlite)
  library(digest)
})

out_dir <- file.path("tests", "fixtures", "seqtab_ops")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

md5 <- function(s) vapply(s, digest, "", algo = "md5", serialize = FALSE, USE.NAMES = FALSE)

# A table as make-sequence-table writes it.
write_input <- function(tab, name) {
  obj <- list(
    dada2_rs_command = unbox("make-sequence-table"),
    dada2_rs_version = unbox("r-oracle"),
    samples = I(rownames(tab)),
    sequences = I(colnames(tab)),
    sequence_ids = I(md5(colnames(tab))),
    counts = unname(tab)
  )
  write(toJSON(obj, pretty = TRUE), file.path(out_dir, paste0(name, ".json")))
}

# R's result: samples, sequences, counts.
write_expected <- function(tab, name) {
  obj <- list(samples = I(rownames(tab)), sequences = I(colnames(tab)), counts = unname(tab))
  write(toJSON(obj, pretty = TRUE), file.path(out_dir, paste0("expected_", name, ".json")))
}

write_flags <- function(seqs, name) {
  write(toJSON(list(flagged = I(seqs)), pretty = TRUE),
        file.path(out_dir, paste0("expected_", name, ".json")))
}

uniq <- function(f) names(derepFastq(system.file("extdata", f, package = "dada2"))$uniques)
u1 <- uniq("sam1F.fastq.gz")
u2 <- uniq("sam2F.fastq.gz")

counts <- function(rows, seqs, lo, hi) {
  matrix(sample(lo:hi, length(rows) * length(seqs), replace = TRUE),
         nrow = length(rows), dimnames = list(rows, seqs))
}

# ---- mergeSequenceTables -----------------------------------------------------
set.seed(311)
t1 <- counts(c("A1", "A2"), u1[1:25], 0, 50)
# t2 shares sequences with t1, carries two of t1's in reverse complement, and
# one sequence in both orientations (re-orienting it sums within t2).
t2 <- counts(c("B1", "B2", "B3"),
             c(u2[1:20], rc(u1[3]), rc(u1[5]), u2[30], rc(u2[30])), 0, 50)
# Repeats sample A1 for repeats = "sum".
t3 <- counts(c("A1", "C1"), u2[1:10], 0, 50)
write_input(t1, "merge_t1")
write_input(t2, "merge_t2")
write_input(t3, "merge_t3")

q <- function(x) suppressMessages(x)
write_expected(q(mergeSequenceTables(t1, t2)), "merge_abundance")
write_expected(q(mergeSequenceTables(t1, t2, orderBy = "nsamples")), "merge_nsamples")
write_expected(q(mergeSequenceTables(t1, t2, orderBy = NULL)), "merge_none")
write_expected(q(mergeSequenceTables(t1, t2, tryRC = TRUE)), "merge_tryrc")
write_expected(q(mergeSequenceTables(t1, t3, repeats = "sum")), "merge_sum")

# ---- collapseNoMismatch ------------------------------------------------------
set.seed(310)
base <- u1[1:30]
mut <- function(s, pos) {
  b <- substr(s, pos, pos)
  substr(s, pos, pos) <- if (b == "A") "C" else "A"
  s
}
variants <- c(
  substr(base[1], 11, 250),                        # left truncation
  substr(base[2], 1, 230),                         # right truncation
  paste0(substr(base[3], 8, 250), "ACGTAC"),       # two-sided overhang
  base[4],                                         # exact duplicate column
  substr(base[1], 1, 71),                          # 179 nt lost, as on PacBio 95
  mut(substr(base[5], 5, 250), 100),               # truncation plus a mismatch
  paste0("GATTACAGATTACA", substr(base[6], 1, 200)) # left extension, right truncation
)
ct <- cbind(counts(c("S1", "S2", "S3"), base, 20, 200),
            counts(c("S1", "S2", "S3"), variants, 0, 15))
write_input(ct, "collapse_in")

write_expected(collapseNoMismatch(ct), "collapse_default")
write_expected(collapseNoMismatch(ct, identicalOnly = TRUE), "collapse_identical")
write_expected(collapseNoMismatch(ct, minOverlap = 250), "collapse_minoverlap250")

# ---- isShiftDenovo -----------------------------------------------------------
dd <- colSums(collapseNoMismatch(ct, identicalOnly = TRUE))
unqs <- setNames(as.integer(dd), names(dd))
flags <- isShiftDenovo(unqs)
write_flags(names(flags)[flags], "shift_exclude_subseqs")
# isShiftDenovo does not pass flagSubseqs on to isShift, so the TRUE case is
# computed from isShiftedPair directly.
subseq_flags <- vapply(seq_along(unqs), function(i) {
  pars <- names(unqs)[unqs > unqs[[i]]]
  any(vapply(pars, function(p) dada2:::isShiftedPair(names(unqs)[[i]], p, 20, TRUE), TRUE))
}, TRUE)
write_flags(names(unqs)[subseq_flags], "shift_include_subseqs")

cat("dada2", as.character(packageVersion("dada2")), "->", out_dir, "\n")
