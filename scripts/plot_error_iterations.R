#!/usr/bin/env Rscript
#
# plot_error_iterations.R — how a `dada2-rs learn-errors` fit moves from one
# self-consistency iteration to the next
#
# Reads the iter_NNN.json files that `learn-errors --diag-dir` writes, each of
# which holds that iteration's fitted rates (err_out). Between late iterations
# the rates move by 0.01-1%, too little to see on a plotErrors()-style log
# axis, so this script plots the changes themselves:
#
#   • Page 1, heatmap — one panel per transition, iterations down, consensus
#     quality across; colour is each fitted rate's percent difference from the
#     last iteration's, clipped at --clip. A fit that oscillates shows as
#     stripes that alternate in sign from row to row.
#   • Page 2, trace — per iteration, the change from the previous iteration:
#     the largest relative change over all rates, and the mean weighted by the
#     bases at each quality score. A fit that has stopped improving shows as a
#     flat floor rather than a falling line.
#
# Quality scores with no observed bases are left out of both: their rates are
# extrapolated, not fitted to anything.
#
# Usage:
#   Rscript plot_error_iterations.R [options] <diag_dir> [output.pdf]
#   Rscript plot_error_iterations.R --help
#
# With a PDF output both plots go into one file, one per page; with any other
# extension they go to <stem>_heatmap.<ext> and <stem>_trace.<ext>.
#
# Dependencies: jsonlite, ggplot2, scales, optparse

suppressPackageStartupMessages({
  library(jsonlite)
  library(ggplot2)
  library(optparse)
})

nts <- c("A", "C", "G", "T")

opt_list <- list(
  make_option("--out", type = "character", default = NULL, metavar = "FILE",
              help = "Output path [default: <diag_dir>_iterations.pdf]"),
  make_option("--width", type = "double", default = 11, metavar = "N",
              help = "Figure width in inches [default %default]"),
  make_option("--height", type = "double", default = 8.5, metavar = "N",
              help = "Figure height in inches [default %default]"),
  make_option("--title", type = "character", default = NULL, metavar = "TEXT",
              help = "Plot title [default: the diag directory name]"),
  make_option("--clip", type = "double", default = 1, metavar = "PCT",
              help = paste("Heatmap colour limit, in percent difference from",
                           "the last iteration [default %default]")),
  make_option("--mark", type = "integer", default = 10, metavar = "N",
              help = paste("Mark iteration N on the trace, e.g. the",
                           "--max-consist a production run used; 0 for none",
                           "[default %default, R's MAX_CONSIST]"))
)

parser <- OptionParser(
  usage = "usage: %prog [options] <diag_dir> [output.pdf]",
  option_list = opt_list,
  description = paste0(
    "\nPlot how a learn-errors fit changes between self-consistency ",
    "iterations,\nfrom the iter_NNN.json files of `learn-errors --diag-dir`.\n")
)
argv <- parse_args(parser, positional_arguments = c(1, 2))
opt  <- argv$options
diag_dir <- argv$args[1]

for (flag in c("width", "height", "clip")) {
  v <- suppressWarnings(as.numeric(opt[[flag]]))
  if (is.na(v) || v <= 0) stop(sprintf("--%s must be a positive number", flag))
  opt[[flag]] <- v
}
if (is.na(opt$mark) || opt$mark < 0) stop("--mark must be 0 or more")

out_path <- if (!is.null(opt$out)) opt$out else if (length(argv$args) == 2) {
  argv$args[2]
} else {
  file.path(getwd(), paste0(basename(normalizePath(diag_dir)), "_iterations.pdf"))
}
title <- if (is.null(opt$title)) basename(normalizePath(diag_dir)) else opt$title

# ---------------------------------------------------------------------------
# Load iterations
# ---------------------------------------------------------------------------
files <- list.files(diag_dir, pattern = "^iter_[0-9]+\\.json$", full.names = TRUE)
if (length(files) < 2) {
  stop(diag_dir, ": needs at least two iter_NNN.json files")
}
its <- lapply(files, function(f) {
  d <- fromJSON(f)
  if (is.null(d$err_out) || is.null(d$trans)) {
    stop(f, ": no err_out/trans; it needs a dada2-rs whose --diag-dir writes ",
         "the matrices")
  }
  nq <- d$nq
  to_mat <- function(x) matrix(unlist(x), nrow = 16, ncol = nq, byrow = FALSE)
  list(iter = d$iter, nq = nq, err_in = to_mat(d$err_in),
       err_out = to_mat(d$err_out), trans = to_mat(d$trans))
})
its <- its[order(vapply(its, `[[`, 0, "iter"))]
n_it <- length(its)
nq   <- its[[1]]$nq
last <- its[[n_it]]

# Bases per (reference nucleotide, Q), from the last iteration's counts: the
# same reads go into every iteration, so the totals barely move.
bases <- t(vapply(1:16, function(r) {
  from <- (r - 1) %/% 4
  colSums(last$trans[from * 4 + 1:4, , drop = FALSE])
}, numeric(nq)))

# The loop stops when a fit exactly repeats an earlier iteration's input
# (R's convergence test); find which one, to report the cycle length.
rep_of <- which(vapply(its, function(x) identical(x$err_in, last$err_out), TRUE))
cycle_note <- if (length(rep_of)) {
  k <- n_it - its[[rep_of[1]]]$iter + 1
  if (k == 1) {
    sprintf("iteration %d repeats its own input: a fixed point", last$iter)
  } else {
    sprintf("iteration %d repeats the input of iteration %d: a cycle of %d",
            last$iter, its[[rep_of[1]]]$iter, k)
  }
} else {
  sprintf("iteration %d repeats no earlier input: stopped at the limit",
          last$iter)
}

# ---------------------------------------------------------------------------
# Long table: one row per iteration x substitution x Q with bases
# ---------------------------------------------------------------------------
subs <- setdiff(1:16, c(1, 6, 11, 16))
rows <- do.call(rbind, lapply(seq_len(n_it), function(k) {
  x <- its[[k]]
  prev <- if (k > 1) its[[k - 1]]$err_out else NULL
  do.call(rbind, lapply(subs, function(r) {
    data.frame(
      iter       = x$iter,
      Quality    = seq(0, nq - 1),
      Transition = paste0(nts[(r - 1) %/% 4 + 1], "→", nts[(r - 1) %% 4 + 1]),
      vs_last    = 100 * (x$err_out[r, ] / last$err_out[r, ] - 1),
      vs_prev    = if (is.null(prev)) NA_real_ else
        100 * (x$err_out[r, ] / prev[r, ] - 1),
      bases      = bases[r, ],
      stringsAsFactors = FALSE
    )
  }))
}))
rows <- rows[rows$bases > 0 & is.finite(rows$vs_last), ]
rows$Transition <- factor(rows$Transition, levels = unique(rows$Transition))

theme_panels <- function(p) {
  p + theme_bw(base_size = 11) +
    theme(
      strip.background = element_rect(fill = "grey92", colour = NA),
      strip.text       = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
}

# ---------------------------------------------------------------------------
# Page 1: heatmap of each rate against the last iteration
# ---------------------------------------------------------------------------
clip <- opt$clip
rows$fill <- pmax(pmin(rows$vs_last, clip), -clip)
lab_clip <- function(b) {
  ifelse(b >= clip, paste0("≥", b), ifelse(b <= -clip, paste0("≤", b), b))
}
p_heat <- ggplot(rows, aes(Quality, iter, fill = fill)) +
  geom_tile() +
  facet_wrap(~Transition, ncol = 4) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                       limits = c(-clip, clip), labels = lab_clip,
                       name = "% vs last\niteration") +
  scale_y_reverse(breaks = function(l) unique(round(pretty(l)))) +
  labs(
    title    = paste(title, "— fitted rates by iteration"),
    subtitle = cycle_note,
    x        = "Consensus quality score",
    y        = "Iteration",
    caption  = paste0("colour: err_out relative to the last iteration, ",
                      "clipped at ±", clip, "%; quality scores with no ",
                      "observed bases are blank")
  )
p_heat <- theme_panels(p_heat) + theme(panel.grid = element_blank())

# ---------------------------------------------------------------------------
# Page 2: change from the previous iteration
# ---------------------------------------------------------------------------
steps <- rows[!is.na(rows$vs_prev), ]
trace <- do.call(rbind, lapply(split(steps, steps$iter), function(d) {
  data.frame(
    iter = d$iter[1],
    stat = c("largest change, any rate", "mean change, weighted by bases"),
    pct  = c(max(abs(d$vs_prev)), weighted.mean(abs(d$vs_prev), d$bases))
  )
}))
# A step with no change at all (the fixed point) cannot sit on a log axis.
floor_pct <- min(trace$pct[trace$pct > 0], 1e-6)
trace$zero <- trace$pct <= 0
trace$pct[trace$zero] <- floor_pct / 10

p_trace <- ggplot(trace, aes(iter, pct, colour = stat)) +
  geom_line() +
  geom_point(aes(shape = zero), size = 2) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), guide = "none") +
  scale_y_log10(labels = scales::label_log()) +
  scale_x_continuous(breaks = function(l) unique(round(pretty(l)))) +
  scale_colour_manual(values = c("#E69F00", "#0072B2"), name = NULL) +
  labs(
    title    = paste(title, "— change per iteration"),
    subtitle = cycle_note,
    x        = "Iteration",
    y        = "|change from previous iteration| (%)",
    caption  = paste0("relative change of err_out over quality scores with ",
                      "observed bases; × = no change (drawn below the axis ",
                      "floor)")
  )
if (opt$mark > 0 && opt$mark <= last$iter) {
  p_trace <- p_trace +
    geom_vline(xintercept = opt$mark, linetype = "dashed", colour = "grey50") +
    annotate("text", x = opt$mark, y = max(trace$pct), hjust = -0.05,
             vjust = 1, size = 3.2, colour = "grey35",
             label = sprintf("iteration %d", opt$mark))
}
p_trace <- theme_panels(p_trace) + theme(legend.position = "bottom")

# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------
if (grepl("\\.pdf$", out_path, ignore.case = TRUE)) {
  # cairo_pdf renders the arrow glyphs the base pdf() device substitutes.
  if (isTRUE(capabilities("cairo"))) {
    grDevices::cairo_pdf(out_path, width = opt$width, height = opt$height,
                         onefile = TRUE)
  } else {
    grDevices::pdf(out_path, width = opt$width, height = opt$height)
  }
  print(p_heat)
  print(p_trace)
  invisible(dev.off())
  message("Plots written to: ", out_path)
} else {
  stem <- sub("\\.[^.]+$", "", out_path)
  ext  <- sub("^.*\\.", "", out_path)
  for (pg in list(list("heatmap", p_heat), list("trace", p_trace))) {
    f <- sprintf("%s_%s.%s", stem, pg[[1]], ext)
    ggsave(f, plot = pg[[2]], width = opt$width, height = opt$height)
    message("Plot written to: ", f)
  }
}
