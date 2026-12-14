#!/usr/bin/env Rscript
# plot_positional_subs.R — plot positional_subs.py output (#440).
#
# Top: share of each group's counted substitutions at each read position.
# Middle: substitutions per aligned base at each position (log scale).
# Bottom: each group's substitutions by member quality score.
#
# Usage: Rscript plot_positional_subs.R subs.tsv out.pdf [title]
suppressPackageStartupMessages({
  library(ggplot2)
})
args <- commandArgs(trailingOnly = TRUE)
d <- read.delim(args[1])
title <- if (length(args) >= 3) args[3] else ""
d$group <- factor(d$group, levels = c("attributed", "boundary", "unrelated"))

pos <- aggregate(cbind(subs, bases) ~ group + pos, d, sum)
pos$share <- ave(pos$subs, pos$group, FUN = function(x) x / sum(x))
pos$rate <- pos$subs / pos$bases
qd <- aggregate(subs ~ group + q, d, sum)
qd$share <- ave(qd$subs, qd$group, FUN = function(x) x / sum(x))
tot <- aggregate(subs ~ group, d, sum)
lab <- setNames(sprintf("%s (%.0f%% of counted subs)", tot$group, 100 * tot$subs / sum(tot$subs)),
                tot$group)

th <- theme_bw(base_size = 10) + theme(legend.position = "bottom")
p1 <- ggplot(pos, aes(pos + 1, share, colour = group)) + geom_line() +
  labs(x = "read position", y = "share of group's substitutions", colour = NULL,
       title = title) + scale_colour_discrete(labels = lab) + th
p2 <- ggplot(pos[pos$rate > 0, ], aes(pos + 1, rate, colour = group)) + geom_line() +
  scale_y_log10() + labs(x = "read position", y = "substitutions per aligned base", colour = NULL) +
  scale_colour_discrete(labels = lab) + th
p3 <- ggplot(qd, aes(q, share, fill = group)) + geom_col(position = "dodge") +
  labs(x = "member quality score (rounded mean)", y = "share of group's substitutions", fill = NULL) +
  scale_fill_discrete(labels = lab) + th

pdf(args[2], width = 8, height = 10)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 1)))
for (i in 1:3) print(list(p1, p2, p3)[[i]], vp = grid::viewport(layout.pos.row = i, layout.pos.col = 1))
invisible(dev.off())
