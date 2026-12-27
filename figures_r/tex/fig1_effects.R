# Figure 1: the 14 effects of the four experiments on one axis. Draws stored values only; computes no result.
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository

effects <- read.csv("../../results/figure_values/effects.csv", colClasses = c(pp = "character"))
effects$words <- sub("^-", "\u2212", ifelse(startsWith(effects$pp, "-"), effects$pp, paste0("+", effects$pp)))
effects$pp <- as.numeric(effects$pp)

# The rows: id, block, short name, the model the row speaks of, and the mark of its seeds (open: trained on a pruned list).
blocks <- c("1  Training relatives pruned, against a random cut of equal size",
            "2  Random input in place of the embedding",
            "3  One freedom of the loss turned off",
            "4  Our restricted model (output: a mix of soft modes)")
rows <- read.table(sep = "|", strip.white = TRUE, col.names = c("id", "block", "name", "model", "mark"), text = "
e1_seq         | 1 | matched by sequence              | SeaMoon    | pruned
e1_str         | 1 | matched by structure             | SeaMoon    | pruned
e2_drop        | 2 | SeaMoon on random input          | SeaMoon    | full
e3_noperm_full | 3 | permutation off, full list       | SeaMoon    | full
e3_noperm_seqp | 3 | permutation off, pruned list     | SeaMoon    | pruned
e3_nosign_full | 3 | sign flip off, full list         | SeaMoon    | full
e3_nosign_seqp | 3 | sign flip off, pruned list       | SeaMoon    | pruned
e3_norefl_full | 3 | reflection off, full list        | SeaMoon    | full
e3_norefl_seqp | 3 | reflection off, pruned list      | SeaMoon    | pruned
e4_restriction | 4 | against itself, unrestricted     | restricted | restricted
e4_gate        | 4 | against itself, without its gate | restricted | restricted
e4_embedding   | 4 | against itself, on random input  | restricted | restricted
e4_pass        | 4 | against the best single soft mode | restricted | restricted
e4_dependence  | 4 | less lost to pruning than SeaMoon | restricted | restricted")
d <- merge(rows, effects, by = "id", sort = FALSE)
stopifnot(nrow(d) == 14, !anyNA(d$pp))
d$block <- factor(blocks[d$block], levels = blocks)
d$name <- factor(d$name, levels = rev(rows$name))

seeds <- do.call(rbind, lapply(c("seed8_pp", "seed9_pp", "seed10_pp"), function(s)
  data.frame(d[c("block", "name", "model", "mark")], seed = s, pp = d[[s]])))

# Where each number stands: beyond the marks on the side away from zero; for the two long effects on the side of zero.
low <- pmin(d$ci_low_pp, d$seed8_pp, d$seed9_pp, d$seed10_pp)
high <- pmax(d$ci_high_pp, d$seed8_pp, d$seed9_pp, d$seed10_pp)
right <- (d$pp > 0) != (d$id %in% c("e2_drop", "e4_restriction"))
d$at <- ifelse(right, high + 0.9, low - 0.9)
d$hj <- ifelse(right, 0, 1)

key_interval <- function(data, params, size) grid::segmentsGrob(
  x0 = c(0.05, 0.5), x1 = c(0.95, 0.5), y0 = c(0.5, 0.2), y1 = c(0.5, 0.8),
  gp = grid::gpar(col = paper_ink, lwd = c(1.6, 2.7)))

marks_name <- c(full = "SeaMoon", pruned = "SeaMoon, pruned list", restricted = "restricted model")
marks_colour <- c(full = paper_colours[["ours"]], pruned = paper_colours[["ours"]], restricted = paper_colours[["third"]])

# Seeds 8, 9 and 10 stand in three lanes under the interval, from top to bottom, so that equal values can be counted.
lanes <- c(seed8_pp = -0.12, seed9_pp = -0.26, seed10_pp = -0.40)
seed_marks <- lapply(names(lanes), function(s) list(
  geom_point(aes(colour = mark, shape = mark), seeds[seeds$seed == s, ], size = 1.15, stroke = 0.6, position = position_nudge(y = lanes[[s]]))))

p <- ggplot(d, aes(pp, name)) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = line_pt(0.8)) +
  seed_marks +
  mean_on(d, aes(pp, name, xmin = ci_low_pp, xmax = ci_high_pp), width = 0.3, interval = TRUE,
          position = position_nudge(y = 0.2)) +
  geom_segment(aes(xend = pp, yend = name, linetype = paste0("mean of ", length(lanes), ", 95% interval")), linewidth = 0, alpha = 0, key_glyph = key_interval) +
  geom_text(aes(at, label = words, hjust = hj), position = position_nudge(y = 0.2), size = text_pt(8.5), fontface = "bold", colour = paper_ink) +
  facet_wrap(~block, ncol = 1, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = marks_colour, labels = marks_name, breaks = names(marks_name), name = "One seed") +
  scale_shape_manual(values = c(full = 16, pruned = 21, restricted = 15), labels = marks_name, breaks = names(marks_name),
                     name = "One seed") +
  scale_linetype_manual(values = "solid", name = NULL) +
  scale_x_continuous(breaks = seq(-30, 30, 10), limits = c(-30, 28), labels = scales::label_number(style_negative = "minus"),
                     expand = expansion(add = 0.5)) +
  labs(x = "change in success rate (percentage points)", y = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 2)), shape = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
  theme_paper(grid = "x") +
  theme(panel.spacing.y = unit(5, "pt"), axis.ticks.y = element_blank(), axis.line.y = element_blank(),
        strip.text.x = element_text(size = 9.5, margin = margin(2, 0, 2, 0)), legend.position = "top", legend.location = "plot",
        legend.title = element_text(size = 9), legend.text = element_text(size = 9), legend.key.spacing.x = unit(8, "pt"),
        legend.key.width = unit(14, "pt"), legend.spacing.x = unit(12, "pt"))

save_fig(p, "fig1_effects", 6.27, 6.4)
