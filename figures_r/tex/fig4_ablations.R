# Figure 4: each loss freedom turned off, on the full and on the pruned training list, and the stored difference between
# the two lists. Draws stored values only; computes no result.
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository

effects <- read.csv("../../results/figure_values/effects.csv", colClasses = c(pp = "character"))
constants <- read.csv("../../results/figure_values/constants.csv")
constant <- function(name) constants$value[constants$name == name]
effects$words <- sub("^-", "\u2212", ifelse(startsWith(effects$pp, "-"), effects$pp, paste0("+", effects$pp)))
effects$pp <- as.numeric(effects$pp)

freedoms <- c(noperm = "Permutation", nosign = "Sign flip", norefl = "Reflection")
panels <- c("Effect of turning it off", "Pruned minus full")
marks <- c(full = "full list", seqp = "pruned list", inter = "pruned minus full")
d <- effects[grepl("^e3_", effects$id), ]
part <- strsplit(sub("^e3_", "", d$id), "_")
d$mark <- vapply(part, function(w) intersect(w, names(marks)), "")
d$freedom <- factor(freedoms[vapply(part, function(w) intersect(w, names(freedoms)), "")], levels = freedoms)
d$panel <- factor(ifelse(d$mark == "inter", panels[2], panels[1]), levels = panels)
d$row <- c(full = 2, seqp = 1, inter = 1.5)[d$mark]          # the difference stands between the two rows it is taken from
stopifnot(nrow(d) == 9)

seeds <- do.call(rbind, lapply(c("seed8_pp", "seed9_pp", "seed10_pp"), function(s)
  data.frame(d[c("panel", "freedom", "mark", "row")], seed = s, pp = d[[s]])))
d$at <- ifelse(d$mark == "inter", 8, 3)            # the numbers stand in one column at the right of each panel, clear of every mark

first <- factor(panels[1], levels = panels)
band <- data.frame(panel = first, low = -constant("paper_range_high"), high = -constant("paper_range_low"))
band_words <- data.frame(panel = first, freedom = factor(freedoms[["noperm"]], levels = freedoms), x = band$low + 0.3, y = 1.5,
                         words = paste0("the paper's\n\u201c", constant("paper_range_low"), " to ", constant("paper_range_high"),
                                        "%\u201d, if read\nas points"))

key_interval <- function(data, params, size) grid::segmentsGrob(
  x0 = c(0.05, 0.5), x1 = c(0.95, 0.5), y0 = c(0.5, 0.2), y1 = c(0.5, 0.8),
  gp = grid::gpar(col = paper_ink, lwd = c(1.6, 2.7)))
bar <- function(...) geom_errorbar(..., orientation = "y", show.legend = FALSE)

# Seeds 8, 9 and 10 stand in three lanes under the interval, from top to bottom, so that equal values can be counted.
lanes <- c(seed8_pp = -0.14, seed9_pp = -0.27, seed10_pp = -0.40)
seed_marks <- lapply(names(lanes), function(s) list(
  geom_point(aes(colour = mark, shape = mark), seeds[seeds$seed == s, ], size = 1.5, stroke = 0.65, position = position_nudge(y = lanes[[s]]))))

p <- ggplot(d, aes(pp, row)) +
  geom_rect(aes(xmin = low, xmax = high, ymin = -Inf, ymax = Inf), band, inherit.aes = FALSE, fill = "grey91") +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = line_pt(0.8)) +
  seed_marks +
  bar(aes(xmin = ci_low_pp, xmax = ci_high_pp), position = position_nudge(y = 0.12), width = 0, linewidth = line_pt(1.6), colour = paper_ink) +
  bar(aes(xmin = pp, xmax = pp), position = position_nudge(y = 0.12), width = 0.27, linewidth = line_pt(2.7), colour = paper_ink) +
  geom_segment(aes(xend = pp, yend = row, linetype = paste0("mean of ", length(lanes), ", 95% interval")), linewidth = 0, alpha = 0, key_glyph = key_interval) +
  geom_text(aes(at, label = words), position = position_nudge(y = 0.12), size = text_pt(9), hjust = 1, fontface = "bold", colour = paper_ink) +
  geom_text(aes(x, y, label = words), band_words, inherit.aes = FALSE, size = text_pt(8), hjust = 0, lineheight = 0.95, colour = "grey25") +
  facet_grid(freedom ~ panel, scales = "free_x", space = "free_x", switch = "y") +
  scale_colour_manual(values = c(full = paper_colours[["ours"]], seqp = paper_colours[["ours"]], inter = paper_colours[["ours"]]),
                      breaks = names(marks), labels = marks, name = "One seed") +
  scale_shape_manual(values = c(full = 16, seqp = 21, inter = 4), breaks = names(marks), labels = marks, name = "One seed") +
  scale_linetype_manual(values = "solid", name = NULL) +
  scale_x_continuous(breaks = seq(-15, 5, 5), labels = scales::label_number(style_negative = "minus", style_positive = "none"),
                     expand = expansion(add = c(0.3, 0.1))) +
  scale_y_continuous(breaks = c(2, 1), labels = c("full list", "pruned list"), limits = c(0.5, 2.4), expand = c(0, 0)) +
  labs(x = "change in success rate (percentage points)", y = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 2)), shape = guide_legend(order = 1),
         linetype = guide_legend(order = 2)) +
  theme_paper(grid = "x") +
  theme(panel.spacing.y = unit(9, "pt"), panel.spacing.x = unit(16, "pt"), axis.ticks.y = element_blank(),
        axis.line.y = element_blank(), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 0, size = 10), strip.text.x = element_text(size = 10),
        legend.location = "plot", legend.title = element_text(size = 9), legend.text = element_text(size = 9),
        legend.key.spacing.x = unit(8, "pt"), legend.key.width = unit(14, "pt"), legend.spacing.x = unit(12, "pt"))

save_fig(p, "fig4_ablations", 6.27, 4.0)
