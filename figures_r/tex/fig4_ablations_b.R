# Figure 4, second version: the paper's "6 to 15%" against our three full-list drops, under its two readings.
# Draws stored values only; computes no result.
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository

effects <- read.csv("../../results/figure_values/effects.csv", colClasses = c(pp = "character", share_of_baseline_pct = "character"))
constants <- read.csv("../../results/figure_values/constants.csv")
constant <- function(name) constants$value[constants$name == name]

freedoms <- c(e3_noperm_full = "permutation off", e3_nosign_full = "sign flip off", e3_norefl_full = "reflection off")
panels <- c("Read as percentage points", "Read as a share of the baseline")
d <- effects[match(names(freedoms), effects$id), ]
one <- function(panel, value, low, high, unit) data.frame(
  panel = factor(panel, levels = panels), freedom = factor(freedoms, levels = rev(freedoms)),
  value = as.numeric(value), low = low, high = high, words = paste0(sub("^-", "\u2212", value), unit))
d <- rbind(one(panels[1], d$pp, d$ci_low_pp, d$ci_high_pp, " pp"), one(panels[2], d$share_of_baseline_pct, NA, NA, "%"))
with_interval <- d[!is.na(d$low), ]

band <- data.frame(low = -constant("paper_range_high"), high = -constant("paper_range_low"))
band_words <- data.frame(panel = factor(panels, levels = panels), x = band$low + 0.3, freedom = "reflection off",
                         words = paste0("the paper's\n\u201c", constant("paper_range_low"), " to ", constant("paper_range_high"), "%\u201d"))
bar <- function(...) geom_errorbar(..., orientation = "y", show.legend = FALSE)

p <- ggplot(d, aes(value, freedom)) +
  geom_rect(aes(xmin = low, xmax = high, ymin = -Inf, ymax = Inf), band, inherit.aes = FALSE, fill = "grey91") +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = line_pt(0.8)) +
  bar(aes(xmin = low, xmax = high), with_interval, width = 0, linewidth = line_pt(1.6), colour = paper_ink) +
  bar(aes(xmin = value, xmax = value), width = 0.4, linewidth = line_pt(2.7), colour = paper_ink) +
  geom_text(aes(5, label = words), size = text_pt(9), hjust = 1, fontface = "bold", colour = paper_ink) +
  geom_text(aes(x, freedom, label = words), band_words, inherit.aes = FALSE, size = text_pt(8), hjust = 0, lineheight = 0.95, colour = "grey25") +
  facet_wrap(~panel, nrow = 1, axes = "all_x") +
  scale_x_continuous(breaks = seq(-15, 0, 5), labels = scales::label_number(style_negative = "minus"), expand = expansion(add = c(0.3, 0.1))) +
  labs(x = "change in successes (left: points of all test proteins; right: % of the baseline's successes)", y = NULL) +
  theme_paper(grid = "x") +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(), strip.text.x = element_text(size = 10),
        axis.title.x = element_text(size = 9), panel.spacing.x = unit(18, "pt"))

save_fig(p, "fig4_ablations_b", 6.27, 2.1)
