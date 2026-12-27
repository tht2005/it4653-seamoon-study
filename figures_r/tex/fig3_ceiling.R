# How many test proteins a mix of the k softest modes could reach, and what was reached. Draws only; every number comes
# from ceiling.csv, arms.csv and constants.csv.
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository

ceiling <- read.csv("../../results/figure_values/ceiling.csv")
arms <- read.csv("../../results/figure_values/arms.csv")
constants <- read.csv("../../results/figure_values/constants.csv")
n_test <- constants$value[constants$name == "n_test"]
count <- function(v) scales::label_comma(accuracy = 1)(v)

# What was reached, each from the number of modes it uses (3 for one mode alone, 20 for the restricted model) to the right.
reached <- data.frame(arm = c("gated_full", "nma_published", "phys_single3"),
                      thing = c("Restricted model", "Published physics", "Best single mode"),
                      from = c(20, 3, 3), name_at = c(370, 303, 208))
reached$n <- arms$mean[match(reached$arm, arms$arm)]
reached$name <- paste0(reached$thing, ": ", count(reached$n))
single <- reached$arm == "phys_single3"
reached$from[single] <- ceiling$k[ceiling$best_single == reached$n[single]]     # the k of that row of the ceiling table
reached$name[single] <- paste0("Best single mode of\nthe ", reached$from[single], " softest: ", count(reached$n[single]))
reached$line_to <- c(370, 303, 238)          # where the thin line to each name ends
reached$end <- 100
at20 <- ceiling[ceiling$k == 20, ]
model <- reached[reached$arm == "gated_full", ]
gap <- data.frame(x = at20$k, y = model$n, yend = at20$best_mix,
                  label = paste0(count(at20$best_mix), " possible\nwith the same\n", at20$k, " modes"))

p <- ggplot() +
  geom_hline(yintercept = n_test, colour = "grey45", linewidth = line_pt(0.75)) +
  geom_segment(data = reached, aes(from, n, xend = end, yend = n, colour = thing), linewidth = line_pt(1.4)) +
  geom_segment(data = reached, aes(end * 1.03, n, xend = end * 1.13, yend = line_to, colour = thing), linewidth = line_pt(0.6)) +
  geom_line(data = ceiling, aes(k, best_mix), colour = paper_ink) +
  geom_point(data = ceiling, aes(k, best_mix), colour = paper_ink) +
  units_on(reached, aes(from, n, colour = thing, shape = thing), size = 2.4) +
  gap_on(gap, aes(x, y, yend = yend, label = label), clear = 7) +
  name_on(reached, aes(end * 1.16, name_at, colour = thing, label = name), hjust = 0, lineheight = 0.95) +
  annotate("text", x = 1, y = 900, label = "Ceiling: the best mix of the\nk softest modes, fitted to\nthe true motion", hjust = 0, vjust = 0.5,
           fontface = "bold", size = text_pt(10), colour = paper_ink, lineheight = 0.95) +
  annotate("text", x = 1, y = n_test, label = paste0("all ", count(n_test), " test proteins"), hjust = 0, vjust = -0.5, size = text_pt(9), colour = "grey25") +
  scale_colour_paper(c("Restricted model" = "third", "Published physics" = "other", "Best single mode" = "other")) +
  scale_shape_manual(values = c("Restricted model" = 15, "Published physics" = 17, "Best single mode" = 17), guide = "none") +
  scale_x_log10(breaks = ceiling$k, limits = c(0.9, 100), expand = expansion(mult = c(0, 0.015)), oob = scales::oob_keep) +
  scale_y_continuous(breaks = seq(0, 1000, 250), labels = scales::label_comma(), limits = c(0, 1200), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Number of softest modes in the mix, k", y = "Successful test proteins") +
  theme_paper(11, grid = "y") +
  theme(plot.margin = margin(4, 140, 4, 4))

save_fig(p, "fig3_ceiling", 6.27, 3.9)
