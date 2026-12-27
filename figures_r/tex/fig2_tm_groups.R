# Success rate along the four groups of similarity to the training set. Draws only; every number comes from tm_groups.csv.
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository

values <- read.csv("../../results/figure_values/tm_groups.csv", check.names = FALSE)
groups <- c("below 0.5", "0.5 to 0.7", "0.7 to 0.9", "0.9 and above")
things <- c(base_full = "SeaMoon, full list", base_seqp = "SeaMoon, pruned list", gated_full = "Restricted model",
            nma_published = "Published physics", rand_full = "Random input")

d <- values[values$arm %in% names(things) & values$tm_group %in% groups, ]
d$thing <- factor(things[d$arm], levels = things)
# The marks of one group stand side by side, so that near-ties and their intervals can all be seen.
beside <- c(base_full = -0.22, base_seqp = -0.11, gated_full = 0, nma_published = 0.11, rand_full = 0.22)
d$at <- match(d$tm_group, groups) + beside[d$arm]

sizes <- d[d$arm == "base_full", ]
axis_names <- paste0(sizes$tm_group, "\n(", sizes$n_proteins, " proteins)")[match(groups, sizes$tm_group)]

ends <- d[d$tm_group == "0.9 and above", ]
# Names stand to the right of the panel. Three of them move a little up or down, so that each keeps its two lines apart.
ends$x <- 4.42
ends$name_at <- ends$rate_pct + c(base_full = 0, gated_full = 1.2, nma_published = 0.6, base_seqp = -2.2, rand_full = 0)[ends$arm]
ends$terms <- paste("scored", ends$scored)

roles <- setNames(c("ours", "ours", "third", "other", "context"), things)
shapes <- setNames(c(16, 21, 15, 17, 18), things)
lines <- setNames(c("solid", "22", "solid", "solid", "solid"), things)

p <- ggplot(d, aes(at, rate_pct, colour = thing)) +
  geom_linerange(aes(ymin = ci_low_pct, ymax = ci_high_pct), linewidth = line_pt(1.3), alpha = 0.65) +
  geom_line(aes(linetype = thing)) +
  geom_point(aes(shape = thing), fill = "white", size = 2.4, stroke = 0.9) +
  name_on(ends, aes(x, name_at, label = thing), hjust = 0, vjust = -0.05) +
  geom_text(data = ends, aes(x, name_at, label = terms), hjust = 0, vjust = 1.25, size = text_pt(8), colour = paper_ink) +
  scale_colour_paper(roles) +
  scale_shape_manual(values = shapes, guide = "none") +
  scale_linetype_manual(values = lines, guide = "none") +
  scale_x_continuous(breaks = seq_along(groups), labels = axis_names, limits = c(0.65, 4.36), expand = c(0, 0), oob = scales::oob_keep) +
  scale_y_continuous(breaks = seq(0, 80, 20), limits = c(0, 80), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "TM-score of the test protein to its closest training structure", y = "Successful test proteins (% of group)") +
  theme_paper(11, grid = "y") +
  theme(plot.margin = margin(4, 124, 4, 4))

save_fig(p, "fig2_tm_groups", 6.27, 4.1)
