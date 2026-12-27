# The same success rates as fig2_tm_groups, in two panels: each holds only what is scored in one way.
# Draws only; every number comes from tm_groups.csv.
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository

values <- read.csv("../../results/figure_values/tm_groups.csv", check.names = FALSE)
groups <- c("below 0.5", "0.5 to 0.7", "0.7 to 0.9", "0.9 and above")
# One physics calculation, scored in the two ways: it has one name in both panels, with its number of modes from the file.
modes <- sub("best of the ", "", values$label[values$arm == "phys_single3"][1])
physics <- paste0("Physics,\n", modes)
things <- c(base_full = "SeaMoon,\nfull list", phys_single3_rot = physics, base_seqp = "SeaMoon,\npruned list",
            rand_full = "Random\ninput", gated_full = "Restricted\nmodel", phys_single3 = physics)

d <- values[values$arm %in% names(things) & values$tm_group %in% groups, ]
d$thing <- factor(things[d$arm], levels = unique(things))
panels <- c("in the structure's frame" = "Scored in the structure's frame,\nno rotation fitted",
            "after a fitted rotation" = "Scored after a rotation is\nfitted to the true motion")
d$panel <- factor(panels[d$scored], levels = panels)
beside <- c(base_full = -0.18, phys_single3_rot = -0.06, base_seqp = 0.06, rand_full = 0.18, gated_full = -0.08, phys_single3 = 0.08)
d$at <- match(d$tm_group, groups) + beside[d$arm]

sizes <- d[d$arm == "base_full", ]
axis_names <- paste0(sub(" and ", " and\n", sub(" to ", " to\n", sub("below ", "below\n", sizes$tm_group))), "\n(",
                     sizes$n_proteins, ")")[match(groups, sizes$tm_group)]

ends <- d[d$tm_group == "0.9 and above", ]
ends$x <- 4.4

roles <- setNames(c("ours", "other", "ours", "context", "third"), unique(things))
shapes <- setNames(c(16, 17, 21, 18, 15), unique(things))
lines <- setNames(c("solid", "solid", "22", "solid", "solid"), unique(things))

p <- ggplot(d, aes(at, rate_pct, colour = thing)) +
  geom_linerange(aes(ymin = ci_low_pct, ymax = ci_high_pct), linewidth = line_pt(1.3), alpha = 0.65) +
  geom_line(aes(linetype = thing)) +
  geom_point(aes(shape = thing), fill = "white", size = 2.4, stroke = 0.9) +
  name_on(ends, aes(x, rate_pct, label = thing), hjust = 0, lineheight = 0.9) +
  facet_wrap(~panel, nrow = 1, axes = "all_y") +
  scale_colour_paper(roles) +
  scale_shape_manual(values = shapes, guide = "none") +
  scale_linetype_manual(values = lines, guide = "none") +
  scale_x_continuous(breaks = seq_along(groups), labels = axis_names, limits = c(0.65, 4.36), expand = c(0, 0), oob = scales::oob_keep) +
  scale_y_continuous(breaks = seq(0, 80, 20), limits = c(0, 80), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "TM-score to the closest training structure (number of test proteins)", y = "Successful test proteins (% of group)") +
  theme_paper(11, grid = "y") +
  theme(plot.margin = margin(4, 90, 4, 4), panel.spacing.x = unit(88, "pt"))

save_fig(p, "fig2_tm_groups_b", 6.27, 4.1)
