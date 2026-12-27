# Success rate by similarity to the training set, each way of scoring in its own panel, the same physics in both.
# Draws only; every number comes from tm_groups.csv.
source("slide.R")

values <- slide_values("tm_groups.csv")
groups <- c("below 0.5" = "below\n0.5", "0.5 to 0.7" = "0.5 to\n0.7", "0.7 to 0.9" = "0.7 to\n0.9", "0.9 and above" = "0.9\nand up")
things <- c(base_full = "SeaMoon", phys_single3_rot = "Physics", base_seqp = "SeaMoon,\nno relatives",
            gated_full = "Restricted\nmodel", phys_single3 = "Physics")
d <- values[values$arm %in% names(things) & values$tm_group %in% names(groups), ]
d$thing <- factor(things[d$arm], levels = unique(things))
panels <- c("after a fitted rotation" = "Both with the fitted rotation", "in the structure's frame" = "Both without a rotation")
d$panel <- factor(panels[d$scored], levels = panels)
beside <- c(base_full = -0.15, phys_single3_rot = 0, base_seqp = 0.15, gated_full = -0.07, phys_single3 = 0.07)
d$at <- match(d$tm_group, names(groups)) + beside[d$arm]
ends <- d[d$tm_group == "0.9 and above", ]
ends$x <- 4.42

roles <- c("SeaMoon" = "ours", "Physics" = "other", "SeaMoon,\nno relatives" = "ours", "Restricted\nmodel" = "third")

p <- ggplot(d, aes(at, rate_pct, colour = thing)) +
  geom_linerange(aes(ymin = ci_low_pct, ymax = ci_high_pct), linewidth = line_pt(1.3), alpha = 0.55) +
  geom_line(aes(linetype = thing)) +
  geom_point(aes(shape = thing), fill = "white", size = 2.3, stroke = 0.9) +
  name_on(ends, aes(x, rate_pct, label = thing), hjust = 0, lineheight = 0.9) +
  facet_wrap(~panel, nrow = 1, axes = "all_y") +
  scale_colour_paper(roles) +
  scale_shape_manual(values = c("SeaMoon" = 16, "Physics" = 17, "SeaMoon,\nno relatives" = 21, "Restricted\nmodel" = 15), guide = "none") +
  scale_linetype_manual(values = c("SeaMoon" = "solid", "Physics" = "solid", "SeaMoon,\nno relatives" = "22", "Restricted\nmodel" = "solid"), guide = "none") +
  scale_x_continuous(breaks = seq_along(groups), labels = groups, limits = c(0.65, 4.28), expand = c(0, 0), oob = scales::oob_keep) +
  scale_y_continuous(breaks = seq(0, 80, 20), limits = c(0, 80), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Similarity to the closest training protein (TM-score)", y = "Success rate (%)") +
  theme_paper(slide_base, grid = "y") +
  theme(plot.margin = margin(4, 72, 4, 4), panel.spacing.x = unit(86, "pt"), axis.text.x = element_text(lineheight = 0.9))

save_slide(p, "s09_two_scorings", "wide")
