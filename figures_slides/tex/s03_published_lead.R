# Slide 3: SeaMoon against physics as published, along the similarity groups. Draws stored values only.
source("slide.R")

groups <- c("below 0.5", "0.5 to 0.7", "0.7 to 0.9", "0.9 and above")
things <- c(seamoon_published = "SeaMoon", nma_published = "Physics")
d <- rbind(slide_values("slides_tm_groups.csv"), slide_values("tm_groups.csv"))
d <- d[d$arm %in% names(things) & d$tm_group %in% groups, ]
stopifnot(nrow(d) == 8)
d$thing <- factor(things[d$arm], levels = things)
d$at <- match(d$tm_group, groups) + c(seamoon_published = -0.05, nma_published = 0.05)[d$arm]

lead <- slide_values("slides_published_lead.csv")
lead$words <- sprintf("+%.0f points", lead$lead_pp)
first <- lead[lead$tm_group == groups[1], ]
last <- lead[lead$tm_group == groups[4], ]
all_n <- lead$n_proteins[lead$tm_group == "all"]
first$y <- d$ci_high_pct[d$arm == "seamoon_published" & d$tm_group == groups[1]] + 2.5     # over the interval
# Both arrows in one layer: two gap_on() layers in one panel hide each other. The first arrow is short, so its words stand over it.
arrows <- rbind(transform(first[names(last)], x = 0.74, words = ""), transform(last, x = 4.3))

p <- ggplot(d, aes(at, rate_pct, colour = thing)) +
  geom_linerange(aes(ymin = ci_low_pct, ymax = ci_high_pct), linewidth = line_pt(1.4), alpha = 0.55) +
  geom_line(linewidth = line_pt(2.4)) +
  geom_point(aes(shape = thing), size = 3) +
  gap_on(arrows, aes(x, physics_pct, yend = seamoon_pct, label = words), clear = 1) +
  answer_in(first, aes(0.6, y, label = words), size_pt = 11, hjust = 0, vjust = 0) +
  name_on(d[d$tm_group == groups[4], ], aes(4.42, rate_pct + c(4, -4)[thing], label = thing), hjust = 0, size_pt = 12) +
  annotate("text", x = 0.6, y = 78, label = paste0("As published, ", format(all_n, big.mark = ","), " test proteins"), hjust = 0, vjust = 1,
           size = text_pt(9.5), colour = "grey25") +
  scale_colour_paper(c("SeaMoon" = "ours", "Physics" = "other")) +
  scale_shape_paper(c("SeaMoon" = "ours", "Physics" = "other")) +
  scale_x_continuous(breaks = 1:4, labels = c("below\n0.5", "0.5 to\n0.7", "0.7 to\n0.9", "0.9\nand up"), limits = c(0.5, 4.35),
                     expand = c(0, 0), oob = scales::oob_keep) +
  scale_y_continuous(breaks = seq(0, 80, 20), limits = c(0, 80), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Similarity to the closest\ntraining protein (TM-score)", y = "Success rate (%)") +
  theme_paper(slide_base, grid = "y") +
  theme(plot.margin = margin(6, 74, 2, 5), axis.title = element_text(size = 11))

save_slide(p, "s03_published_lead", "side")
