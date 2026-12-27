# Slide 5: SeaMoon with the full list, with a random cut and without the relatives, along the similarity groups. Draws stored values only.
source("slide.R")

groups <- c("below 0.5", "0.5 to 0.7", "0.7 to 0.9", "0.9 and above")
things <- c(base_seqr = "Random cut", base_full = "Full list", base_seqp = "Relatives\nremoved")      # background is drawn first
d <- rbind(slide_values("tm_groups.csv"), slide_values("slides_tm_groups.csv"))
d <- d[d$arm %in% names(things) & d$tm_group %in% groups, ]
stopifnot(nrow(d) == 12)
d$thing <- factor(things[d$arm], levels = things)
d$at <- match(d$tm_group, groups) + c(base_full = -0.1, base_seqr = 0, base_seqp = 0.1)[d$arm]
d <- d[order(d$thing, d$at), ]
ends <- d[d$tm_group == groups[4], ]
ends$y <- ends$rate_pct + c(base_full = 5, base_seqr = -4, base_seqp = 0)[ends$arm]                    # two names stand apart from their near-equal ends

colours <- setNames(paper_colours[c("context", "ours", "ours")], things)
p <- ggplot(d, aes(at, rate_pct, colour = thing)) +
  geom_linerange(aes(ymin = ci_low_pct, ymax = ci_high_pct), linewidth = line_pt(1.4), alpha = 0.55) +
  geom_line(aes(linetype = thing), linewidth = line_pt(2.4)) +
  geom_point(aes(shape = thing), size = 2.8, stroke = 1.1, fill = "white") +
  name_on(ends, aes(4.3, y, label = thing), hjust = 0, size_pt = 11, lineheight = 0.9) +
  annotate("text", x = 0.65, y = 78, label = "SeaMoon, by training list", hjust = 0, vjust = 1, size = text_pt(9.5), colour = "grey25") +
  scale_colour_manual(values = colours, guide = "none") +
  scale_shape_manual(values = setNames(c(18, 16, 21), things), guide = "none") +
  scale_linetype_manual(values = setNames(c("solid", "solid", "22"), things), guide = "none") +
  scale_x_continuous(breaks = 1:4, labels = c("below\n0.5", "0.5 to\n0.7", "0.7 to\n0.9", "0.9\nand up"), limits = c(0.6, 4.25),
                     expand = c(0, 0), oob = scales::oob_keep) +
  scale_y_continuous(breaks = seq(0, 80, 20), limits = c(0, 80), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Similarity to the closest\ntraining protein (TM-score)", y = "Success rate (%)") +
  theme_paper(slide_base, grid = "y") +
  theme(plot.margin = margin(6, 70, 2, 5), axis.title = element_text(size = 11))

save_slide(p, "s05_pruning_by_similarity", "side")
