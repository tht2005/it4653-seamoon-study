# Backup: each freedom of the loss turned off, with the full training list and without the relatives. Draws stored values only.
source("slide.R")

minus <- function(x, digits = 2) sub("^-", "\u2212", sprintf(paste0("%.", digits, "f"), x))
freedoms <- c(noperm = "Permutation", nosign = "Sign flip", norefl = "Reflection")
lists <- c(full = "full training list", seqp = "relatives removed")
effects <- slide_values("effects.csv")
pick <- function(prefix, last) do.call(rbind, lapply(names(freedoms), function(f) {
  e <- effects[effects$id == paste0("e3_", prefix, f, last), ]
  stopifnot(nrow(e) == 1)
  cbind(e, freedom = factor(freedoms[[f]], levels = freedoms))
}))
d <- do.call(rbind, lapply(names(lists), function(l) cbind(pick("", paste0("_", l)), list = l)))
d$row <- c(full = 2, seqp = 1)[d$list]
seeds <- do.call(rbind, lapply(c("seed8_pp", "seed9_pp", "seed10_pp"), function(s) data.frame(d[c("freedom", "list", "row")], pp = d[[s]])))
between <- pick("inter_", "")
signed <- function(x) paste0(ifelse(x > 0, "+", ""), minus(x))
between$words <- paste0(signed(between$pp), "\n(", signed(between$ci_low_pp), " to ", signed(between$ci_high_pp), ")")
heads <- data.frame(freedom = factor(freedoms[[1]], levels = freedoms), x = c(1.1, 4.4), words = c("Mean", "Difference"))
key <- data.frame(freedom = heads$freedom[1], words = "dots: 3 training runs; bar: mean, 95% interval (also in brackets)")

bar <- function(...) geom_errorbar(..., orientation = "y", colour = paper_ink, position = position_nudge(y = 0.16))
p <- ggplot(d, aes(pp, row)) +
  geom_vline(xintercept = 0, colour = "grey20", linewidth = line_pt(1.2)) +
  geom_point(aes(colour = list, shape = list), seeds, size = 2.2, stroke = 1, fill = "white", position = position_nudge(y = -0.22)) +
  bar(aes(xmin = ci_low_pp, xmax = ci_high_pp), width = 0, linewidth = line_pt(1.6)) +
  bar(aes(xmin = pp, xmax = pp), width = 0.36, linewidth = line_pt(2.8)) +
  geom_text(aes(1.1, row, label = minus(pp)), size = text_pt(11), fontface = "bold", colour = paper_ink) +
  geom_text(aes(4.4, 1.5, label = words), between, size = text_pt(9.5), colour = paper_ink, lineheight = 0.95) +
  geom_text(aes(x, 2.95, label = words), heads, size = text_pt(10), fontface = "bold", colour = paper_ink) +
  geom_text(aes(-16.4, 2.95, label = words), key, size = text_pt(9), hjust = 0, colour = "grey25") +
  facet_wrap(~freedom, ncol = 1, strip.position = "left") +
  scale_colour_manual(values = c(full = paper_colours[["ours"]], seqp = paper_colours[["ours"]]), guide = "none") +
  scale_shape_manual(values = c(full = 16, seqp = 21), guide = "none") +
  scale_x_continuous(breaks = seq(-8, 0, 2), limits = c(-8, 0), expand = c(0, 0), oob = scales::oob_keep, labels = scales::label_number(style_negative = "minus")) +
  scale_y_continuous(breaks = c(2, 1), labels = lists, limits = c(0.55, 2.5), expand = c(0, 0), oob = scales::oob_keep) +
  coord_cartesian(clip = "off") +
  labs(x = "Change in success rate (percentage points)", y = NULL) +
  theme_paper(slide_base, grid = "x") +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.spacing.y = unit(8, "pt"), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 0, size = 11), axis.title.x = element_text(size = 11), plot.margin = margin(16, 126, 2, 2))

save_slide(p, "b01_loss_both_lists", "wide")
