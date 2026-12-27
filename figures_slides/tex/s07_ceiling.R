# How many test proteins a mix of the k softest modes could reach (step 1), and what was reached (the full figure).
# Writes s07_ceiling_step1 and s07_ceiling on the same axes: the second only adds marks. Draws only; every number comes
# from ceiling.csv, arms.csv and constants.csv.
source("slide.R")

ceiling <- slide_values("ceiling.csv")
arms <- slide_values("arms.csv")
constants <- slide_values("constants.csv")
n_test <- constants$value[constants$name == "n_test"]
count <- function(v) scales::label_comma(accuracy = 1)(v)
at20 <- ceiling[ceiling$k == 20, ]
x_end <- 100

# Words on a white ground, under the curve, so that no grid line runs through them.
words_on_white <- function(x, y, label, pt) annotate("label", x = x, y = y, label = label, hjust = 0, vjust = 0.5, fontface = "bold",
  size = text_pt(pt), colour = paper_ink, lineheight = 0.95, fill = "white", border.colour = NA, label.padding = unit(1.5, "pt"))

base <- ggplot() +
  words_on_white(0.98, 865, "Upper limit:\nthe best mix of the\nk softest modes", 11) +
  words_on_white(23.5, 750, paste0(count(at20$best_mix), " with\n", at20$k, " modes"), 13) +
  geom_hline(yintercept = n_test, colour = "grey45", linewidth = line_pt(0.75)) +
  geom_line(data = ceiling, aes(k, best_mix), colour = paper_ink) +
  geom_point(data = ceiling, aes(k, best_mix), colour = paper_ink) +
  geom_point(data = at20, aes(k, best_mix), colour = paper_ink, size = 3.6) +
  annotate("text", x = 1, y = n_test, label = paste0("all ", count(n_test), " test proteins"), hjust = 0, vjust = -0.5,
           size = text_pt(9.5), colour = "grey25") +
  geom_point(data = at20, aes(k, random_directions), shape = 21, fill = "white", colour = paper_colours[["context"]],
             size = 2.4, stroke = 0.9) +
  annotate("text", x = 17, y = 75, label = paste0(at20$k, " random directions: ", at20$random_directions), hjust = 1, vjust = 0.5,
           size = text_pt(10), colour = paper_text[["context"]], fontface = "bold") +
  scale_x_log10(breaks = ceiling$k, limits = c(0.9, x_end), expand = expansion(mult = c(0, 0.015)), oob = scales::oob_keep) +
  scale_y_continuous(breaks = seq(0, 1000, 250), labels = scales::label_comma(), limits = c(0, 1260), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Number of softest modes in the mix, k", y = "Successful test proteins") +
  theme_paper(slide_base, grid = "y") +
  theme(plot.margin = margin(4, 132, 4, 4), axis.title.y = element_text(hjust = 0.3))

# What was reached, each from the number of modes it uses to the right: 20 for the restricted model, 3 for one mode alone.
reached <- data.frame(arm = c("gated_full", "nma_published", "phys_single3"),
                      thing = c("Restricted model", "Published physics", "Best single mode"),
                      from = c(20, 3, 3), name_at = c(425, 296, 167))
reached$n <- arms$mean[match(reached$arm, arms$arm)]
stopifnot(ceiling$best_single[ceiling$k == 3] == reached$n[reached$arm == "phys_single3"])
reached$name <- paste0(reached$thing, ": ", count(reached$n))
model <- reached[reached$arm == "gated_full", ]
arrow <- data.frame(x = at20$k, y = model$n, yend = at20$best_mix, label = "")

full <- base +
  geom_segment(data = reached, aes(from, n, xend = x_end, yend = n, colour = thing), linewidth = line_pt(1.0)) +
  geom_segment(data = reached, aes(x_end * 1.03, n, xend = x_end * 1.14, yend = name_at, colour = thing), linewidth = line_pt(0.6)) +
  units_on(reached, aes(from, n, colour = thing, shape = thing), size = 2.6) +
  gap_on(arrow, aes(x, y, yend = yend, label = label), clear = 8) +
  name_on(reached, aes(x_end * 1.18, name_at, colour = thing, label = name), hjust = 0) +
  scale_colour_paper(c("Restricted model" = "third", "Published physics" = "other", "Best single mode" = "other")) +
  scale_shape_manual(values = c("Restricted model" = 15, "Published physics" = 17, "Best single mode" = 17), guide = "none")

save_slide(base, "s07_ceiling_step1", "wide")
save_slide(full, "s07_ceiling", "wide")
