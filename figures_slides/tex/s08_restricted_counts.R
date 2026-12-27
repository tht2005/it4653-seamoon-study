# The restricted model against physics and against itself with one part taken away. All five counts are scored in the
# structure's own frame. Draws only; every number comes from slides_counts.csv and effects.csv.
source("slide.R")

counts <- slide_values("slides_counts.csv")
effects <- slide_values("effects.csv")
names_of <- c(gated_full = "Restricted model", phys_single3 = "Physics: best\nsingle soft mode",
              gated_rand_full = "Restricted model\non random input", plain_full = "Restricted model\nwithout its gate",
              free_full = "Same network,\nnot restricted")
d <- counts[match(names(names_of), counts$arm), ]
stopifnot(!anyNA(d$mean), length(unique(d$scored)) == 1)
d$name <- factor(names_of[d$arm], levels = names_of[d$arm[order(d$mean)]])
trained <- d[d$n_seeds == 3, ]
seeds <- do.call(rbind, lapply(c("seed8", "seed9", "seed10"), function(s)
  data.frame(arm = trained$arm, name = trained$name, seed = s, n = trained[[s]])))
lanes <- c(seed8 = 0.2, seed9 = 0, seed10 = -0.2)               # one lane a seed, so that near-equal counts can be told apart
physics <- d[d$arm == "phys_single3", ]
d$right <- pmax(d$mean, d$seed8, d$seed9, d$seed10, na.rm = TRUE)
whole <- scales::label_number(accuracy = 1)
won <- d[d$arm == "gated_full", ]
won$words <- paste0("+", whole(effects$proteins[effects$id == "e4_pass"]), " over physics")

roles <- setNames(c("third", "other", "context", "context", "context"), names(names_of))

# The bar ends at the mean; the three points at its end are the seeds. The broken line carries physics through the rows.
p <- ggplot(d, aes(mean, name)) +
  geom_vline(xintercept = physics$mean, colour = paper_colours[["other"]], linewidth = line_pt(1.1), linetype = "22") +
  geom_col(aes(fill = arm, colour = arm), width = 0.62, linewidth = line_pt(0.9)) +
  geom_point(data = seeds, aes(n, name, shape = arm), colour = "white", size = 1.7, position = position_nudge(y = lanes[seeds$seed])) +
  geom_point(data = seeds, aes(n, name, colour = arm, shape = arm), size = 1.3, position = position_nudge(y = lanes[seeds$seed])) +
  value_on(d, aes(right + 13, name, label = whole(mean)), hjust = 0, vjust = 0.5, size = text_pt(12)) +
  geom_text(data = won, aes(physics$mean - 6, name, label = words), hjust = 1, size = text_pt(11), fontface = "bold", colour = paper_ink) +
  scale_colour_paper(roles) +
  scale_fill_manual(values = setNames(paper_tint(roles, 0.4), names(roles)), guide = "none") +
  scale_shape_manual(values = c(gated_full = 15, gated_rand_full = 15, plain_full = 15, free_full = 15), guide = "none") +
  scale_x_continuous(breaks = seq(0, 400, 100), limits = c(0, 415), expand = c(0, 0)) +
  labs(x = "Successful test proteins", y = NULL) +
  theme_paper(slide_base, grid = "x") +
  theme(axis.ticks.y = element_blank(), axis.text.y = element_text(colour = paper_ink, lineheight = 0.9, size = 10))

save_slide(p, "s08_restricted_counts", "side")
