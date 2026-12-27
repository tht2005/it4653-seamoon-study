# Slide 5: relatives taken out of training against a random cut of the same size, for the two rules. Draws stored values only.
source("slide.R")

rows <- read.table(sep = "|", strip.white = TRUE, col.names = c("arm", "block", "name", "kind"), text = "
base_full | 1 | full training list     | full
base_seqr | 2 | random cut, same size  | random
base_seqp | 2 | relatives removed      | removed
base_strr | 3 | random cut, same size  | random
base_strp | 3 | relatives removed      | removed")
blocks <- c("SeaMoon", "Relatives found by sequence", "Relatives found by structure")
d <- merge(rows, slide_values("slides_counts.csv"), by = "arm", sort = FALSE)
stopifnot(nrow(d) == 5)
d$block <- factor(blocks[d$block], levels = blocks)
d$name <- factor(d$name, levels = c("relatives removed", "random cut, same size", "full training list"))
seeds <- do.call(rbind, lapply(c("seed8", "seed9", "seed10"), function(s) data.frame(d[c("block", "name", "kind")], n = d[[s]])))

effects <- slide_values("effects.csv")
gaps <- data.frame(id = c("e1_seq", "e1_str"), removed = c("base_seqp", "base_strp"), random = c("base_seqr", "base_strr"))
gaps$block <- d$block[match(gaps$removed, d$arm)]
gaps$from <- d$mean[match(gaps$random, d$arm)]
gaps$to <- d$mean[match(gaps$removed, d$arm)]
gaps$words <- sub("^-", "\u2212", sprintf("%.0f proteins", effects$proteins[match(gaps$id, effects$id)]))
key <- data.frame(block = factor(blocks[1], levels = blocks), name = "full training list", n = min(seeds$n[seeds$kind == "full"]) - 5,
                  words = "mean of\n3 training runs")

p <- ggplot(d, aes(mean, name)) +
  geom_point(aes(n, name, colour = kind, shape = kind), seeds, size = ifelse(seeds$kind == "random", 2.6, 2.1), stroke = 0.9, fill = "white", position = position_nudge(y = -0.14)) +
  geom_errorbar(aes(xmin = mean, xmax = mean), orientation = "y", width = 0.36, linewidth = line_pt(2.8), colour = paper_ink,
                position = position_nudge(y = 0.24)) +
  gap_on(gaps, aes(from, 1.44, xend = to, label = ""), clear = 1) +
  geom_text(aes(from + 3, 1.44, label = words), gaps, hjust = 0, fontface = "bold", size = text_pt(11), colour = paper_ink) +
  geom_text(aes(n, name, label = words), key, hjust = 1, size = text_pt(9), lineheight = 0.9, colour = "grey25") +
  facet_wrap(~block, ncol = 1, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c(full = paper_colours[["ours"]], removed = paper_colours[["ours"]], random = paper_colours[["context"]]), guide = "none") +
  scale_shape_manual(values = c(full = 16, removed = 21, random = 18), guide = "none") +
  scale_x_continuous(breaks = seq(350, 450, 50), limits = c(340, 475), expand = c(0, 0)) +
  labs(x = "Successful test proteins", y = NULL) +
  theme_paper(slide_base, grid = "x") +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.spacing.y = unit(3, "pt"),
        strip.text.x = element_text(size = 10, margin = margin(1, 0, 1, 0)), axis.title.x = element_text(size = 11), plot.margin = margin(2, 6, 2, 2))

save_slide(p, "s05_pruning_counts", "side")
