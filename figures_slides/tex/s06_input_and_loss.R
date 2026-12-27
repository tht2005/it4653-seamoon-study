# Slide 6: what SeaMoon loses without the sequence embedding, and without each freedom of its loss. Draws stored values only.
source("slide.R")

minus <- function(x, digits) sub("^-", "\u2212", sprintf(paste0("%.", digits, "f"), x))
blocks <- c("Input", "Loss, one freedom turned off")
rows <- data.frame(id = c("e2_drop", "e3_noperm_full", "e3_norefl_full", "e3_nosign_full"), block = blocks[c(1, 2, 2, 2)],
                   name = c("no sequence embedding\n(random input)", "no permutation", "no reflection", "no sign flip"))
d <- merge(rows, slide_values("effects.csv"), by = "id", sort = FALSE)
stopifnot(nrow(d) == 4)
d$block <- factor(d$block, levels = blocks)
d$name <- factor(d$name, levels = rev(rows$name))
seeds <- do.call(rbind, lapply(c("seed8_pp", "seed9_pp", "seed10_pp"), function(s) data.frame(d[c("block", "name")], pp = d[[s]])))

# The number stands beside the interval: right of the long loss, left of the short ones.
long <- d$id == "e2_drop"
d$at <- ifelse(long, d$ci_high_pp + 0.6, d$ci_low_pp - 0.6)
d$hj <- ifelse(long, 0, 1)
d$words <- paste0(minus(d$pp, 1), " points")
d$count <- paste0("(", minus(d$proteins, 0), " proteins)")
d$line <- paste(d$words, d$count)
key <- d[long, ]

p <- ggplot(d, aes(pp, name)) +
  geom_vline(xintercept = 0, colour = "grey20", linewidth = line_pt(1.2)) +
  geom_point(data = seeds, colour = paper_colours[["ours"]], size = 2.3, position = position_nudge(y = -0.24)) +
  mean_on(d, aes(pp, name, xmin = ci_low_pp, xmax = ci_high_pp), width = 0.34, interval = TRUE, position = position_nudge(y = 0.14)) +
  geom_text(aes(at, label = line, hjust = hj), position = position_nudge(y = 0.14), size = text_pt(11), fontface = "bold", colour = paper_ink) +
  geom_text(aes(at, label = "dots: 3 training runs; bar: mean, 95% interval"), key, hjust = 0, position = position_nudge(y = -0.26), size = text_pt(9),
            colour = "grey25") +
  facet_wrap(~block, ncol = 1, scales = "free_y", space = "free_y") +
  scale_x_continuous(breaks = seq(-30, 0, 10), limits = c(-30, 0.6), expand = c(0, 0), labels = scales::label_number(style_negative = "minus")) +
  labs(x = "Change in success rate (percentage points)", y = NULL) +
  theme_paper(slide_base, grid = "x") +
  theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(), panel.spacing.y = unit(4, "pt"), axis.text.y = element_text(size = 11, colour = paper_ink),
        strip.text.x = element_text(size = 11, margin = margin(1, 0, 1, 0)), axis.title.x = element_text(size = 11), plot.margin = margin(2, 8, 2, 2))

save_slide(p, "s06_input_and_loss", "wide")
