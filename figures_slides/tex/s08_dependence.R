# What each model loses when the relatives of the test proteins leave its training list. The loss itself is the length
# that is read: the two models are scored in different ways, so their counts do not share an axis. They stand in words
# under each name. Draws only; every number comes from slides_pruning_loss.csv.
source("slide.R")

d <- slide_values("slides_pruning_loss.csv")
whole <- scales::label_number(accuracy = 1)
short <- c("SeaMoon" = "SeaMoon", "restricted model" = "Restricted\nmodel")
d$name <- factor(short[d$model], levels = rev(short))
d$loss <- abs(d$loss_proteins)                                   # stored as a change, below zero; drawn as a loss
seeds <- do.call(rbind, lapply(c("loss_seed8", "loss_seed9", "loss_seed10"), function(s)
  data.frame(name = d$name, model = d$model, loss = abs(d[[s]]))))
d$right <- pmax(abs(d$loss_seed8), abs(d$loss_seed9), abs(d$loss_seed10))
d$from_to <- paste0("from ", whole(d$full_mean), " to ", whole(d$pruned_mean))
roles <- c("SeaMoon" = "ours", "restricted model" = "third")

p <- ggplot(d, aes(loss, name)) +
  geom_col(aes(fill = model, colour = model), width = 0.5, linewidth = line_pt(0.9)) +
  units_on(seeds, aes(loss, name, colour = model, shape = model), size = 2.6) +
  answer_in(d, aes(right + 5, name, label = whole(loss)), hjust = 0, size_pt = 16) +
  geom_text(aes(x = 0, label = from_to), hjust = 0, position = position_nudge(x = 1, y = -0.4), size = text_pt(10), colour = paper_ink) +
  scale_colour_paper(roles) + scale_shape_paper(roles) + 
  scale_fill_manual(values = setNames(paper_tint(roles, 0.4), names(roles)), guide = "none") +
  scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 128), expand = c(0, 0)) +
  labs(x = "Successful test proteins lost\nwithout the relatives", y = NULL) +
  theme_paper(slide_base, grid = "x") +
  theme(axis.ticks.y = element_blank(), axis.text.y = element_text(colour = paper_ink, face = "bold", size = 11, lineheight = 0.95))

save_slide(p, "s08_dependence", "side")
