# Figure 5, a drawing: what a motion is, and what it means that a prediction succeeds.
# A: the protein in ordinary space, the same protein moved along the true motion, and the displacement of every m-th
#    residue. The true motion is a direction with a free sign, not a step to a second state, so no name says "goal".
# B: the same motion with the whole protein as one point: the success cone round the true motion, and three directions at
#    their stored angles to it. Every number comes from results/figure_values/ (space_table, constants, motion_picks).
# Run from tex/:  Rscript fig5_space.R
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository
library(patchwork)
source("chain_view.R")

table <- read_values("space_table.csv")
table <- table[table$picked == 1, ]
constants <- read_values("constants.csv")
cone <- constants$value[constants$name == "cone_angle_deg"]
chain <- read_values(paste0("space_", table$protein, ".csv"))
picks <- read_values("motion_picks.csv")
# The size of the move in panel A is a display choice: half of what the animation shows, so that the two states do not
# hide each other.
amplitude <- 0.5 * picks$display_amplitude[picks$protein == table$protein]

ink <- paper_ink
true_words <- "black"
physics <- paper_colours[["other"]]
grey <- paper_colours[["context"]]
name_size <- text_pt(9.5)

# ---- A: the protein in ordinary space
start <- xyz_of(chain)
motion <- xyz_of(chain, "g")
view <- chain_view(start, motion)
at_start <- on_page(start, view)
at_goal <- on_page(start + amplitude * motion, view)
range_near <- range(at_start$near, at_goal$near)
links <- rbind(transform(chain_links(at_start, start), state = "start"),
               transform(chain_links(at_goal, start), state = "goal"))
links$colour <- ifelse(links$state == "start", fade("grey70", links$near, range_near, 0.45), fade("grey25", links$near, range_near, 0.6))
links$wide <- ifelse(links$state == "start", line_pt(2.4), line_pt(0.9))
links <- links[order(links$near), ]
every <- 11
shown <- seq(every %/% 2, nrow(chain), by = every)
arrows <- data.frame(h = at_start$h[shown], v = at_start$v[shown], hend = at_goal$h[shown], vend = at_goal$v[shown])


side <- range(at_start$h, at_goal$h)
middle <- mean(range(at_start$v, at_goal$v))
tall <- diff(side) * 1.06 / 1.13
# The names stand in the free space round the chain, each with a thin line to its thing: the start state's lowest link on
# the left, the link of the goal state that lies farthest from every link of the start state, and the topmost arrow.
of <- function(state) links[links$state == state & !links$broken, ]
mid <- function(d) data.frame(h = (d$h + d$hend) / 2, v = (d$v + d$vend) / 2)
s <- mid(of("start"))
g <- mid(of("goal"))
g <- g[g$v < middle, ]
clear <- vapply(seq_len(nrow(g)), function(i) min(sqrt((s$h - g$h[i])^2 + (s$v - g$v[i])^2)), 0)
left <- s[s$h < min(s$h) + 0.25 * diff(side), ]
top <- mid(arrows[which.max(arrows$v + arrows$vend), ])
points_at <- rbind(left[which.min(left$v), ], g[which.max(clear), ], top)
names_a <- cbind(points_at, data.frame(label = c("the protein", "moved along it", "true motion"), colour = c("grey35", ink, ink), hj = c(0.85, 0.12, 0.5),
                                       y = c(min(s$v) - 7, min(s$v) - 7, max(s$v) + 7)))
panel_a <- ggplot(links[!links$broken, ]) +
  geom_segment(aes(h, v, xend = hend, yend = vend, colour = I(colour), linewidth = I(wide)), lineend = "round") +
  geom_segment(data = arrows, aes(h, v, xend = hend, yend = vend), colour = ink, linewidth = line_pt(1.5),
               arrow = arrow(length = unit(3.6, "pt"), angle = 28, type = "closed"), linejoin = "mitre") +
  geom_segment(data = names_a, aes(h, v + sign(y - v) * 1, xend = h, yend = y - sign(y - v) * 2.6), colour = "grey40", linewidth = line_pt(0.6)) +
  geom_text(data = names_a, aes(h, y, label = label, colour = I(colour), hjust = hj), fontface = "bold", size = name_size) +
  coord_fixed(xlim = side + c(-0.03, 0.03) * diff(side), ylim = middle + c(-0.5, 0.5) * tall, expand = FALSE, clip = "off") +
  panel_title("A  In ordinary space") +
  theme_paper(grid = "none") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(), axis.title = element_blank())

# ---- B: the whole protein as one point
on_circle <- function(deg, r = 1) data.frame(x = r * cos(deg * pi / 180), y = r * sin(deg * pi / 180))
wedge <- function(from, to, r, id) rbind(data.frame(x = 0, y = 0, id = id), cbind(on_circle(seq(from, to, length.out = 90), r), id = id))
reach <- 1.12
cones <- rbind(wedge(-cone, cone, reach, "right"), wedge(180 - cone, 180 + cone, reach, "left"))
rays <- data.frame(what = c("mix", "single", "random"),
                   angle = c(table$angle_mix20, table$angle_best_single, table$angle_random),
                   colour = c(physics, physics, grey), line = c("solid", "22", "solid"))
rays <- cbind(rays, on_circle(rays$angle))
degrees <- function(x) paste0(formatC(x, format = "f", digits = 1), "\u00b0")
names_b <- data.frame(
  x = c(1.20, 0.72, -0.08, 0.50, 0, 0.70, -0.68),
  y = c(0.37, 0.99, 0.99, -0.10, -0.72, -0.43, 0),
  hjust = c(0, 0, 1, 0.5, 0.5, 0.5, 0.5),
  colour = c(rep(paper_text[["other"]], 2), paper_text[["context"]], rep(true_words, 4)),
  face = c(rep("bold", 4), "plain", "plain", "plain"),
  label = c(paste0("best mix of\n20 soft modes\n", degrees(table$angle_mix20)),
            paste0("best single mode\n", degrees(table$angle_best_single)),
            paste0("random\ndirection\n", degrees(table$angle_random)),
            "true motion", "the whole protein\nas one point",
            paste0("success\nwithin\n", degrees(cone)), "success\n(mirrored)"))
panel_b <- ggplot() +
  geom_polygon(data = cones, aes(x, y, group = id), fill = "grey93") +
  geom_segment(data = rays, aes(0, 0, xend = 0.9 * x, yend = 0.9 * y, colour = I(colour), linetype = I(line)), linewidth = line_pt(1.8)) +
  geom_segment(data = rays, aes(0.9 * x, 0.9 * y, xend = x, yend = y, colour = I(colour)), linewidth = line_pt(1.8),
               arrow = arrow(length = unit(7, "pt"), angle = 22, type = "closed"), linejoin = "mitre") +
  annotate("segment", x = 0, y = 0, xend = 1, yend = 0, colour = ink, linewidth = line_pt(2.6)) +
  annotate("point", x = c(0, 1), y = 0, shape = 21, size = 3.4, stroke = 1.1, fill = c("grey70", ink), colour = ink) +
  geom_text(data = names_b, aes(x, y, label = label, hjust = hjust, colour = I(colour), fontface = I(face)),
            size = name_size, lineheight = 0.95) +
  coord_fixed(xlim = c(-1.14, 2.12), ylim = c(-0.98, 1.24), expand = FALSE, clip = "off") +
  panel_title("B  The whole protein as one point") +
  theme_paper(grid = "none") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(), axis.title = element_blank())

save_fig(panel_a + panel_b + plot_layout(widths = c(1.13, 1.47)), "fig5_space", 6.27, 2.75)
