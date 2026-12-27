# Slide 2, a drawing: what a motion is, and what it means that a prediction succeeds. The slide version of
# ../../figures_r/tex/fig5_space.R.
#   s02_space        left, the protein with the arrows of its true motion; right, the same motion with the whole protein
#                    as one point: the success cone and three directions at their stored angles to the true motion
#   s02_cone_step1   the right panel alone: the true motion and the cone
#   s02_cone_step2   the same picture on the same axes, with the random direction and the two directions of physics
# Every number comes from results/figure_values/ (space_table, constants, motion_picks).
# Run from tex/:  Rscript s02_space.R
source("slide.R")
library(patchwork)
source(file.path("..", "..", "figures_r", "tex", "chain_view.R"))

table <- slide_values("space_table.csv")
table <- table[table$picked == 1, ]
constants <- slide_values("constants.csv")
cone <- constants$value[constants$name == "cone_angle_deg"]
chain <- slide_values(paste0("space_", table$protein, ".csv"))
picks <- slide_values("motion_picks.csv")
# The size of the move is a display choice: a part (0.6) of what the animation shows, so that
# the arrows can be seen and the two parts of the moved chain do not run into each other.
amplitude <- 0.6 * picks$display_amplitude[picks$protein == table$protein]

ink <- paper_ink
physics <- paper_colours[["other"]]
grey <- paper_colours[["context"]]
name_size <- text_pt(10.5)
bare <- theme_paper(slide_base, grid = "none") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(), axis.title = element_blank(),
        plot.margin = margin(2, 2, 2, 2))

# ---- left: the protein in ordinary space
start <- xyz_of(chain)
motion <- xyz_of(chain, "g")
view <- chain_view(start, motion)
before <- on_page(start, view)
after <- on_page(start + amplitude * motion, view)
range_near <- range(before$near, after$near)
links <- rbind(transform(chain_links(before, start), state = "protein"), transform(chain_links(after, start), state = "moved"))
links$colour <- ifelse(links$state == "protein", fade("grey66", links$near, range_near, 0.4), fade("grey30", links$near, range_near, 0.55))
links$wide <- ifelse(links$state == "protein", line_pt(2.6), line_pt(0.8))
links <- links[order(links$near), ]
links <- links[!links$broken, ]
every <- 13
shown <- seq(every %/% 2, nrow(chain), by = every)
arrows <- data.frame(h = before$h[shown], v = before$v[shown], hend = after$h[shown], vend = after$v[shown])
# A head is never longer than its arrow, so that a move towards the reader still looks short.
arrow_pt <- sqrt((arrows$hend - arrows$h)^2 + (arrows$vend - arrows$v)^2) * 2.4 * 72 / diff(range(before$h, after$h))
head_pt <- pmin(4.6, 0.65 * arrow_pt)

side <- range(before$h, after$h)
middle <- mean(range(before$v, after$v))
mid <- function(d) data.frame(h = (d$h + d$hend) / 2, v = (d$v + d$vend) / 2)
# Each name has a thin line to its thing: the protein's lowest link on the left, the link of the moved chain that lies
# farthest from the protein's links, and the topmost arrow.
s <- mid(links[links$state == "protein", ])
g <- mid(links[links$state == "moved", ])
g <- g[g$v < middle, ]
clear <- vapply(seq_len(nrow(g)), function(i) min(sqrt((s$h - g$h[i])^2 + (s$v - g$v[i])^2)), 0)
left <- s[s$h < min(s$h) + 0.25 * diff(side), ]
points_at <- rbind(left[which.min(left$v), ], g[which.max(clear), ], mid(arrows[which.max(arrows$v + arrows$vend), ]))
names_a <- cbind(points_at, data.frame(label = c("the protein", "moved along it", "true motion"), colour = c("grey35", "grey20", "black"),
                                       hjust = c(0.45, 0.08, 0.5), y = c(rep(min(s$v) - 8, 2), max(s$v) + 8)))
panel_a <- ggplot(links) +
  geom_segment(aes(h, v, xend = hend, yend = vend, colour = I(colour), linewidth = I(wide)), lineend = "round") +
  geom_segment(data = arrows, aes(h, v, xend = hend, yend = vend), colour = ink, linewidth = line_pt(1.8),
               arrow = arrow(length = unit(head_pt, "pt"), angle = 28, type = "closed"), linejoin = "mitre") +
  geom_segment(data = names_a, aes(h, v + sign(y - v) * 1, xend = h, yend = y - sign(y - v) * 3.6), colour = "grey40", linewidth = line_pt(0.7)) +
  geom_text(data = names_a, aes(h, y, label = label, colour = I(colour), hjust = hjust), fontface = "bold", size = name_size) +
  coord_fixed(xlim = side + c(-0.02, 0.02) * diff(side), ylim = middle + c(-0.5, 0.5) * 1.02 * diff(side), expand = FALSE, clip = "off") +
  bare

# ---- right: the whole protein as one point
on_circle <- function(deg, r = 1) data.frame(x = r * cos(deg * pi / 180), y = r * sin(deg * pi / 180))
wedge <- function(from, to, r, id) rbind(data.frame(x = 0, y = 0, id = id), cbind(on_circle(seq(from, to, length.out = 90), r), id = id))
reach <- 1.12
cones <- rbind(wedge(-cone, cone, reach, "right"), wedge(180 - cone, 180 + cone, reach, "left"))
rays <- data.frame(angle = c(table$angle_mix20, table$angle_best_single, table$angle_random),
                   colour = c(physics, physics, grey), line = c("solid", "22", "solid"))
rays <- cbind(rays, on_circle(rays$angle))
degrees <- function(x) paste0(formatC(x, format = "f", digits = 1), "\u00b0")
names_b <- data.frame(
  x = c(1.18, 0.74, -0.08, 1.18, 0, 0.72, -0.70),
  y = c(0.43, 1.00, 0.97, -0.07, -0.72, -0.42, 0),
  hjust = c(0, 0, 1, 0, 0.5, 0.5, 0.5),
  colour = c(rep(paper_text[["other"]], 2), paper_text[["context"]], rep("black", 4)),
  face = c(rep("bold", 4), rep("plain", 3)),
  step = c(2, 2, 2, 1, 1, 1, 1),
  label = c(paste0("physics,\nbest mix of\n20 modes\n", degrees(table$angle_mix20)),
            paste0("physics,\nbest mode ", degrees(table$angle_best_single)),
            paste0("random\n", degrees(table$angle_random)),
            "true motion", "the whole\nprotein as\none point", paste0("success\nwithin\n", degrees(cone)), "success"))

cone_panel <- function(step) {
  drawn <- if (step == 1) rays[0, ] else rays
  ggplot() +
    geom_polygon(data = cones, aes(x, y, group = id), fill = "grey93", colour = "grey72", linewidth = line_pt(0.8)) +
    geom_segment(data = drawn, aes(0, 0, xend = 0.9 * x, yend = 0.9 * y, colour = I(colour), linetype = I(line)), linewidth = line_pt(2.4)) +
    geom_segment(data = drawn, aes(0.9 * x, 0.9 * y, xend = x, yend = y, colour = I(colour)), linewidth = line_pt(2.4),
                 arrow = arrow(length = unit(9, "pt"), angle = 22, type = "closed"), linejoin = "mitre") +
    annotate("segment", x = 0, y = 0, xend = 1.04, yend = 0, colour = ink, linewidth = line_pt(3),
             arrow = arrow(length = unit(11, "pt"), angle = 22, type = "closed"), linejoin = "mitre") +
    annotate("point", x = 0, y = 0, shape = 21, size = 4, stroke = 1.2, fill = "grey75", colour = ink) +
    geom_text(data = names_b[names_b$step <= step, ], aes(x, y, label = label, hjust = hjust, colour = I(colour), fontface = I(face)),
              size = name_size, lineheight = 0.95) +
    coord_fixed(xlim = c(-1.14, 2.00), ylim = c(-1.05, 1.25), expand = FALSE, clip = "off") + bare
}

save_slide(panel_a + cone_panel(2) + plot_layout(widths = c(1.02 / 1.04, 3.14 / 2.30)), "s02_space", "wide")
save_slide(cone_panel(1), "s02_cone_step1", "side")
save_slide(cone_panel(2), "s02_cone_step2", "side")
