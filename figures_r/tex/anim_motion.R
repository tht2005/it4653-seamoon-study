# The frames of one animation: a protein's real move against our model's move and against the move of physics.
#   top      the real move and our model's, as two chains swinging on top of each other
#   bottom   the real move and the move of physics, on the same scale and from the same side
# (Until 27 December a third panel drew the three moves as three points in the space they span; the user found it
# useless and it was removed.)
# Short pale lines join every m-th residue to the place where the real move takes it: they are the miss itself.
# It computes no result: positions are start + amplitude * swing * stored displacement, the rest is projection.
# Run from tex/, one R process for all frames:
#   Rscript anim_motion.R 5SUPA_7LUVM            all frames, to frames/5SUPA_7LUVM/
#   Rscript anim_motion.R 5SUPA_7LUVM 1 12 24    only these frames
# then pack them with  sh pack_anim.sh 5SUPA_7LUVM
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository
library(patchwork)
source("chain_view.R")

given <- commandArgs(trailingOnly = TRUE)
protein <- given[1]
n_frames <- 48
wanted <- if (length(given) > 1) as.integer(given[-1]) else seq_len(n_frames)
width_px <- 760                     # the height follows from the shape of the chain, below
px_per_in <- 150
sway_deg <- 14                      # the camera turns this far to each side, so that the eye reads depth

chain <- read_values(paste0("motion_", protein, ".csv"))
miss_every <- ceiling(nrow(chain) / 40)      # every m-th residue gets its line to the real place, about 40 a chain
picks <- read_values("motion_picks.csv")
amplitude <- picks$display_amplitude[picks$protein == protein]

moves <- c(real = "real move", ours = "our model", phys = "physics")
colours <- c(real = paper_ink, ours = paper_colours[["third"]], phys = paper_colours[["other"]])
words <- c(real = "black", ours = paper_text[["third"]], phys = paper_text[["other"]])
wide <- c(real = 1.3, ours = 2.3, phys = 2.3)               # points: the second sign beside colour

# The loop starts at the largest swing, so that a still of the first frame already shows the three moves apart. The camera
# stands in the middle of its sway when the swing is largest, and turns most when all chains pass through the start.
turn_of <- 2 * pi * (seq_len(n_frames) - 1) / n_frames
# It starts on the side where the protein is stretched, not folded onto itself (the sign of a move does not count).
swing <- -cos(turn_of)
sway <- sway_deg * sin(turn_of)

start <- xyz_of(chain)
shift <- lapply(names(moves), function(m) amplitude * xyz_of(chain, paste0(m, "_")))
names(shift) <- names(moves)
view <- chain_view(start, shift$real)
page_of <- function(m, i) on_page(start + swing[i] * shift[[m]], view, sway[i])

# One scale for both chain panels and for all frames: nothing leaves the panel and nothing is rescaled on the way.
every_page <- do.call(rbind, lapply(names(moves), function(m) do.call(rbind, lapply(seq_len(n_frames), function(i) page_of(m, i)))))
range_h <- range(every_page$h)
range_v <- range(every_page$v)
range_near <- range(every_page$near)
key_room <- 0.13 * diff(range_v) + 3

bare <- theme_paper(grid = "none") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(), axis.title = element_blank(),
        plot.margin = margin(2, 2, 2, 2))

chains <- function(other, i) {
  pages <- list(real = page_of("real", i), page_of(other, i))
  names(pages)[2] <- other
  links <- do.call(rbind, lapply(names(pages), function(m) {
    d <- chain_links(pages[[m]], start)
    data.frame(d, colour = fade(colours[[m]], d$near, range_near), wide = line_pt(wide[[m]]), front = d$near + if (m == "real") 1.5 else 0)
  }))
  links <- links[!links$broken, ]
  links <- links[order(links$front), ]
  at <- seq(miss_every %/% 2, nrow(chain), by = miss_every)
  miss <- data.frame(h = pages$real$h[at], v = pages$real$v[at], hend = pages[[other]]$h[at], vend = pages[[other]]$v[at])
  top <- range_v[2] + key_room * 0.75
  x0 <- range_h[1]
  key <- data.frame(h = x0 + c(0, 0.33) * diff(range_h), v = top, m = c("real", other))
  sample <- 0.055 * diff(range_h)
  ggplot(links) +
    geom_segment(data = miss, aes(h, v, xend = hend, yend = vend), colour = "grey55", linewidth = line_pt(0.9)) +
    geom_segment(aes(h, v, xend = hend, yend = vend, colour = I(colour), linewidth = I(wide)), lineend = "round") +
    geom_segment(data = key, aes(h, v, xend = h + sample, yend = v), colour = colours[key$m], linewidth = line_pt(wide[key$m] * 1.4)) +
    geom_text(data = key, aes(h + 1.25 * sample, v), label = moves[key$m], colour = words[key$m], fontface = "bold", hjust = 0, size = text_pt(10.5)) +
    coord_fixed(xlim = range_h + c(-1.5, 1.5), ylim = range_v + c(-1.5, key_room), expand = FALSE, clip = "off") + bare
}

# The two panels fill the frame: its height follows from the shape of the chain, and is even, as the MP4 needs.
panel_shape <- (diff(range_v) + 1.5 + key_room) / (diff(range_h) + 3)
height_px <- 2 * ceiling((2 * (width_px - 12) * panel_shape + 24) / 2)

out <- file.path("frames", protein)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (i in wanted) {
  p <- chains("ours", i) / chains("phys", i)
  png(file.path(out, sprintf("f%03d.png", i)), width_px, height_px, res = px_per_in, type = "cairo", bg = "white")
  print(p)
  dev.off()
}
cat(protein, ": ", length(wanted), " frames of ", width_px, " x ", height_px, " in ", out, "\n", sep = "")
