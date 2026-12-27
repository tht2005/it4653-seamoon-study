# The frames of one animation for a 16:9 slide: the slide version of ../../figures_r/tex/anim_motion.R.
#   left     the real move and our model's, as two chains swinging on top of each other
#   right    the real move and the move of physics, on the same scale and from the same side
# Short pale lines join every m-th residue to the place where the real move takes it: they are the miss itself.
# It computes no result: positions are start + amplitude * swing * stored displacement, the rest is projection. The view,
# the swing, the turn of the camera and the one scale for all frames are those of anim_motion.R; only the layout, the
# text size and the line widths differ.
# Run from tex/, one R process for all frames:
#   Rscript anim_motion_wide.R 5SUPA_7LUVM            all frames, to frames/5SUPA_7LUVM/
#   Rscript anim_motion_wide.R 5SUPA_7LUVM 1 12 24    only these frames
# then pack them with  sh pack_anim_wide.sh 5SUPA_7LUVM
source("slide.R")
source(file.path("..", "..", "figures_r", "tex", "chain_view.R"))

given <- commandArgs(trailingOnly = TRUE)
protein <- given[1]
n_frames <- 48
wanted <- if (length(given) > 1) as.integer(given[-1]) else seq_len(n_frames)
frame_px <- c(1600, 680)            # even sizes, as the MP4 needs; 2.35 times as wide as high
frame_in <- c(slide_sizes$wide[1], slide_sizes$wide[1] * frame_px[2] / frame_px[1])
px_per_in <- frame_px[1] / frame_in[1]       # so 12 point here is 12 point on a figure of the size "wide"
sway_deg <- 14                      # the camera turns this far to each side, so that the eye reads depth

chain <- slide_values(paste0("motion_", protein, ".csv"))
miss_every <- ceiling(nrow(chain) / 40)      # every m-th residue gets its line to the real place, about 40 a chain
picks <- slide_values("motion_picks.csv")
amplitude <- picks$display_amplitude[picks$protein == protein]

moves <- c(real = "real move", ours = "our model", phys = "physics")
colours <- c(real = paper_ink, ours = paper_colours[["third"]], phys = paper_colours[["other"]])
words <- c(real = "black", ours = paper_text[["third"]], phys = paper_text[["other"]])
wide <- c(real = 0.9, ours = 1.5, phys = 1.5)               # points: the second sign beside colour

# The loop starts at the largest swing, so that a still of the first frame already shows the moves apart. The camera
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

# One scale for both pairs and for all frames: nothing leaves the frame and nothing is rescaled on the way.
every_page <- do.call(rbind, lapply(names(moves), function(m) do.call(rbind, lapply(seq_len(n_frames), function(i) page_of(m, i)))))
range_h <- range(every_page$h)
range_v <- range(every_page$v)
range_near <- range(every_page$near)

# The frame is drawn in inches. Each pair fills half of its width; the key stands over the pair, and key and pair
# together stand in the middle of the height.
edge <- 0.08
gap <- 0.30
key_room <- 0.36
pair_in <- (frame_in[1] - 2 * edge - gap) / 2
scale <- min(pair_in / diff(range_h), (frame_in[2] - 2 * edge - key_room) / diff(range_v))     # inches for one angstrom
bottom <- (frame_in[2] - key_room - scale * diff(range_v)) / 2
key_v <- bottom + scale * diff(range_v) + key_room * 0.75
left_of <- c(ours = edge, phys = edge + pair_in + gap)
inset <- (pair_in - scale * diff(range_h)) / 2
put_h <- function(h, other) left_of[[other]] + inset + scale * (h - range_h[1])
put_v <- function(v) bottom + scale * (v - range_v[1])

pair <- function(other, i) {
  pages <- list(real = page_of("real", i), page_of(other, i))
  names(pages)[2] <- other
  links <- do.call(rbind, lapply(names(pages), function(m) {
    d <- chain_links(pages[[m]], start)
    data.frame(d, colour = fade(colours[[m]], d$near, range_near), wide = line_pt(wide[[m]]), front = d$near + if (m == "real") 1.5 else 0)
  }))
  links <- links[!links$broken, ]
  links <- links[order(links$front), c("h", "v", "hend", "vend", "colour", "wide")]
  at <- seq(miss_every %/% 2, nrow(chain), by = miss_every)
  miss <- data.frame(h = pages$real$h[at], v = pages$real$v[at], hend = pages[[other]]$h[at], vend = pages[[other]]$v[at],
                     colour = "grey55", wide = line_pt(0.6))
  d <- rbind(miss, links)                                    # the miss lines lie under the chains
  transform(d, h = put_h(h, other), hend = put_h(hend, other), v = put_v(v), vend = put_v(vend))
}

key <- do.call(rbind, lapply(names(left_of), function(other)
  data.frame(h = left_of[[other]] + inset + c(0, 1.42), v = key_v, m = c("real", other))))
sample <- 0.30
# A pale line parts the two pairs: a protein of two parts would otherwise read as four things in a row.

out <- file.path("frames", protein)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (i in wanted) {
  p <- ggplot(rbind(pair("ours", i), pair("phys", i))) +
    annotate("segment", x = frame_in[1] / 2, xend = frame_in[1] / 2, y = bottom, yend = key_v + 0.1, colour = "grey80", linewidth = line_pt(0.8)) +
    geom_segment(aes(h, v, xend = hend, yend = vend, colour = I(colour), linewidth = I(wide)), lineend = "round") +
    geom_segment(data = key, aes(h, v, xend = h + sample, yend = v), colour = colours[key$m], linewidth = line_pt(wide[key$m] * 1.6)) +
    geom_text(data = key, aes(h + sample + 0.08, v), label = moves[key$m], colour = words[key$m], fontface = "bold", hjust = 0,
              size = text_pt(slide_base)) +
    coord_fixed(xlim = c(0, frame_in[1]), ylim = c(0, frame_in[2]), expand = FALSE, clip = "off") +
    theme_paper(slide_base, grid = "none") +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(), axis.title = element_blank(),
          plot.margin = margin(0, 0, 0, 0))
  png(file.path(out, sprintf("f%03d.png", i)), frame_px[1], frame_px[2], res = px_per_in, type = "cairo", bg = "white")
  print(p)
  dev.off()
}
cat(protein, ": ", length(wanted), " frames of ", frame_px[1], " x ", frame_px[2], " in ", out, "\n", sep = "")
