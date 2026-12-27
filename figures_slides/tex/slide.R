# What every slide figure shares: the style file, the slide sizes and the saving. Source it first, from tex/:
#   source("slide.R")
# A slide is 16:9. The sizes are the printed sizes on a Beamer 16:9 frame (160 x 90 mm = 6.30 x 3.54 in), under a
# one-line title. On a PowerPoint or Google slide (13.33 x 7.5 in) the same picture is enlarged 2.1 times, so 12 point
# here reads as 25 point there, and 9 point, the smallest allowed, as 19 point.
source("figstyle.R")   # the author's ggplot2 style file, not part of this repository

slide_sizes <- list(wide = c(5.9, 2.75),      # fills the frame under its title
                    side = c(3.7, 2.75),      # with a column of words beside it
                    half = c(2.9, 2.75))      # two on one frame
slide_base <- 12                              # theme_paper(slide_base, ...)
slide_min_pt <- 9

values_dir <- file.path("..", "..", "results", "figure_values")
slide_values <- function(file) read.csv(file.path(values_dir, file), stringsAsFactors = FALSE, check.names = FALSE)

# Saves <name>.pdf and <name>.png (150 dpi, for looking at) with the style file's checks, and hires/<name>.png at
# 400 dpi for a slide tool that takes no PDF.
save_slide <- function(plot, name, size = "wide", height_in = NULL) {
  s <- slide_sizes[[size]]
  if (!is.null(height_in)) s[2] <- height_in
  save_fig(plot, name, s[1], s[2], min_pt = slide_min_pt)
  dir.create("hires", showWarnings = FALSE)
  system2("pdftoppm", c("-r", "400", "-png", "-singlefile", shQuote(paste0(name, ".pdf")), shQuote(file.path("hires", name))))
  invisible(s)
}
