# How a chain is put on the page: used by fig5_space.R and anim_motion.R, so that the same protein looks the same in both.
# This is drawing, not a result: it turns stored positions and stored displacements for the eye and changes no value.

values_dir <- file.path("..", "..", "results", "figure_values")
read_values <- function(file) read.csv(file.path(values_dir, file), stringsAsFactors = FALSE)
xyz_of <- function(d, prefix = "") as.matrix(d[paste0(prefix, c("x", "y", "z"))])

# The fixed view, by one rule for every protein: the longest direction of the start structure lies across the page, and
# round that direction the protein is turned until the real move is hidden least (its smallest part is depth). The rule
# looks at the start structure and at the real move only, never at a prediction.
chain_view <- function(start, real) {
  centre <- colMeans(start)
  across <- svd(sweep(start, 2, centre))$v[, 1]
  rest <- real - (real %*% across) %*% t(across)
  up <- svd(rest)$v[, 1]
  # the signs are free: the first residue stands to the right and in the lower half
  if (sum((start[1, ] - centre) * across) < 0) across <- -across
  if (sum((start[1, ] - centre) * up) > 0) up <- -up
  near <- c(across[2] * up[3] - across[3] * up[2], across[3] * up[1] - across[1] * up[3], across[1] * up[2] - across[2] * up[1])
  list(centre = centre, axes = cbind(across, up, near))
}

# Positions on the page (h, v) and towards the reader (near), after a turn of the camera about the page's vertical.
on_page <- function(xyz, view, turn_deg = 0) {
  p <- sweep(xyz, 2, view$centre) %*% view$axes
  a <- turn_deg * pi / 180
  data.frame(h = p[, 1] * cos(a) + p[, 3] * sin(a), v = p[, 2], near = -p[, 1] * sin(a) + p[, 3] * cos(a))
}

# One row a link of the chain. Two rows of the file that lie far apart are not neighbours in the protein: residues are
# missing there from the data, so no line is drawn across (C-alpha atoms of neighbours are about 3.8 angstrom apart).
chain_links <- function(page, start) {
  n <- nrow(page)
  apart <- sqrt(rowSums((start[-1, ] - start[-n, ])^2))
  data.frame(h = page$h[-n], v = page$v[-n], hend = page$h[-1], vend = page$v[-1],
             near = (page$near[-n] + page$near[-1]) / 2, broken = apart > 4.5)
}

# Far parts paler: a colour mixed with white by how far back the link lies.
fade <- function(colour, near, range, most = 0.55) {
  back <- pmin(pmax((range[2] - near) / diff(range), 0), 1) * most
  part <- grDevices::col2rgb(colour)[, 1]
  grDevices::rgb(part[1] + (255 - part[1]) * back, part[2] + (255 - part[2]) * back, part[3] + (255 - part[3]) * back,
                 maxColorValue = 255)
}
