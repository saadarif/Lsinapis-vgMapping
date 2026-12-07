#!/usr/bin/env Rscript

# ---------------------------------------------------------------------------
# Upper-triangular matrix of pairwise genome-wide Fst
#
# Reads a pixy_fst_genomewide.tsv written by pixy_genomewide_bootstrap.R
# (columns pop1, pop2, n_windows, genome_fst, ci_lower, ci_upper, n_boot)
# and plots one tile per population pair, coloured (blue = low, red = high)
# and labelled by genome_fst. Rows (top to bottom) and columns (left to
# right) follow the population order given; each pair is drawn in the row of
# whichever of its two populations comes first, so all tiles fall above the
# diagonal no matter which way round the pair is written in the file. The
# first population has no column and the last no row (they would be empty).
#
# Default order (by distance): Spa,Swe,Kaz,Dev,DevH,Nth,NthH. Populations in
# the order but not in the file are dropped from the axes; pairs with a
# population not in the order are skipped with a warning.
#
# The PDF/PNG subtitle is the name of the folder holding the input file
# (the pixy run's tag).
#
# Usage:
#   Rscript plot_pixy_fst_matrix.R <pixy_fst_genomewide.tsv> \
#       [output.pdf|.png] [pop_order]
#   output    default: <input folder>/pixy_fst_genomewide_matrix.pdf
#   pop_order comma-separated, e.g. Spa,Swe,Kaz,Dev,DevH,Nth,NthH
# ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))

# ---- 1. Arguments ---------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop(paste0(
    "Usage: Rscript plot_pixy_fst_matrix.R <pixy_fst_genomewide.tsv> ",
    "[output.pdf|.png] [pop_order]"
  ))
}
fst_file <- args[1]
out_file <- if (length(args) >= 2) {
  args[2]
} else {
  file.path(dirname(fst_file), "pixy_fst_genomewide_matrix.pdf")
}
pop_order <- if (length(args) >= 3) {
  trimws(strsplit(args[3], ",", fixed = TRUE)[[1]])
} else {
  c("Spa", "Swe", "Kaz", "Dev", "DevH", "Nth", "NthH")
}

if (!file.exists(fst_file)) {
  stop(sprintf("Input file does not exist: %s", fst_file))
}
if (anyDuplicated(pop_order)) {
  stop("Population order contains duplicates.")
}

# ---- 2. Read the pairwise table -------------------------------------------
fst <- read.table(
  fst_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)
missing_cols <- setdiff(c("pop1", "pop2", "genome_fst"), names(fst))
if (length(missing_cols) > 0) {
  stop(sprintf(
    "Missing column(s) in %s: %s",
    fst_file,
    paste(missing_cols, collapse = ", ")
  ))
}

# Pairs with a population outside the order cannot be placed
unknown <- setdiff(unique(c(fst$pop1, fst$pop2)), pop_order)
if (length(unknown) > 0) {
  warning(sprintf(
    "Population(s) not in the order, their pairs are skipped: %s",
    paste(unknown, collapse = ", ")
  ))
  fst <- fst[fst$pop1 %in% pop_order & fst$pop2 %in% pop_order, ]
}
if (nrow(fst) == 0) {
  stop("No population pairs left to plot.")
}

# Populations in the order but not in the file are dropped from the axes
absent <- setdiff(pop_order, c(fst$pop1, fst$pop2))
if (length(absent) > 0) {
  message(sprintf(
    "Not in %s, dropped from the axes: %s",
    basename(fst_file),
    paste(absent, collapse = ", ")
  ))
  pop_order <- setdiff(pop_order, absent)
}

# ---- 3. Place each pair above the diagonal --------------------------------
# Row = the population that comes first in the order, column = the other
i1 <- match(fst$pop1, pop_order)
i2 <- match(fst$pop2, pop_order)
fst$row <- pop_order[pmin(i1, i2)]
fst$col <- pop_order[pmax(i1, i2)]

if (any(fst$row == fst$col)) {
  stop("Table contains a population paired with itself.")
}
if (anyDuplicated(paste(fst$row, fst$col))) {
  stop("Table lists the same population pair more than once.")
}

# Rows top to bottom and columns left to right in the given order. The first
# population is never a column and the last never a row (both would be
# empty), so they are left off to keep the triangle compact.
n_pop <- length(pop_order)
fst$row <- factor(fst$row, levels = rev(pop_order[-n_pop]))
fst$col <- factor(fst$col, levels = pop_order[-1])

# ---- 4. Plot --------------------------------------------------------------
# Cool-to-red scale (ColorBrewer RdYlBu, reversed, darkest blue left off):
# blue = low Fst, pale yellow = middle, dark red = high. Anchored at 0 so a
# tile's colour reads as its absolute Fst.
fill_ramp <- c(
  "#4575b4", "#74add1", "#abd9e9", "#ffffbf",
  "#fdae61", "#f46d43", "#d73027", "#a50026"
)
fill_lim <- c(min(0, fst$genome_fst, na.rm = TRUE), max(fst$genome_fst, na.rm = TRUE))

# Both ends of the scale are dark, so each label takes whichever of
# near-black or white contrasts more with its own tile colour (WCAG relative
# luminance of the colour the scale gives that value; ggplot2 interpolates
# in Lab too)
ramp_fn <- colorRamp(fill_ramp, space = "Lab")
rel_lum <- function(rgb255) {
  c <- rgb255 / 255
  c <- ifelse(c <= 0.03928, c / 12.92, ((c + 0.055) / 1.055)^2.4)
  0.2126 * c[, 1] + 0.7152 * c[, 2] + 0.0722 * c[, 3]
}
fill_pos <- (fst$genome_fst - fill_lim[1]) / diff(fill_lim)
fill_pos[is.na(fill_pos)] <- 0.5
tile_lum <- rel_lum(ramp_fn(pmin(pmax(fill_pos, 0), 1)))
ink_lum <- rel_lum(matrix(col2rgb("#1a1a1a"), nrow = 1))
fst$label_dark <- (tile_lum + 0.05) / (ink_lum + 0.05) >= 1.05 / (tile_lum + 0.05)
fst$label <- ifelse(is.na(fst$genome_fst), "NA", sprintf("%.3f", fst$genome_fst))

# The pixy run's tag goes in the subtitle, broken after "." so long
# tag-chained folder names fit the plot width
wrap_at_dots <- function(x, width = 60) {
  parts <- strsplit(x, "(?<=\\.)", perl = TRUE)[[1]]
  lines <- character(0)
  cur <- ""
  for (p in parts) {
    if (nchar(cur) > 0 && nchar(cur) + nchar(p) > width) {
      lines <- c(lines, cur)
      cur <- p
    } else {
      cur <- paste0(cur, p)
    }
  }
  paste(c(lines, cur), collapse = "\n")
}
run_name <- basename(dirname(normalizePath(fst_file)))

p <- ggplot(fst, aes(x = col, y = row)) +
  geom_tile(aes(fill = genome_fst), colour = "white", size = 1) +
  geom_text(aes(label = label, colour = label_dark), size = 3.6) +
  scale_fill_gradientn(
    colours = fill_ramp,
    limits = fill_lim,
    na.value = "grey85",
    name = expression(F[ST])
  ) +
  scale_colour_manual(
    values = c("TRUE" = "#1a1a1a", "FALSE" = "white"),
    guide = "none"
  ) +
  scale_x_discrete(position = "top", drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  coord_fixed() +
  labs(
    x = NULL,
    y = NULL,
    title = "Pairwise genome-wide Fst",
    subtitle = wrap_at_dots(run_name)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 11, colour = "#1a1a1a"),
    plot.subtitle = element_text(size = 8, colour = "grey30"),
    legend.title = element_text(size = 11)
  )

# ---- 5. Save the plot -----------------------------------------------------
# Built-in grDevices devices (png/pdf) rather than ggsave, whose add-on
# devices (ragg/Cairo) can fail with "Graphics API version mismatch" on the
# system R.
plot_w <- 0.75 * (n_pop - 1) + 2.2 # inches (+ legend)
plot_h <- 0.75 * (n_pop - 1) + 1.6 # inches (+ title, subtitle, top axis)
ext <- tolower(tools::file_ext(out_file))

if (ext == "pdf") {
  pdf(out_file, width = plot_w, height = plot_h)
} else {
  if (ext != "png") {
    out_file <- paste0(tools::file_path_sans_ext(out_file), ".png")
    message(sprintf(
      "Unrecognised extension; writing a PNG to %s instead.",
      out_file
    ))
  }
  png(out_file, width = plot_w, height = plot_h, units = "in", res = 300)
}
print(p)
invisible(dev.off())

message(sprintf("Saved plot to: %s", normalizePath(out_file, mustWork = FALSE)))
