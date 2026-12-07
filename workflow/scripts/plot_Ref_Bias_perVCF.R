#!/usr/bin/env Rscript

# ---------------------------------------------------------------------------
# Reference-bias boxplot for one user-specified VCF/BCF
#
# Same plot as plot_Ref_Bias.R, but instead of searching "genotyping*"
# folders for precomputed *.bcf.stats.ref_bias files, it takes one VCF/BCF
# and computes reference bias per sample from it, the same way as the
# bcf_ref_bias_* rules (2a/2b):
#   bcftools stats -s - <vcf>, PSC lines,
#   ref_bias = (2*nRefHom + nHets) / (2*(nRefHom + nNonRefHom + nHets))
# Needs bcftools on PATH.
#
# Each sample is classified as Historical (prefix "OX" or "NHM") or Modern,
# and by country of origin from its prefix:
#   LsSpa -> Spain, LsKaz -> Kazakhstan, LsSwe -> Sweden, else Great Britain.
#
# Output is a single boxplot panel, grouped by Historical vs Modern; every
# sample is overlaid as a point coloured by country.
#
# Usage:
#   Rscript plot_Ref_Bias_perVCF.R <input.vcf|.vcf.gz|.bcf> [output_plot.png]
# ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))

# ---- 1. Arguments ---------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript plot_Ref_Bias_perVCF.R <input.vcf|.vcf.gz|.bcf> [output_plot.png]")
}
vcf_file <- args[1]
out_file <- if (length(args) >= 2) args[2] else "ref_bias_boxplots.png"

if (!file.exists(vcf_file)) {
  stop(sprintf("Input VCF does not exist: %s", vcf_file))
}
if (Sys.which("bcftools") == "") {
  stop("bcftools not found on PATH.")
}

# ---- 2. Per-sample counts from bcftools stats -----------------------------
message(sprintf("Running bcftools stats -s - on %s", vcf_file))
stats <- system2("bcftools", c("stats", "-s", "-", shQuote(vcf_file)), stdout = TRUE)
status <- attr(stats, "status")
if (!is.null(status) && status != 0) {
  stop(sprintf("bcftools stats failed (exit status %s) on %s", status, vcf_file))
}

# PSC columns: PSC, id, sample, nRefHom, nNonRefHom, nHets, ...
psc <- grep("^PSC\t", stats, value = TRUE)
if (length(psc) == 0) {
  stop("No PSC (per-sample) lines in the bcftools stats output.")
}
psc <- do.call(rbind, strsplit(psc, "\t", fixed = TRUE))

# ---- 3. Reference bias per sample -----------------------------------------
n_ref_hom <- as.numeric(psc[, 4])
n_nonref_hom <- as.numeric(psc[, 5])
n_hets <- as.numeric(psc[, 6])

all_data <- data.frame(
  sample = psc[, 3],
  ref_bias = (2 * n_ref_hom + n_hets) /
    (2 * (n_ref_hom + n_nonref_hom + n_hets)),
  stringsAsFactors = FALSE
)
message(sprintf("Computed reference bias for %d sample(s).", nrow(all_data)))

# Historical if the sample starts with OX or NHM, otherwise Modern
all_data$group <- ifelse(grepl("^(OX|NHM)", all_data$sample), "Historical", "Modern")

# Country of origin from the sample prefix (default: Great Britain)
all_data$country <- "Great Britain"
all_data$country[grepl("^LsSpa", all_data$sample)] <- "Spain"
all_data$country[grepl("^LsKaz", all_data$sample)] <- "Kazakhstan"
all_data$country[grepl("^LsSwe", all_data$sample)] <- "Sweden"

# Fix factor orderings for consistent axes and colours
all_data$group <- factor(all_data$group, levels = c("Historical", "Modern"))
all_data$country <- factor(
  all_data$country,
  levels = c("Great Britain", "Spain", "Sweden", "Kazakhstan")
)

# ---- 4. Plot ---------------------------------------------------------------
# Boxplots grouped by Historical vs Modern; every sample overlaid as a point
# coloured by country. outlier.shape = NA avoids drawing outliers twice, since
# all points are already shown.
country_cols <- c(
  "Great Britain" = "#444e86",
  "Spain" = "#ce4717",
  "Sweden" = "#ff7730",
  "Kazakhstan" = "#25eb81"
)

# The VCF name goes in the subtitle, broken after "." so long tag-chained
# names fit the plot width
wrap_at_dots <- function(x, width = 55) {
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

p <- ggplot(all_data, aes(x = group, y = ref_bias)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, fill = "grey95") +
  geom_point(
    aes(colour = country),
    position = position_jitter(width = 0.18, height = 0, seed = 42),
    size = 2.0,
    alpha = 0.8
  ) +
  scale_colour_manual(values = country_cols, drop = FALSE) +
  scale_x_discrete(drop = FALSE) +
  labs(
    x = NULL,
    y = "Reference bias",
    colour = "Country of origin",
    title = "Reference bias by sample type",
    subtitle = wrap_at_dots(basename(vcf_file))
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.subtitle = element_text(size = 9),
    panel.grid.major.x = element_blank()
  )

# ---- 5. Save the plot -----------------------------------------------------
# Write with R's built-in grDevices devices (png/pdf) rather than letting
# ggsave pick an add-on device such as ragg or Cairo. Those add-on devices
# throw "Graphics API version mismatch" when they were compiled against a
# different R version than the one currently running; the built-in devices
# ship with R and cannot mismatch.
plot_w <- 6 # inches (wide enough for the bottom legend)
plot_h <- 5.5 # inches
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
