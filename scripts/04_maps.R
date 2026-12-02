#!/usr/bin/env Rscript
# Panels a and b: anatomical annotation and SPACE-Tag signal at the Epigenomic MERFISH loci, one row per section.
#   left   anatomical region of each spot (manual annotation or Allen CCFv3 registration)
#   right  locus-set and total fragment counts, each smoothed with a Gaussian kernel (sigma = 250 um); their ratio
#          as log2 fold change over the section mean. Dashed line: isocortex, the 0.5 contour of the isocortex
#          indicator smoothed with sigma = 60 um on a 25 um grid.
# Regular Visium geometry: x = array col * 50 um, y = array row * 86.6 um; tiles fill the hexagonal grid.
#
# Usage: 04_maps.R [REPO_DIR]
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrastr); library(patchwork) })
args <- commandArgs(trailingOnly = TRUE)
REPO <- if (length(args)) args[1] else "."
SP <- file.path(REPO, "data/spacetag/spots"); CN <- file.path(REPO, "data/spacetag/counts")
OUT <- file.path(REPO, "results/figures"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# section, mark, annotation source, colour limit of the log2 fold change. The published limits are, per mark, the largest
# absolute 1st or 99th percentile of the smoothed log2 fold change over a wider set of sections, so they are fixed here.
SEC <- data.table(section = c("H3K27ac_S1", "H3K4me3_S1"), mark = c("H3K27ac", "H3K4me3"),
                  annot = c("Manual annotation", "Allen CCFv3 registration"),
                  loci = c("139 enhancers +/-1 kb", "127 promoters"),
                  lim = c(0.4878, 0.5601))

KEEP <- c("Isocortex", "HPF", "TH", "HY", "STR", "PAL", "CTXsp", "AMY", "OLF", "fiber tracts")
RORD <- c("TH", "HPF", "OLF", "CTXsp", "AMY", "HY", "PAL", "fiber tracts", "Isocortex", "STR")
ACOL <- c(TH = "#A14F4D", HPF = "#EF8636", OLF = "#C4D690", CTXsp = "#D57DBE", AMY = "#D57DBE", HY = "#8D69B8",
          PAL = "#8C8FAB", "fiber tracts" = "#519E3E", Isocortex = "#D8D8D8", STR = "#58BBCC", other = "#F2F2F2")
ALAB <- c(TH = "Thalamus", HPF = "Hippocampus", OLF = "Olfactory areas", CTXsp = "Cortical subplate", AMY = "Amygdala",
          HY = "Hypothalamus", PAL = "Pallidum", "fiber tracts" = "Fiber tracts", Isocortex = "Isocortex",
          STR = "Striatum", other = "Other")

gauss <- function(x, y, sig) { W <- exp(-(outer(x, x, "-")^2 + outer(y, y, "-")^2) / (2 * sig^2)); W[W < 1e-3] <- 0; W }

iso_contour <- function(d) {      # smoothed isocortex indicator on a 25 um grid, 0 more than 80 um from any spot
  gx <- seq(min(d$px) - 150, max(d$px) + 150, by = 25); gy <- seq(min(d$py) - 150, max(d$py) + 150, by = 25)
  G <- CJ(gx = gx, gy = gy); ind <- as.numeric(d$region == "Isocortex"); v <- numeric(nrow(G))
  for (ch in split(seq_len(nrow(G)), ceiling(seq_len(nrow(G)) / 4000))) {
    W <- exp(-(outer(G$gx[ch], d$px, "-")^2 + outer(G$gy[ch], d$py, "-")^2) / (2 * 60^2))
    near <- rowSums(W > exp(-(80^2) / (2 * 60^2))) > 0
    v[ch] <- ifelse(near, (W %*% ind) / pmax(rowSums(W), 1e-12), 0) }
  G[, v := v]; G }

prep <- function(s) {
  d <- merge(fread(file.path(SP, paste0(s, "_spots.tsv.gz"))),
             fread(file.path(CN, paste0(s, "_spot_counts.tsv.gz"))), by = "barcode")
  d[!region %in% KEEP | is.na(region), region := "other"]
  d[, region := factor(region, levels = c(RORD, "other"))]
  d[, `:=`(x = col * 50, y = row * 86.60254)]
  # orient every section the same way: hippocampus above thalamus, midline on the left
  fy <- if (mean(d[region == "HPF", y]) > mean(d[region == "TH", y])) -1 else 1
  fx <- if (mean(d[region == "TH", x]) < mean(d$x)) -1 else 1
  d[, `:=`(px = fx * x, py = fy * y)]
  W <- gauss(d$x, d$y, 250)
  f0 <- sum(d$locus_frags) / sum(d$total_frags)
  d[, lfc := as.numeric(log2((W %*% locus_frags) / (W %*% total_frags) / f0))]
  list(d = d, grid = iso_contour(d))
}

th <- list(scale_y_reverse(), coord_fixed(), theme_void(base_size = 7),
           theme(plot.title = element_text(size = 7, hjust = .5), legend.position = "bottom",
                 legend.key.height = unit(.12, "cm"), legend.key.width = unit(.55, "cm"),
                 legend.title = element_text(size = 6), legend.text = element_text(size = 5.5),
                 legend.title.position = "top"))
tile <- function(p) p + rasterise(geom_tile(width = 100, height = 86.61), dpi = 300)

row_plot <- function(r) {
  x <- prep(r$section); d <- x$d
  cat(sprintf("%s: %d spots, %d fragments, %d in the locus set; log2 fold change 1-99%% range %.3f to %.3f\n",
              r$section, nrow(d), sum(d$total_frags), sum(d$locus_frags), quantile(d$lfc, .01), quantile(d$lfc, .99)))
  p1 <- tile(ggplot(d, aes(px, py, fill = region))) +
    scale_fill_manual(values = ACOL, labels = ALAB, drop = TRUE, name = NULL) + th +
    guides(fill = guide_legend(nrow = 3, keywidth = unit(.2, "cm"), keyheight = unit(.2, "cm"))) +
    labs(title = sprintf("%s\n%s", r$section, r$annot))
  p2 <- tile(ggplot(d, aes(px, py, fill = lfc))) +
    geom_contour(data = x$grid, aes(gx, gy, z = v), breaks = .5, inherit.aes = FALSE,
                 colour = "grey10", linewidth = .3, linetype = "22") +
    scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0,
                         limits = c(-r$lim, r$lim), oob = scales::squish, name = "log2 fold change vs section mean") +
    th + labs(title = sprintf("%s\nGaussian sigma 250 um", r$loci))
  wrap_plots(p1, p2, nrow = 1)
}

rows <- lapply(seq_len(nrow(SEC)), function(i) wrap_elements(row_plot(SEC[i])))
p <- wrap_plots(rows, ncol = 1) + plot_annotation(tag_levels = "a")
out <- file.path(OUT, "panels_ab_maps.pdf")
ggsave(out, p, width = 6.4, height = 6.4); cat("wrote", out, "\n")
