#!/usr/bin/env Rscript
# Panel c: per-promoter H3K4me3 layer preference, Epigenomic MERFISH (x) versus pooled SPACE-Tag (y).
# Dot area is proportional to the pooled SPACE-Tag fragments in layers 2/3 to 6. Dark blue, >= 100 fragments;
# light blue, 30-99; grey, < 30. Reads the tables written by 05_promoter_layers.py.
#
# Usage: 07_panel_c.R [REPO_DIR]
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
args <- commandArgs(trailingOnly = TRUE)
REPO <- if (length(args)) args[1] else "."
x <- fread(file.path(REPO, "results/tables/panel_c_promoter_values.tsv"))
st <- fread(file.path(REPO, "results/tables/panel_c_spearman.tsv"))
x[, bin := cut(frags, c(-Inf, 29, 99, Inf), labels = c("< 30", "30-99", ">= 100"))]
named <- c("Slc17a6", "Gpr88", "Cux2", "Rorb", "Unc5d", "Fezf2", "Foxp2", "Bcl11b", "Satb2", "Neurod1")
lim <- max(abs(unlist(x[frags >= 30, .(merfish, spacetag)]))) * 1.05

p <- ggplot(x, aes(merfish, spacetag)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = .3) + geom_vline(xintercept = 0, colour = "grey85", linewidth = .3) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "grey55", linewidth = .3) +
  geom_point(data = x[bin == "< 30"], colour = "grey75", size = .9) +
  geom_point(data = x[bin != "< 30"], aes(fill = bin, size = frags), shape = 21, colour = "grey20", stroke = .2) +
  geom_text_repel(data = x[gene %in% named & frags >= 30], aes(label = gene), size = 2.1, fontface = "italic",
                  min.segment.length = 0, segment.size = .2, box.padding = .3, seed = 1) +
  scale_fill_manual(values = c("30-99" = "#9ecae1", ">= 100" = "#08519c"), name = "SPACE-Tag fragments") +
  scale_size_area(max_size = 3.2, guide = "none") + coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  theme_classic(base_size = 7) +
  theme(legend.position = c(.02, .98), legend.justification = c(0, 1), legend.key.size = unit(.25, "cm"),
        legend.background = element_blank(), plot.title = element_text(size = 7.5)) +
  labs(x = "Epigenomic MERFISH log2 (L2/3+L4)/(L5+L6)", y = "H3K4me3 SPACE-Tag log2 (L2/3+L4)/(L5+L6)",
       title = "H3K4me3 layer preference per promoter",
       subtitle = sprintf("Spearman rho = %.2f, n = %d promoters with >= %d fragments", st$spearman_rho, st$n_promoters, st$min_frags))
out <- file.path(REPO, "results/figures/panel_c_promoter_layers.pdf")
ggsave(out, p, width = 3.8, height = 4); cat("wrote", out, "\n")
