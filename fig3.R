#!/usr/bin/env Rscript
# =============================================================================
# Fig 3 | Cross-compartment taxonomic correspondence and co-variation
#
# Panel a: Venn diagrams 
# Panel b: Paired co-detection rates and median abundances for the three
#           shared differential species (Blautia_obeum, Evtepia_gabavorous,
#           Streptococcus_salivarius)
# Panel c: Per-participant Spearman correlation between paired plasma and
#           fecal relative-abundance vectors across the 86 shared species
# Panel d: Empirical null distributions from within-group permutations
# Panel e: Heatmap of Spearman correlations between 12 plasma and 81 fecal differential species

# =============================================================================

suppressPackageStartupMessages({
  library(VennDiagram)
  library(readxl)
  library(grid)
  library(patchwork)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(pheatmap)
  library(RColorBrewer)
})

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(2026)

BASE_DIR <- "."
FIG_DIR  <- file.path(BASE_DIR, "figures")
TBL_DIR  <- file.path(BASE_DIR, "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

GROUP_COLORS <- c("HC" = "#2878B5", "SCZ" = "#C82423")
SHARED_SPECIES <- c("Blautia_obeum", "Evtepia_gabavorous", "Streptococcus_salivarius")

# =============================================================================
# Panel a: Venn diagrams
# =============================================================================
stool_spp  <- read_excel(file.path(BASE_DIR, "species.xlsx"), sheet = 1,
                         col_names = FALSE)[[1]]
cfrna_spp  <- read_excel(file.path(BASE_DIR, "species.xlsx"), sheet = 2,
                         col_names = FALSE)[[1]]
stool_diff <- read_excel(file.path(BASE_DIR, "species.xlsx"), sheet = 3,
                         col_names = FALSE)[[1]]
cfrna_diff <- read_excel(file.path(BASE_DIR, "species.xlsx"), sheet = 4,
                         col_names = FALSE)[[1]]

stool_spp  <- stool_spp[!is.na(stool_spp)  & stool_spp  != ""]
cfrna_spp  <- cfrna_spp[!is.na(cfrna_spp)  & cfrna_spp  != ""]
stool_diff <- stool_diff[!is.na(stool_diff) & stool_diff != ""]
cfrna_diff <- cfrna_diff[!is.na(cfrna_diff) & cfrna_diff != ""]

futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")

draw_venn <- function(set1, set2, name1, name2, col1, col2) {
  draw.pairwise.venn(
    area1      = length(set1),
    area2      = length(set2),
    cross.area = length(intersect(set1, set2)),
    category   = c(name1, name2),
    col        = "black",
    fill       = c(col1, col2),
    alpha      = 0.45,
    cex        = c(3, 2.8, 2.4),
    cat.cex    = c(1.3, 1.3),
    cat.col    = c(col1, col2),
    cat.pos    = c(-30, 30),
    cat.dist   = c(0.05, 0.05),
    margin     = 0.08,
    scaled     = FALSE,
    print.mode = "raw"
  )
}

# Panel a top: input matrices overlap (Fecal input vs cfRNA input)
pdf(file.path(FIG_DIR, "venn1_input_matrices.pdf"), width = 5, height = 5)
grid.draw(draw_venn(stool_spp, cfrna_spp, "Fecal input", "cfRNA input",
                    "#377EB8", "#FF7F00"))
dev.off()
png(file.path(FIG_DIR, "venn1_input_matrices.png"),
    width = 5, height = 5, units = "in", res = 300, bg = "transparent")
grid.draw(draw_venn(stool_spp, cfrna_spp, "Fecal input", "cfRNA input",
                    "#377EB8", "#FF7F00"))
dev.off()

# Panel a bottom: differential subsets overlap
pdf(file.path(FIG_DIR, "venn2_diff_analyses.pdf"), width = 5, height = 5)
grid.draw(draw_venn(stool_diff, cfrna_diff, "Fecal diff", "cfRNA diff",
                    "#B1B6D3", "#F89999"))
dev.off()
png(file.path(FIG_DIR, "venn2_diff_analyses.png"),
    width = 5, height = 5, units = "in", res = 300, bg = "transparent")
grid.draw(draw_venn(stool_diff, cfrna_diff, "Fecal diff", "cfRNA diff",
                    "#B1B6D3", "#F89999"))
dev.off()

cat("Panel a saved\n")

# =============================================================================
# Panel b: paired co-detection + median abundance for the three species
# =============================================================================
metadata <- read.table(file.path(BASE_DIR, "metadata.txt"), header = TRUE,
                       sep = "\t", stringsAsFactors = FALSE)
colnames(metadata)[1] <- "sample"

stool <- read.table(file.path(BASE_DIR, "3_species_stool_abun.txt"),
                    header = TRUE, sep = "\t", check.names = FALSE,
                    stringsAsFactors = FALSE)
cfrna <- read.table(file.path(BASE_DIR, "3_species_cfrna_abun.txt"),
                    header = TRUE, sep = "\t", check.names = FALSE,
                    stringsAsFactors = FALSE)

species_order <- SHARED_SPECIES[SHARED_SPECIES %in% colnames(stool) &
                                SHARED_SPECIES %in% colnames(cfrna)]

common_samples <- intersect(stool$sample, cfrna$sample)
stool_mat <- as.matrix(stool[match(common_samples, stool$sample), species_order, drop = FALSE])
cfrna_mat <- as.matrix(cfrna[match(common_samples, cfrna$sample), species_order, drop = FALSE])
rownames(stool_mat) <- common_samples
rownames(cfrna_mat) <- common_samples

group_info <- metadata$Group[match(common_samples, metadata$sample)]
names(group_info) <- common_samples

stat_fun <- median
stat_label <- "Median"

results <- data.frame()
for (sp in species_order) {
  for (grp in c("HC", "SCZ")) {
    idx <- which(group_info == grp); n_total <- length(idx)
    stool_pos <- stool_mat[idx, sp] > 0
    cfrna_pos <- cfrna_mat[idx, sp] > 0
    co_detect <- sum(stool_pos & cfrna_pos)
    co_rate   <- co_detect / n_total
    stool_vals <- stool_mat[idx, sp][stool_pos]
    cfrna_vals <- cfrna_mat[idx, sp][cfrna_pos]
    stool_val <- if (length(stool_vals) > 0) stat_fun(stool_vals) else 0
    cfrna_val <- if (length(cfrna_vals) > 0) stat_fun(cfrna_vals) else 0
    results <- rbind(results, data.frame(
      species = sp, Group = grp, co_detect_rate = co_rate,
      stool_value = stool_val, cfrna_value = cfrna_val,
      n_total = n_total, n_co_detect = co_detect, stringsAsFactors = FALSE))
  }
}

results$species <- factor(results$species, levels = species_order)
results <- results %>%
  mutate(log10_stool = log10(stool_value + 1e-5),
         log10_cfrna = log10(cfrna_value + 1e-5))

my_theme <- theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = 8, face = "italic", color = "black"),
        axis.text.x = element_text(size = 7),
        strip.text = element_text(size = 10, face = "bold"),
        legend.position = "bottom",
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        plot.title = element_text(size = 11, face = "bold", hjust = 0.5))
no_y_theme <- theme(axis.text.y = element_blank(),
                    axis.ticks.y = element_blank(),
                    axis.title.y = element_blank())

rate_xmax <- ceiling(max(results$co_detect_rate) * 100 / 10) * 10
if (rate_xmax == 0) rate_xmax <- 100

p1 <- ggplot(results, aes(x = co_detect_rate * 100, y = species, color = Group)) +
  geom_point(size = 2, alpha = 0.85, position = position_dodge(width = 0.6)) +
  scale_color_manual(values = GROUP_COLORS, name = NULL) +
  scale_x_continuous(limits = c(0, rate_xmax)) +
  labs(title = "Paired Co-detection Rate", x = "Co-detection Rate (%)",
       y = NULL, color = "Group") + my_theme

p2 <- ggplot(results, aes(x = log10_stool, y = species, fill = Group)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
  scale_fill_manual(values = GROUP_COLORS, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  labs(title = paste0(stat_label, " Abundance in fecal"),
       x = expression(log[10]~"(RA + 1e-5)"), y = NULL, fill = "Group") +
  my_theme + no_y_theme

p3 <- ggplot(results, aes(x = log10_cfrna, y = species, fill = Group)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.85) +
  scale_fill_manual(values = GROUP_COLORS, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  labs(title = paste0(stat_label, " Abundance in cfRNA"),
       x = expression(log[10]~"(RA + 1e-5)"), y = NULL, fill = "Group") +
  my_theme + no_y_theme

combined_plot <- wrap_plots(p1, p2, p3, ncol = 3, guides = "collect") &
  theme(legend.direction = "vertical", legend.position = "right")

out_pdf <- file.path(FIG_DIR, "3species_species_codetection_2_median.pdf")
out_png <- file.path(FIG_DIR, "3species_species_codetection_2_median.png")


ggsave(out_pdf, plot = combined_plot, width = 9, height = 3)
ggsave(out_png, plot = combined_plot, width = 9, height = 3, dpi = 300)
cat("Panel b saved\n")

# =============================================================================
# Panel c: per-participant Spearman correlation across the 86 shared species
# =============================================================================
shared <- scan(file.path(BASE_DIR, "shared_species_list.txt"),
               what = character(), quiet = TRUE)

stool <- read.table(file.path(BASE_DIR, "stool_species_diff_input.tsv"),
                    header = TRUE, sep = "\t", check.names = FALSE,
                    stringsAsFactors = FALSE)
cfrna <- read.table(file.path(BASE_DIR, "metaphlan_main_diff_input.tsv"),
                    header = TRUE, sep = "\t", check.names = FALSE,
                    stringsAsFactors = FALSE)

stool_spp <- intersect(shared, colnames(stool))
cfrna_spp <- intersect(paste0("s__", shared), colnames(cfrna))
cfrna_clean <- sub("^s__", "", cfrna_spp)
species_use <- intersect(stool_spp, cfrna_clean)

common_samples <- intersect(stool$sample, cfrna$sample)
stool_idx <- match(common_samples, stool$sample)
cfrna_idx <- match(common_samples, cfrna$sample)

stool_mat <- as.matrix(stool[stool_idx, species_use])
cfrna_mat <- as.matrix(cfrna[cfrna_idx, paste0("s__", species_use)])
colnames(cfrna_mat) <- species_use

group_info <- metadata[match(common_samples, metadata$sample), "Group"]

cor_results <- data.frame(sample = common_samples, Group = group_info,
                          spearman_r = NA_real_, p_value = NA_real_,
                          stringsAsFactors = FALSE)
for (i in seq_along(common_samples)) {
  s_vec <- stool_mat[i, ]; c_vec <- cfrna_mat[i, ]
  keep <- (s_vec > 0) | (c_vec > 0)
  if (sum(keep) >= 5) {
    ct <- cor.test(s_vec[keep], c_vec[keep], method = "spearman")
    cor_results$spearman_r[i] <- ct$estimate
    cor_results$p_value[i]    <- ct$p.value
  }
}
cor_results <- cor_results[!is.na(cor_results$spearman_r), ]

hc_r  <- cor_results$spearman_r[cor_results$Group == "HC"]
scz_r <- cor_results$spearman_r[cor_results$Group == "SCZ"]
wt <- wilcox.test(hc_r, scz_r)

group_colors_c <- c("HC" = "#8CDACC", "SCZ" = "#9473B7")
p_c <- ggplot(cor_results, aes(x = Group, y = spearman_r, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.5, color = "grey30") +
  scale_fill_manual(values = group_colors_c) +
  stat_compare_means(method = "wilcox.test", label.x = 1.3) +
  labs(title = "Paired fecal-cfRNA Spearman Correlation",
       subtitle = sprintf("%d shared species; n=%d; p=%.4f",
                          length(species_use), nrow(cor_results), wt$p.value),
       x = NULL, y = "Spearman's rho") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5, size = 10),
        plot.subtitle = element_text(hjust = 0.5, size = 9))

ggsave(file.path(FIG_DIR, "paired_correlation_SCZ_vs_HC.pdf"),
       p_c, width = 4, height = 3)
ggsave(file.path(FIG_DIR, "paired_correlation_SCZ_vs_HC.png"),
       p_c, width = 4, height = 3, dpi = 300)
write.table(cor_results, file.path(FIG_DIR, "paired_correlation_per_sample.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Panel c saved\n")

# =============================================================================
# Panel d: within-group permutation null distributions
# =============================================================================
calc_rho <- function(s_mat, c_mat) {
  n <- nrow(s_mat); rho <- numeric(n)
  for (i in seq_len(n)) {
    s_vec <- s_mat[i, ]; c_vec <- c_mat[i, ]
    keep <- (s_vec > 0) | (c_vec > 0)
    if (sum(keep) >= 5) {
      rho[i] <- cor(s_vec[keep], c_vec[keep], method = "spearman")
    } else {
      rho[i] <- NA
    }
  }
  rho[!is.na(rho)]
}

group_vec_p <- metadata[match(common_samples, metadata$sample), "Group"]

run_group_permutation <- function(grp_name, n_perm = 10000) {
  grp_idx <- which(group_vec_p == grp_name)
  s_mat <- stool_mat[grp_idx, ]
  c_mat <- cfrna_mat[grp_idx, ]
  n_grp <- length(grp_idx)

  real_rho <- calc_rho(s_mat, c_mat)

  set.seed(42)
  perm_means <- numeric(n_perm)
  for (k in seq_len(n_perm)) {
    idx_perm <- sample(n_grp)
    tmp_rho <- calc_rho(s_mat, c_mat[idx_perm, ])
    perm_means[k] <- mean(tmp_rho)
  }
  real_mean <- mean(real_rho)
  p_val <- sum(perm_means >= real_mean) / n_perm

  cat(sprintf("\n=== %s (n=%d) ===\n", grp_name, length(real_rho)))
  cat(sprintf("Real rho = %.4f\n", real_mean))
  cat(sprintf("Perm rho = %.4f +/- %.4f\n",
              mean(perm_means), sd(perm_means)))
  cat(sprintf("p = %.4f\n", p_val))

  list(real_rho = real_rho, perm_means = perm_means,
       real_mean = real_mean, p_value = p_val,
       n_grp = length(real_rho), group = grp_name)
}

res_HC  <- run_group_permutation("HC")
res_SCZ <- run_group_permutation("SCZ")

group_colors_d <- c("HC" = "#8CDACC", "SCZ" = "#9473B7")

make_hist_plot <- function(res) {
  df <- data.frame(mean_rho = res$perm_means)
  ggplot(df, aes(x = mean_rho)) +
    geom_histogram(fill = "grey70", color = "grey40", bins = 30, alpha = 0.8) +
    geom_vline(xintercept = res$real_mean,
               color = group_colors_d[res$group], linewidth = 1.8) +
    annotate("text", x = res$real_mean, y = Inf,
             label = sprintf("Real rho = %.3f\np = %.3f",
                             res$real_mean, res$p_value),
             hjust = -0.1, vjust = 2, color = group_colors_d[res$group],
             size = 3.5, fontface = "bold") +
    labs(title = sprintf("%s (n=%d)", res$group, res$n_grp),
         x = "Mean Spearman rho", y = "Frequency") +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
}

ggsave(file.path(FIG_DIR, "Mean Spearman rho_hc.pdf"),
       make_hist_plot(res_HC), width = 4, height = 3)
ggsave(file.path(FIG_DIR, "Mean Spearman rho_hc.png"),
       make_hist_plot(res_HC), width = 4, height = 3, dpi = 300)
ggsave(file.path(FIG_DIR, "Mean Spearman rho_scz.pdf"),
       make_hist_plot(res_SCZ), width = 4, height = 3)
ggsave(file.path(FIG_DIR, "Mean Spearman rho_scz.png"),
       make_hist_plot(res_SCZ), width = 4, height = 3, dpi = 300)
cat("Panel d saved\n")

# =============================================================================
# Panel e: Heatmap of Spearman correlations between 12 plasma and 81 fecal differential species
# =============================================================================
rho_t <- as.matrix(read.delim(file.path(TBL_DIR, "cross_compartment_rho.tsv"),
                              sep = "\t", row.names = 1, check.names = FALSE))
sig   <- as.matrix(read.delim(file.path(TBL_DIR, "cross_compartment_sig.tsv"),
                              sep = "\t", row.names = 1, check.names = FALSE))
lim_r <- max(abs(rho_t), na.rm = TRUE)

ann_row <- data.frame(Compartment = rep("Plasma", nrow(rho_t)),
                      row.names = rownames(rho_t))
ann_col <- data.frame(Compartment = rep("Fecal", ncol(rho_t)),
                      row.names = colnames(rho_t))
ann_colors <- list(Compartment = c(Fecal = "#00A86B", Plasma = "#1B4F8A"))

rho_cols <- colorRampPalette(c("#1B4F8A", "white", "#A52A2A"))(100)

n_row <- nrow(rho_t); n_col <- ncol(rho_t)
W <- max(2600, 1500 + 30 * n_col)
H <- max(800,  350 + 42 * n_row)

png(file.path(FIG_DIR, "heatmap_diff_filtered_landscape_ALL.png"),
    width = W, height = H, res = 170)
pheatmap(rho_t, color = rho_cols,
         breaks = seq(-lim_r, lim_r, length.out = 101),
         cluster_cols = TRUE, cluster_rows = TRUE,
         clustering_method = "ward.D2",
         annotation_row = ann_row, annotation_col = ann_col,
         annotation_colors = ann_colors,
         annotation_legend = TRUE,
         annotation_names_row = FALSE, annotation_names_col = FALSE,
         show_rownames = TRUE, show_colnames = TRUE,
         fontsize_row = 13,
         fontsize_col = max(5, 300 / n_col),
         display_numbers = sig, number_color = "black",
         fontsize_number = 14, main = "", fontsize = 11)
dev.off()

pdf(file.path(FIG_DIR, "heatmap_diff_filtered_landscape_ALL.pdf"),
    width = W / 170 * 72 / 96, height = H / 170 * 72 / 96)
pheatmap(rho_t, color = rho_cols,
         breaks = seq(-lim_r, lim_r, length.out = 101),
         cluster_cols = TRUE, cluster_rows = TRUE,
         clustering_method = "ward.D2",
         annotation_row = ann_row, annotation_col = ann_col,
         annotation_colors = ann_colors,
         annotation_legend = TRUE,
         annotation_names_row = FALSE, annotation_names_col = FALSE,
         show_rownames = TRUE, show_colnames = TRUE,
         fontsize_row = 13,
         fontsize_col = max(5, 300 / n_col),
         display_numbers = sig, number_color = "black",
         fontsize_number = 14, main = "", fontsize = 11)
dev.off()

cat(sprintf("[ALL] %d plasma rows x %d stool cols; *%d **%d ***%d\n",
            n_row, n_col, sum(sig == "*"), sum(sig == "**"),
            sum(sig == "***")))
cat("Panel e saved\n")

cat("\n[DONE] Fig 3 panels generated\n")