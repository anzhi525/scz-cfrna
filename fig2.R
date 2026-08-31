#!/usr/bin/env Rscript
# =============================================================================
# Fig 2 | Fecal microbial diversity, taxonomic structure, and differential
#         abundance
#
# Panel a: Shannon and Simpson indices in SCZ vs HC (half-violin + boxplot +
#          jitter)
# Panel b: PCoA of Bray-Curtis dissimilarities with marginal histograms,
#          PERMANOVA test
# Panel c: Top-20 species composition (stacked bar by group)
# Panel d: Volcano plot of species-level differential abundance (MaAsLin2,
#          BH-adjusted q-values)

# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggsci)
  library(ggsignif)
  library(ggpubr)
  library(ggExtra)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(reshape2)
  library(RColorBrewer)
  library(vegan)
  library(cluster)
})

options(stringsAsFactors = FALSE)

BASE_DIR <- "."
OUT_DIR  <- file.path(BASE_DIR, "gexinghua")
TEM_DIR  <- file.path(BASE_DIR, "tem")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TEM_DIR, recursive = TRUE, showWarnings = FALSE)

pl2    <- c("HC", "SCZ")
cl     <- "species"
pl_lbl <- "HC  SCZ"
level_s <- pl2

# =============================================================================
# Panel a: Alpha diversity (Shannon / Simpson / InvSimpson)
#          half-violin + boxplot + jitter + Wilcoxon significance bar
# =============================================================================
metadata_a <- read.table(file.path(BASE_DIR, "metadata.txt"), header = TRUE,
                         row.names = 1, sep = "\t", comment.char = "",
                         check.names = FALSE, quote = "",
                         stringsAsFactors = FALSE)
metadata00 <- subset(metadata_a, Group %in% pl2)
metadata00 <- metadata00[order(metadata00$Group, decreasing = TRUE), , drop = FALSE]

index_list <- c("Shannon", "Simpson", "InvSimpson")

alpha_csv <- file.path(TEM_DIR, paste0("alpha.", cl, ".", pl_lbl, ".csv"))
otutab_a <- read.table(alpha_csv, header = TRUE, row.names = 1, sep = ",",
                       quote = "", comment.char = "")
otutab_a <- otutab_a[rownames(metadata00), ]

for (index1 in index_list) {
  df <- cbind(otutab_a[rownames(metadata00), index1], metadata00)
  colnames(df) <- c("id", "group", "gender", "age")
  df$group <- factor(df$group, levels = level_s, ordered = TRUE)

  p <- ggplot(df, aes(group, id, fill = group)) +
    geom_flat_violin(aes(fill = group),
                     position = position_nudge(x = .25),
                     color = "black", alpha = 0.4) +
    geom_jitter(position = position_jitter(0.15), size = 4, alpha = 0.4,
                aes(color = group, shape = group), na.rm = TRUE,
                inherit.aes = TRUE) +
    geom_boxplot(width = 0.1, position = position_nudge(x = 0.25),
                 fill = "white", size = 0.5) +
    geom_signif(
      comparisons = list(c("HC", "SCZ")),
      test = "wilcox.test",
      map_signif_level = TRUE,
      color = "black"
    ) +
    labs(x = "", y = paste0(index1, " index in Species level")) +
    scale_color_aaas(a = 0.55) +
    scale_fill_aaas(a = 0.55) +
    theme_bw() +
    theme(
      axis.title = element_text(size = 20, face = "bold", colour = "black"),
      legend.position = "bottom",
      panel.grid = element_blank(),
      text = element_text(family = "sans", size = 10, colour = "black"),
      axis.text.y = element_text(family = "sans", size = 20,
                                 colour = "black"),
      axis.text.x = element_text(size = 20, hjust = 0.5,
                                 colour = "black", vjust = 0.5,
                                 family = "sans")
    )

  ggsave(file.path(OUT_DIR, paste0(index1, ".1.pdf")), p,
         width = 80, height = 140, units = "mm")
  ggsave(file.path(OUT_DIR, paste0(index1, ".1.png")), p,
         width = 80, height = 140, units = "mm")
}
cat("Panel a saved\n")

# =============================================================================
# Panel b: PCoA of Bray-Curtis dissimilarities, with marginal histograms
#          and PERMANOVA label
# =============================================================================
otutab_b <- read.table(file.path(BASE_DIR,
                                 "merged_abundance_table_species_clean.txt"),
                       header = TRUE, row.names = 1, sep = "\t",
                       quote = "", comment.char = "", check.names = FALSE)
otutab_b <- otutab_b[, rownames(metadata00)]
otutab_b <- otutab_b[which(rowSums(otutab_b) > 0), ]
Transp_otu <- t(otutab_b)

bray_dis  <- vegdist(Transp_otu, method = "bray")
bray_dis1 <- as.matrix(bray_dis)

idx <- rownames(metadata00) %in% rownames(bray_dis1)
metadata_b <- metadata00[idx, , drop = FALSE]
metadata1 <- as.data.frame(lapply(metadata_b, as.character),
                           stringsAsFactors = FALSE)
rownames(metadata1) <- rownames(metadata_b)
bray_dis1 <- bray_dis1[rownames(metadata1), rownames(metadata1)]

sampFile <- as.data.frame(metadata_b[, "Group"],
                          row.names = row.names(metadata1))

pcoa  <- cmdscale(bray_dis1, k = 3, eig = TRUE)
points <- as.data.frame(pcoa$points)
eig    <- pcoa$eig

points1 <- cbind(points, sampFile)
colnames(points1) <- c("V1", "V2", "V3", "Group")
points1$Group <- factor(points1$Group, levels = level_s, ordered = TRUE)



otu_adonis  <- adonis2(as.formula(paste0("t(count) ~",
                                         paste0(colnames(metadata_b),
                                                collapse = "+"))),
                       data = metadata00, permutations = 9999,
                       method = "bray", by = "margin")

# P-value for the Group term of the adjusted model (fall back to the
# unadjusted model if the Group row is not found).
pval_perm <- otu_adonis["Group", "Pr(>F)"]
if (is.na(pval_perm)) pval_perm <- otu_adonis$`Pr(>F)`[1]

xline <- 1; yline <- 2
p0 <- ggplot(points1, aes(x = V1, y = V2, color = Group)) +
  geom_point(alpha = 0.68, size = 3, shape = 16) +
  labs(x = paste("PCo ", xline, " (",
                 format(100 * eig[xline] / sum(eig), digits = 4), "%)",
                 sep = ""),
       y = paste("PCo ", yline, " (",
                 format(100 * eig[yline] / sum(eig), digits = 4), "%)",
                 sep = ""),
       color = "Group") +
  theme_bw() +
  theme(plot.title = element_text(size = 20, face = "bold",
                                  colour = "black"),
        axis.text.y = element_text(family = "sans", size = 12,
                                   colour = "black"),
        axis.text.x = element_text(size = 12, family = "sans",
                                   colour = "black"),
        axis.title = element_text(size = 12, face = "bold",
                                  colour = "black"),
        legend.text = element_text(family = "sans", size = 9,
                                   colour = "black"),
        legend.position = "left") +
  stat_ellipse(level = 0.10) +
  scale_color_aaas(a = 0.55) +
  scale_fill_aaas(a = 0.55)

p1 <- p0 + ggtext::geom_richtext(
  aes(vjust = 1.1, hjust = 1.05,
      x = Inf, y = Inf,
      label = paste('PERMANOVA: <p>\n  p-value = ',
                    pval_perm, sep = "")),
  size = 3, family = "sans", colour = "black"
)

# Histogram marginal version (panel b uses type = "histogram")
p4 <- ggMarginal(p1, type = "histogram", groupColour = TRUE,
                 groupFill = TRUE, alpha = 0.5)
ggsave(file.path(OUT_DIR, paste0("PCoA of ", cl, ".4.pdf")), p4,
       width = 160, height = 120, units = "mm")
ggsave(file.path(OUT_DIR, paste0("PCoA of ", cl, ".4.png")), p4,
       width = 160, height = 120, units = "mm")
cat("Panel b saved\n")

# =============================================================================
# Panel c: Top-20 species composition (stacked bar by group)
# =============================================================================
source_tax_stackplot <- function() {

  tax_stackplot <- function(otutab, data = "raw", metadata,
                            topN = 8, groupID = "Group",
                            style = "group", txt = "T",
                            level_s = c("control", "alcohol", "alcoholism"),
                            index = "species", color = "Set3") {
    if (data == "raw") {
      dir.create("tem", recursive = TRUE)
      idx <- rownames(metadata) %in% colnames(otutab)
      metadata <- metadata[idx, , drop = FALSE]
      otutab   <- otutab[, rownames(metadata)]
      otutab   <- otutab[which(rowSums(otutab) > 0), ]
      sampFile <- as.data.frame(metadata[, groupID],
                                row.names = row.names(metadata))
      colnames(sampFile)[1] <- "group"
      mean_sort <- as.data.frame(otutab[(order(-rowSums(otutab))), ])
      idx2 <- grepl("unassigned|unclassified|unknown", rownames(mean_sort),
                    ignore.case = TRUE)
      mean_sort <- rbind(mean_sort[!idx2, ], mean_sort[idx2, ])
      other    <- colSums(mean_sort[topN:dim(mean_sort)[1], ])
      bartxt   <- mean_sort[1:topN, ]
      mean_sort <- mean_sort[1:(topN - 1), ]
      mean_sort <- rbind(mean_sort, other)
      rownames(mean_sort)[topN] <- "Other"
      merge_tax <- mean_sort

      if (txt == "T") {
        bartxt <- na.omit(bartxt)
        write.table("Index\t",
                   file = paste0("tem/duidietop.", index, ".sample.txt"),
                   append = FALSE, quote = FALSE, eol = "",
                   row.names = FALSE, col.names = FALSE)
        write.table(bartxt,
                   file = paste0("tem/duidietop.", index, ".sample.txt"),
                   append = TRUE, quote = FALSE, sep = "\t", eol = "\n",
                   na = "NA", dec = ".")
      }

      if (style == "group") {
        mat_t <- t(merge_tax)
        mat_t2 <- merge(sampFile, mat_t, by = "row.names")
        mat_t2 <- mat_t2[, c(-1)]
        mat_mean <- aggregate(mat_t2[, -1], by = mat_t2[1], FUN = mean)
        mat_mean_final <- do.call(rbind, mat_mean)[-1, ]
        colnames(mat_mean_final) <- mat_mean$group
        mat_mean_final <- as.data.frame(mat_mean_final)
        mat_mean_final$Taxonomy <- rownames(mat_mean_final)
        data_all <- as.data.frame(melt(mat_mean_final, id.vars = "Taxonomy"))
        data_all$Taxonomy <- factor(data_all$Taxonomy,
                                    levels = rownames(mat_mean_final))
        data_all$value <- as.numeric(data_all$value)
        data_all$variable <- factor(data_all$variable,
                                    levels = level_s, ordered = TRUE)

        write.table("Index\t",
                   file = paste0("tem/duidietop.", index, ".group.txt"),
                   append = FALSE, quote = FALSE, eol = "",
                   row.names = FALSE, col.names = FALSE)
        write.table(data_all,
                   file = paste0("tem/duidietop.", index, ".group.txt"),
                   append = TRUE, quote = FALSE, sep = "\t", eol = "\n",
                   na = "NA", dec = ".")

        p <- ggplot(data_all, aes(x = variable, y = value, fill = Taxonomy)) +
          geom_bar(stat = "identity", width = 0.5, col = "black",
                   size = 1) +
          xlab("Groups") + ylab("Relative abundance(%)") +
          theme_classic() +
          theme(panel.grid = element_blank(),
                axis.text.y = element_text(family = "sans", size = 10,
                                           colour = "black"),
                axis.text.x = element_text(family = "sans", size = 7,
                                           colour = "black"),
                axis.title = element_text(size = 12, face = "bold",
                                          colour = "black"),
                axis.line = element_line(colour = "black", size = 0.75),
                legend.text = element_text(family = "sans", size = 8,
                                           face = "italic",
                                           colour = "black"),
                legend.key.size = unit(15, "pt"),
                legend.position = "right",
                legend.title = element_text(family = "sans", size = 12,
                                            face = "bold",
                                            colour = "black")) +
          guides(fill = guide_legend(ncol = 1)) +
          labs(fill = paste("Top", topN, "of", index, sep = " "))
        p
        if (color == "Set1") {
          getPalette <- colorRampPalette(brewer.pal(12, "Set1"))
          p <- p + scale_fill_manual(values = getPalette(topN))
        }
        if (color == "Set2") {
          getPalette <- colorRampPalette(brewer.pal(12, "Set2"))
          p <- p + scale_fill_manual(values = getPalette(topN))
        }
        if (color == "Set3") {
          getPalette <- colorRampPalette(brewer.pal(12, "Set3"))
          p <- p + scale_fill_manual(values = getPalette(topN))
        }
        p
      }
      p
    }
    p
  }
  tax_stackplot
}
tax_stackplot <- source_tax_stackplot()

otutab_c <- read.table(file.path(BASE_DIR,
                                 "merged_abundance_table_species_clean.txt"),
                       header = TRUE, row.names = 1, sep = "\t",
                       comment.char = "", quote = "", check.names = FALSE)
otutab_c <- otutab_c[, rownames(metadata00)]

p_stack <- tax_stackplot(otutab = otutab_c, data = "raw",
                         metadata = metadata00, topN = 20,
                         groupID = "Group", style = "group",
                         txt = "T", level_s = pl2, index = cl,
                         color = "Set3")
ggsave(file.path(OUT_DIR, paste0("Top.abundant.", cl, ".1.pdf")), p_stack,
       width = 130, height = 150, units = "mm")
ggsave(file.path(OUT_DIR, paste0("Top.abundant.", cl, ".1.png")), p_stack,
       width = 130, height = 150, units = "mm")
cat("Panel c saved\n")

# =============================================================================
# Panel d: Volcano plot (MaAsLin2, BH q < 0.05)
# =============================================================================
res <- read.table(
  file.path(BASE_DIR,
            "species analyze/difference analysis/Maaslin2/HC  SCZ/species_Maaslin2/all_results.tsv"),
  header = TRUE, sep = "\t", comment.char = "", quote = ""
)

res <- res %>%
  mutate(change = case_when(
    qval < 0.05 & coef > 0 ~ "up",
    qval < 0.05 & coef < 0 ~ "down",
    TRUE                   ~ "not sig"
  ))

top_features <- bind_rows(
  res %>% filter(change == "up")   %>% arrange(qval) %>% slice_head(n = 5),
  res %>% filter(change == "down") %>% arrange(qval) %>% slice_head(n = 5)
)

volcano_plot <- ggplot(res, aes(x = coef, y = -log10(qval), colour = change)) +
  scale_color_manual(values = c(
    "up"      = "#F03838",
    "down"    = "#5862A0",
    "not sig" = "#BDBDBDFF"
  )) +
  geom_point(size = 2.8, alpha = 0.75, stroke = 0) +
  geom_point(data = top_features, size = 3.6, alpha = 0.95) +
  geom_text_repel(data = top_features, aes(label = feature),
                  size = 3.2, max.overlaps = 20,
                  segment.color = "grey40", segment.size = 0.4,
                  box.padding = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             color = "grey40", linewidth = 0.5) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed",
             color = "grey40", linewidth = 0.5) +
  labs(
    title = "Volcano plot (SCZ vs HC)",
    caption = paste0(
      "Up: ", sum(res$change == "up"),
      "  Down: ", sum(res$change == "down"),
      "  Not sig: ", sum(res$change == "not sig")
    ),
    x = "Coefficient (coef)",
    y = expression(-log[10]~(qval))
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0),
    plot.subtitle = element_text(color = "grey30", hjust = 0),
    plot.caption = element_text(color = "grey30", size = 10, hjust = 1),
    legend.position = c(0.01, 0.99),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_blank(),
    legend.title = element_blank(),
    axis.title = element_text(face = "bold")
  )

ggsave(file.path(OUT_DIR, "volcano_coef_qval.pdf"), volcano_plot,
       width = 130, height = 130, units = "mm")
ggsave(file.path(OUT_DIR, "volcano_coef_qval.png"), volcano_plot,
       width = 130, height = 130, units = "mm")
cat("Panel d saved\n")

cat("\n[DONE] Fig 2 panels generated\n")