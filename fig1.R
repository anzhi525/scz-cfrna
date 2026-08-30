#!/usr/bin/env Rscript
# =============================================================================
# Fig 1 | Plasma microbial cfRNA profiles in SCZ and HC participants
#
# Panel b: Fraction of post-QC clean reads classified as bacterial by Kraken2
# Panel c: Alpha diversity (Shannon and Simpson) with jittered points,
#          group means +/- SEM, Wilcoxon significance bar
# Panel d: Top-20 plasma species composition (stacked bar by group)
# Panel e: PCoA of Bray-Curtis dissimilarities with marginal boxplots and
#          PERMANOVA label
# Panel f: Boxplots of the 12 plasma differential species (log10 relative
#          abundance), significance asterisks from MaAsLin2 q-values
#

# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggsci)
  library(ggsignif)
  library(ggpubr)
  library(ggExtra)
  library(ggtext)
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

pl2     <- c("HC", "SCZ")
cl      <- "species"
pl_lbl  <- "HC  SCZ"
level_s <- pl2

# =============================================================================
# Panel b: Kraken2 cfRNA microbiome-mapping ratio (Wilcoxon test)
# =============================================================================
metadata_b <- read.table(file.path(BASE_DIR, "metadata.txt"), header = TRUE,
                         sep = "\t", stringsAsFactors = FALSE)
colnames(metadata_b)[1] <- "sample"

mapping <- read.table(file.path(BASE_DIR, "cfrna_mapping_2.txt"),
                      header = TRUE, sep = "\t", stringsAsFactors = FALSE)
colnames(mapping)[1] <- "sample"

df <- merge(mapping, metadata_b[, c("sample", "Group")], by = "sample")
cat(sprintf("Samples merged: %d (HC=%d, SCZ=%d)\n",
            nrow(df),
            sum(df$Group == "HC"),
            sum(df$Group == "SCZ")))

hc_vals  <- df$microbiome_ratio[df$Group == "HC"]
scz_vals <- df$microbiome_ratio[df$Group == "SCZ"]
wt <- wilcox.test(hc_vals, scz_vals)

group_colors_b <- c("HC" = "#3483BB", "SCZ" = "#FF7F0F")

p_b <- ggplot(df, aes(x = Group, y = microbiome_ratio * 100, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.5, color = "grey30") +
  scale_fill_manual(values = group_colors_b) +
  stat_compare_means(method = "wilcox.test", label.x = 1.3) +
  labs(title = "cfRNA Microbiome Mapping Ratio",
       x = NULL, y = "Microbiome Ratio (%)") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none",
        axis.text.x = element_text(color = "black", size = 10),
        plot.title = element_text(face = "bold", hjust = 0.5, size = 10))

ggsave(file.path(OUT_DIR, "cfrna_microbiome_ratio_SCZ_vs_HC.pdf"),
       p_b, width = 3, height = 4)
ggsave(file.path(OUT_DIR, "cfrna_microbiome_ratio_SCZ_vs_HC.png"),
       p_b, width = 3, height = 4, dpi = 300)
write.table(df, file.path(OUT_DIR, "cfrna_microbiome_ratio_SCZ_vs_HC.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("Panel b saved\n")

# =============================================================================
# Panel c: Alpha diversity (Shannon / Simpson / InvSimpson)
# =============================================================================
metadata_a <- read.table(file.path(BASE_DIR, "metadata.txt"), header = TRUE,
                         row.names = 1, sep = "\t", comment.char = "",
                         check.names = FALSE, quote = "",
                         stringsAsFactors = FALSE)
metadata00 <- subset(metadata_a, Group %in% pl2)
metadata00 <- metadata00[order(metadata00$Group, decreasing = TRUE), , drop = FALSE]

alpha_csv <- file.path(TEM_DIR, paste0("alpha.", cl, ".", pl_lbl, ".csv"))
otutab_a <- read.table(alpha_csv, header = TRUE, row.names = 1, sep = ",",
                       quote = "", comment.char = "")
otutab_a <- otutab_a[rownames(metadata00), ]

for (index1 in c("Shannon", "Simpson", "InvSimpson")) {
  df_a <- cbind(otutab_a[rownames(metadata00), index1], metadata00)
  colnames(df_a) <- c("id", "group", "gender", "age")
  df_a$group <- factor(df_a$group, levels = level_s, ordered = TRUE)

  fig <- ggplot(df_a, aes(x = group, y = id, color = group)) +
    geom_jitter(aes(color = group), position = position_jitter(0.2),
                size = 5) +
    stat_summary(fun = mean, geom = "line", aes(group = 1),
                 color = "black") +
    stat_summary(fun = mean, geom = "point", color = "black",
                 size = 1.5, aes(group = group)) +
    geom_signif(
      comparisons = list(c("HC", "SCZ")),
      test = "wilcox.test",
      map_signif_level = TRUE,
      color = "black"
    ) +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) +
    labs(colour = NULL, x = "",
         y = paste0(index1, " index in Species level")) +
    scale_color_d3(a = 0.55) +
    scale_fill_d3(a = 0.55) +
    theme_bw() +
    theme(strip.text.y = element_text(face = "italic"),
          plot.title = element_text(size = 15, hjust = 0.5,
                                    face = "bold"),
          axis.title = element_text(face = "bold", size = 15),
          legend.title = element_text(face = "bold"),
          axis.text.y = element_text(family = "sans", size = 12,
                                     colour = "black"),
          axis.text.x = element_text(size = 12, family = "sans",
                                     colour = "black"),
          legend.text = element_text(family = "sans", size = 12,
                                     colour = "black"),
          legend.text.align = 0)

  ggsave(file.path(OUT_DIR, paste0(index1, ".pdf")), fig,
         width = 80, height = 120, units = "mm")
  ggsave(file.path(OUT_DIR, paste0(index1, ".png")), fig,
         width = 80, height = 120, units = "mm")
}
cat("Panel c saved\n")

# =============================================================================
# Panel d: Top-20 plasma species composition (stacked bar by group)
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

otutab_d <- read.table(file.path(BASE_DIR,
                                 "merged_abundance_table_species_clean.txt"),
                       header = TRUE, row.names = 1, sep = "\t",
                       comment.char = "", quote = "", check.names = FALSE)
otutab_d <- otutab_d[, rownames(metadata00)]

p_stack <- tax_stackplot(otutab = otutab_d, data = "raw",
                         metadata = metadata00, topN = 20,
                         groupID = "Group", style = "group",
                         txt = "T", level_s = pl2, index = cl,
                         color = "Set3")
ggsave(file.path(OUT_DIR, paste0("Top.abundant.", cl, ".1.pdf")), p_stack,
       width = 130, height = 150, units = "mm")
ggsave(file.path(OUT_DIR, paste0("Top.abundant.", cl, ".1.png")), p_stack,
       width = 130, height = 150, units = "mm")
cat("Panel d saved\n")

# =============================================================================
# Panel e: PCoA of Bray-Curtis dissimilarities, marginal boxplot, PERMANOVA
# =============================================================================
otutab_e <- read.table(file.path(BASE_DIR,
                                 "merged_abundance_table_species_clean.txt"),
                       header = TRUE, row.names = 1, sep = "\t",
                       quote = "", comment.char = "", check.names = FALSE)
otutab_e <- otutab_e[, rownames(metadata00)]
otutab_e <- otutab_e[which(rowSums(otutab_e) > 0), ]
Transp_otu <- t(otutab_e)

bray_dis  <- vegdist(Transp_otu, method = "bray")
bray_dis1 <- as.matrix(bray_dis)

idx <- rownames(metadata00) %in% rownames(bray_dis1)
metadata_e <- metadata00[idx, , drop = FALSE]
metadata1  <- as.data.frame(lapply(metadata_e, as.character),
                            stringsAsFactors = FALSE)
rownames(metadata1) <- rownames(metadata_e)
bray_dis1 <- bray_dis1[rownames(metadata1), rownames(metadata1)]

sampFile <- as.data.frame(metadata_e[, "Group"],
                          row.names = row.names(metadata1))

pcoa   <- cmdscale(bray_dis1, k = 3, eig = TRUE)
points <- as.data.frame(pcoa$points)
eig    <- pcoa$eig

points1 <- cbind(points, sampFile)
colnames(points1) <- c("V1", "V2", "V3", "Group")
points1$Group <- factor(points1$Group, levels = level_s, ordered = TRUE)


otu_adonis <- adonis2(as.formula(paste0("t(count) ~",
                                        paste0(colnames(metadata_e),
                                               collapse = "+"))),
                      data = metadata00, permutations = 9999,
                      method = "bray", by = "margin")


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
  stat_ellipse(level = 0.95) +
  scale_color_d3(a = 0.55) +
  scale_fill_d3(a = 0.55)

p1 <- p0 + geom_richtext(
  aes(vjust = 1.1, hjust = 1.05,
      x = Inf, y = Inf,
      label = paste('PERMANOVA: <p>\n  p-value = ',
                    pval_perm, sep = "")),
  size = 3, family = "sans", colour = "black"
)

# Boxplot marginal version (panel e uses type = "boxplot")
p5 <- ggMarginal(p1, type = "boxplot", groupColour = TRUE,
                 groupFill = TRUE, alpha = 0.5)
ggsave(file.path(OUT_DIR, paste0("PCoA of ", cl, ".5.pdf")), p5,
       width = 160, height = 120, units = "mm")
ggsave(file.path(OUT_DIR, paste0("PCoA of ", cl, ".5.png")), p5,
       width = 160, height = 120, units = "mm")
cat("Panel e saved\n")

# =============================================================================
# Panel f: Boxplots of the 12 plasma differential species (log10 RA)
#          Significance asterisks from the MaAsLin2 Group-term q-values
#          (*** q < 0.001, ** q < 0.01, * q < 0.05)
# =============================================================================
res_f <- read.table(
  file.path(BASE_DIR,
            "species analyze/difference analysis/Maaslin2/HC  SCZ/species_Maaslin2/all_results.tsv"),
  header = TRUE, sep = "\t", comment.char = "", quote = ""
)

data_q <- res_f %>% filter(qval < 0.1)

otu_table <- read.delim(
  file.path(BASE_DIR, "merged_abundance_table_species_clean_diff.txt"),
  header = TRUE, sep = "\t", row.names = 1,
  stringsAsFactors = FALSE, check.names = FALSE
)
otu_table_diff <- otu_table[data_q$feature, , drop = FALSE]

input_metadata <- read.table(
  file.path(BASE_DIR, "metadata.txt"),
  header = TRUE, row.names = 1, sep = "\t",
  comment.char = "", check.names = FALSE, stringsAsFactors = FALSE
)

plot_data <- otu_table_diff %>%
  as.data.frame() %>%
  rownames_to_column("feature") %>%
  pivot_longer(-feature, names_to = "sample", values_to = "abundance") %>%
  left_join(input_metadata %>% rownames_to_column("sample") %>%
              select(sample, Group),
            by = "sample") %>%
  drop_na(Group, abundance) %>%
  mutate(abundance = log10(abundance))

feature_order <- data_q %>%
  arrange(qval) %>%
  pull(feature) %>%
  as.character()
plot_data$feature <- factor(plot_data$feature, levels = feature_order)


maas_grp <- res_f
if ("metadata" %in% colnames(res_f)) {
  maas_grp <- res_f %>% filter(metadata == "Group")
}
stat_res <- maas_grp %>%
  filter(feature %in% data_q$feature) %>%
  group_by(feature) %>%
  slice_min(qval, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    q.signif = case_when(
      qval < 0.001 ~ "***",
      qval < 0.01  ~ "**",
      qval < 0.05  ~ "*",
      TRUE         ~ ""),
    y_pos = max(plot_data$abundance) + 0.3
  )

p_f <- ggplot(plot_data, aes(x = feature, y = abundance, fill = Group)) +
  stat_boxplot(geom = "errorbar", width = 0.25,
               position = position_dodge(0.8)) +
  geom_boxplot(outlier.colour = NA, position = position_dodge(0.8),
               width = 0.6) +
  scale_fill_manual(values = c(HC = "#88CAEE", SCZ = "#FF871D")) +
  annotate("text", x = stat_res$feature, y = stat_res$y_pos,
           label = stat_res$q.signif, size = 5) +
  labs(x = "", y = "log10(relative abundance)", fill = "") +
  theme(
    axis.title       = element_text(size = 15, face = "bold"),
    axis.text.x      = element_text(size = 10, face = "bold",
                                    angle = 30, vjust = 1, hjust = 1,
                                    color = "black"),
    axis.text.y      = element_text(size = 12, face = "plain"),
    legend.text      = element_text(size = 15),
    legend.position  = "right",
    plot.margin      = unit(c(.3, 0, 2, .5), "cm"),
    text             = element_text(family = "Times"),
    panel.background = element_blank(),
    legend.background = element_blank(),
    axis.line        = element_line(color = "black")
  )

ggsave(file.path(OUT_DIR, "violin_all_diff_features.pdf"), p_f,
       width = max(120, 60 + 30 * length(feature_order)), height = 180,
       units = "mm")
ggsave(file.path(OUT_DIR, "violin_all_diff_features.png"), p_f,
       width = max(120, 60 + 30 * length(feature_order)), height = 180,
       units = "mm", dpi = 300)
cat("Panel f saved\n")

cat("\n[DONE] Fig 1 panels generated\n")