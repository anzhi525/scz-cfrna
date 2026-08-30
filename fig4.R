#!/usr/bin/env Rscript
# =============================================================================
# Fig 4 | Microbial taxon-PANSS associations in plasma and fecal compartments
#
# Panel A: bubble heatmap of the 12 plasma differential taxa x 4 PANSS domains
# Panel B: bubble heatmap of the Top-20 ranked fecal differential taxa x PANSS

# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

set.seed(20260814)

BASE_DIR <- "."
L2_FILE  <- file.path(BASE_DIR, "tables/10_L2_plasma12_results.tsv")
L3_FILE  <- file.path(BASE_DIR, "tables/10_L3_stool81_results.tsv")
FIG_DIR  <- file.path(BASE_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# Color palette (consistent with manuscript Fig 4)
scz_col <- "#B13A3A"
hc_col  <- "#356AA0"

l2 <- fread(L2_FILE, data.table = FALSE)
l3 <- fread(L3_FILE, data.table = FALSE)

cat("Panel A: 12 plasma taxa x", length(unique(l2$outcome)), "outcomes\n")
cat("Panel B: stool differential taxa:", length(unique(l3$taxon)), "total\n")

# ---- Panel A: 12 plasma taxa ----
pA <- l2 %>%
  mutate(outcome_short = sub("PANSS_", "", outcome)) %>%
  mutate(sig_class = ifelse(FDR_q < 0.05, "**",
                     ifelse(FDR_q < 0.10, "*",
                       ifelse(robust_P < 0.05, "\u00B7", ""))))

row_order_A <- pA %>%
  group_by(taxon) %>%
  summarise(min_q = min(FDR_q), min_p = min(robust_P), .groups = "drop") %>%
  arrange(min_q, min_p) %>%
  pull(taxon)

pA$taxon <- factor(pA$taxon, levels = rev(row_order_A))
pA$outcome_short <- factor(pA$outcome_short,
                           levels = c("Positive", "Negative", "General", "Total"))

gA <- ggplot(pA, aes(x = outcome_short, y = taxon)) +
  geom_point(aes(size = -log10(robust_P), fill = beta),
             shape = 21, color = "grey30") +
  geom_text(aes(label = sig_class), vjust = 0.7, size = 6) +
  scale_size_continuous(name = "-log10(P)", range = c(1, 8)) +
  scale_fill_gradient2(low = hc_col, mid = "white", high = scz_col,
                       midpoint = 0, name = "beta") +
  labs(title = "Twelve plasma differential taxa vs PANSS",
       x = NULL, y = NULL) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        axis.text.y = element_text(size = 7.5),
        legend.position = "bottom", legend.box = "vertical")

ggsave(file.path(FIG_DIR, "PanelA_plasma12_bubble_heatmap.pdf"),
       gA, width = 5.5, height = 7)
ggsave(file.path(FIG_DIR, "PanelA_plasma12_bubble_heatmap.png"),
       gA, width = 5.5, height = 7, dpi = 600)
cat("Panel A saved\n")

# ---- Panel B: Top-20 fecal taxa ----
ranked <- l3 %>%
  group_by(taxon) %>%
  summarise(min_q = min(FDR_q, na.rm = TRUE),
            min_p = min(robust_P, na.rm = TRUE), .groups = "drop") %>%
  arrange(min_q, min_p)
top20 <- ranked$taxon[1:min(20, nrow(ranked))]

pB_data <- l3 %>%
  filter(taxon %in% top20) %>%
  mutate(outcome_short = sub("PANSS_", "", outcome)) %>%
  mutate(sig_class = ifelse(FDR_q < 0.05, "**",
                     ifelse(FDR_q < 0.10, "*",
                       ifelse(robust_P < 0.05, "\u00B7", "")))) %>%
  mutate(taxon = factor(taxon, levels = rev(top20)))
pB_data$outcome_short <- factor(pB_data$outcome_short,
                                levels = c("Positive", "Negative", "General", "Total"))

gB <- ggplot(pB_data, aes(x = outcome_short, y = taxon)) +
  geom_point(aes(size = -log10(robust_P), fill = beta),
             shape = 21, color = "grey30") +
  geom_text(aes(label = sig_class), vjust = 0.7, size = 3.5) +
  scale_size_continuous(name = "-log10(P)", range = c(1, 8)) +
  scale_fill_gradient2(low = hc_col, mid = "white", high = scz_col,
                       midpoint = 0, name = "beta") +
  labs(title = "Top-ranked fecal taxon-PANSS associations",
       x = NULL, y = NULL) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        axis.text.y = element_text(size = 7.5),
        legend.position = "right", legend.box = "vertical")

ggsave(file.path(FIG_DIR, "PanelB_fecal_top20_bubble_heatmap.pdf"),
       gB, width = 6.5, height = 7)
ggsave(file.path(FIG_DIR, "PanelB_fecal_top20_bubble_heatmap.png"),
       gB, width = 6.5, height = 7, dpi = 600)
cat("Panel B saved\n")

cat("\n[DONE] Fig 4 panels generated\n")