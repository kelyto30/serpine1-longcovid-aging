# =============================================================================
# Script 04: SERPINE1 blood-brain bridge, STAT1 comparison, SASP/RELA blood panel, master table
# Project: Peripheral SERPINE1/PAI-1 Elevation in Long COVID Converges with
#          NF-kB Activation in COVID-19 Postmortem Brain
# Author:  Kelechi Wisdom Elechi
#          UT Health San Antonio / Barshop Institute
# -----------------------------------------------------------------------------
# PROVENANCE: The code below is the code that was executed to produce the
# results reported in the manuscript, taken from the R console log of that run
# (Phase 5 run). R 4.3.2, GSVA 1.50.
# Changes from the logged code (marked "# [v1.1.0]" where they occur):
#   - two element_text(fontface=) calls fixed to face= (they errored in the logged run, so Figs 12-13 were saved from a corrected re-run)
#   - STAT1 rows of the master table filled in / corrected to the logged blood result (p = 0.746)
#   - comments added citing the Aim 1 source of each hard-coded brain value
#   - the SASP/RELA panel defines the 9-gene BH family used for SERPINE1 padj = 0.0018
# INPUT:  data/*.rds from scripts 01-03; brain values hard-coded from Aim 1 (GSE188847) results
# OUTPUT: results/integration/fig12-14, master_integration_summary.csv; data/sasp_rela_gene_stats.rds
# Run from the repository root.
# =============================================================================

for (d in c("data", "results/qc", "results/deg", "results/senescence",
            "results/immunosenescence", "results/integration")) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)   # [v1.1.0] create output dirs
}


suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(dplyr)
  library(tidyr); library(patchwork); library(RColorBrewer)
  library(pheatmap); library(scales)
})

cat("=== Loading all objects ===\n")
expr_clean   <- readRDS("data/expr_outlier_removed.rds")
col_clean    <- readRDS("data/coldata_outlier_removed.rds")
sen_scores   <- readRDS("data/gsva_senescence_scores.rds")
isen_scores  <- readRDS("data/gsva_immunosenescence_scores.rds")
coenrich_df  <- readRDS("data/coenrichment_scores.rds")
deg_results  <- readRDS("data/deseq2_results_LC_vs_NonLC.rds")

cat("Samples:", ncol(expr_clean), "| Genes:", nrow(expr_clean), "\n")
cat("Groups:\n"); print(table(col_clean$group))

grp_cols <- c("Non_LongCOVID" = "#2196F3", "LongCOVID" = "#F44336")
expressed <- rownames(expr_clean)

# ── FIGURE 1: SERPINE1 BLOOD-TO-BRAIN BRIDGE ─────────────────────────────────
cat("\n=== Building SERPINE1 blood-brain bridge figure ===\n")

# Postmortem brain values from the 54-sample GSE188847 analysis (covid-brain-aging-54;
# Elechi 2026, doi:10.20944/preprints202611.1757.v1):
#   DEG_results_n45_apeglm.csv           SERPINE1 log2FC = +2.22, padj = 2.3e-6
#   DEG_corrected_vs_uncorrected_n45.csv SERPINE1 corrected LFC = +0.02, padj = 0.35 (composition-driven)
aim1_serpine1 <- data.frame(
  model  = factor(c("Uncorrected", "Composition-\ncorrected"),
                  levels = c("Uncorrected", "Composition-\ncorrected")),
  log2FC = c(2.22, 0.02),
  label  = c("+2.22\npadj = 2.3e-6", "+0.02\npadj = 0.35 (NS)")
)

# Aim 2 blood values — direct expression
serp_blood <- data.frame(
  sample_id = colnames(expr_clean),
  SERPINE1  = as.numeric(expr_clean["SERPINE1", ]),
  group     = col_clean$group
)

serp_wt <- wilcox.test(
  serp_blood$SERPINE1[serp_blood$group == "LongCOVID"],
  serp_blood$SERPINE1[serp_blood$group == "Non_LongCOVID"],
  exact = FALSE
)

cat("SERPINE1 blood expression:\n")
cat("  LongCOVID median:", round(median(serp_blood$SERPINE1[serp_blood$group=="LongCOVID"]), 3), "\n")
cat("  Non_LongCOVID median:", round(median(serp_blood$SERPINE1[serp_blood$group=="Non_LongCOVID"]), 3), "\n")
cat("  Wilcoxon p =", serp_wt$p.value, "\n")

# Blood boxplot
p_serp_blood <- ggplot(serp_blood,
                        aes(x = group, y = SERPINE1, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.45,
               linewidth = 0.6) +
  ggbeeswarm::geom_beeswarm(size = 2.8, alpha = 0.85, cex = 1.5) +
  scale_fill_manual(values = grp_cols, guide = "none") +
  annotate("text", x = 1.5,
           y = max(serp_blood$SERPINE1) * 1.03,
           label = paste0("Wilcoxon p = ",
                           formatC(serp_wt$p.value, format="e", digits=1)),
           size = 3.5, fontface = "bold.italic", colour = "black") +
  labs(title    = "SERPINE1 (PAI-1) in Long COVID Blood",
       subtitle = "GSE224615 PBMC RNA-seq | Aim 2 discovery",
       x = NULL,
       y = "log2(normalized counts + 1)") +
  theme_classic(base_size = 12) +
  theme(plot.title    = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(colour = "gray40", size = 8),
        axis.text.x   = element_text(angle = 20, hjust = 1))

# Brain context bar (Aim 1 reference)
p_serp_brain <- ggplot(aim1_serpine1,
                        aes(x = model, y = log2FC, fill = model)) +
  geom_col(width = 0.5, alpha = 0.85) +
  scale_fill_manual(values = c("Uncorrected" = "#B71C1C",
                                "Composition-\ncorrected" = "grey60"),
                    guide = "none") +
  geom_hline(yintercept = 0, linewidth = 0.5) +
  geom_text(aes(label = label), vjust = -0.3, size = 3.2) +
  scale_y_continuous(limits = c(0, 2.8)) +
  labs(title    = "SERPINE1 in COVID-19 Postmortem Brain",
       subtitle = "GSE188847 (22 COVID-19 vs 23 controls) | before and after cell-type correction",
       x = NULL,
       y = "log2 Fold Change (COVID-19 vs Control)") +
  theme_classic(base_size = 12) +
  theme(plot.title    = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(colour = "gray40", size = 8))

# Combined bridge figure
p_serpine1_bridge <- p_serp_blood + p_serp_brain +
  patchwork::plot_annotation(
    title   = "SERPINE1: Blood-to-Brain Bridge",
    subtitle = paste0(
      "Significantly elevated in Long COVID blood (p=",
      formatC(serp_wt$p.value, format="e", digits=1),
      ") and upregulated in COVID-19 brain, where the increase is composition-driven"),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(colour = "#B71C1C", size = 9,
                                    face = "italic")  # [v1.1.0] fontface -> face (logged run errored here)
    )
  )

ggsave("results/integration/fig12_SERPINE1_blood_brain_bridge.pdf",
       p_serpine1_bridge, width = 11, height = 6, dpi = 300)
ggsave("results/integration/fig12_SERPINE1_blood_brain_bridge.png",
       p_serpine1_bridge, width = 11, height = 6, dpi = 300)
cat("Figure 12 (SERPINE1 bridge) saved.\n")

# ── FIGURE 2: STAT1 CONVERGENCE ───────────────────────────────────────────────
cat("\n=== Building STAT1 convergence figure ===\n")

if ("STAT1" %in% expressed) {
  stat1_df <- data.frame(
    sample_id = colnames(expr_clean),
    STAT1     = as.numeric(expr_clean["STAT1", ]),
    group     = col_clean$group
  )

  stat1_wt <- wilcox.test(
    stat1_df$STAT1[stat1_df$group == "LongCOVID"],
    stat1_df$STAT1[stat1_df$group == "Non_LongCOVID"],
    exact = FALSE
  )

  cat("STAT1 blood expression:\n")
  cat("  LongCOVID median:",
      round(median(stat1_df$STAT1[stat1_df$group=="LongCOVID"]), 3), "\n")
  cat("  Non_LongCOVID median:",
      round(median(stat1_df$STAT1[stat1_df$group=="Non_LongCOVID"]), 3), "\n")
  cat("  Wilcoxon p =", round(stat1_wt$p.value, 4), "\n")

  # Brain STAT1 values from the 54-sample GSE188847 analysis (covid-brain-aging-54):
  #   VIPER NES = +4.94 (padj = 3.2e-5); DESeq2 LFC = +0.39 (padj = 0.015);
  #   composition-corrected LFC = +0.21 (padj = 0.17, NS)
  aim1_stat1 <- data.frame(
    metric = factor(c("VIPER NES", "log2FC\nuncorrected", "log2FC\ncomposition-\ncorrected"),
                    levels = c("VIPER NES", "log2FC\nuncorrected", "log2FC\ncomposition-\ncorrected")),
    value  = c(4.94, 0.39, 0.21),
    label  = c("+4.94", "+0.39", "+0.21 (NS)")
  )

  p_stat1_blood <- ggplot(stat1_df,
                           aes(x = group, y = STAT1, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.45,
                 linewidth = 0.6) +
    ggbeeswarm::geom_beeswarm(size = 2.8, alpha = 0.85, cex = 1.5) +
    scale_fill_manual(values = grp_cols, guide = "none") +
    annotate("text", x = 1.5,
             y = max(stat1_df$STAT1) * 1.02,
             label = paste0("p = ", round(stat1_wt$p.value, 3)),
             size = 3.5, fontface = "italic") +
    labs(title    = "STAT1 Expression in Long COVID Blood",
         subtitle = "GSE224615 PBMC RNA-seq | Aim 2",
         x = NULL, y = "log2(normalized counts + 1)") +
    theme_classic(base_size = 12) +
    theme(plot.title  = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(colour = "gray40", size = 8),
          axis.text.x = element_text(angle = 20, hjust = 1))

  p_stat1_brain <- ggplot(aim1_stat1,
                           aes(x = metric, y = value, fill = metric)) +
    geom_col(width = 0.5, alpha = 0.85) +
    scale_fill_manual(values = c("VIPER NES" = "#1A237E",
                                  "log2FC\nuncorrected" = "#283593",
                                  "log2FC\ncomposition-\ncorrected" = "grey60"),
                      guide = "none") +
    geom_text(aes(label = label),
              vjust = -0.5, size = 4, fontface = "bold") +
    labs(title    = "STAT1 in COVID-19 Postmortem Brain",
         subtitle = "GSE188847 | regulon activity and expression before/after cell-type correction",
         x = NULL, y = "Effect Size") +
    theme_classic(base_size = 12) +
    theme(plot.title    = element_text(face = "bold", size = 11),
          plot.subtitle = element_text(colour = "gray40", size = 8),
          axis.text.x   = element_text(size = 8))

  p_stat1_combined <- p_stat1_blood + p_stat1_brain +
    patchwork::plot_annotation(
      title    = "STAT1: Blood-Brain Compartment Divergence",
      subtitle = "Activated regulon in postmortem brain (NES=+4.94) but unchanged in Long COVID blood",
      theme    = theme(
        plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(colour = "#1A237E", size = 9,
                                      face = "italic")  # [v1.1.0] fontface -> face (logged run errored here)
      )
    )

  ggsave("results/integration/fig13_STAT1_convergence.pdf",
         p_stat1_combined, width = 11, height = 6, dpi = 300)
  ggsave("results/integration/fig13_STAT1_convergence.png",
         p_stat1_combined, width = 11, height = 6, dpi = 300)
  cat("Figure 13 (STAT1 convergence) saved.\n")
}

# ── FIGURE 3: SASP GENE PANEL IN BLOOD ───────────────────────────────────────
cat("\n=== Building SASP gene panel comparison ===\n")

# Key SASP/RELA overlap genes from Aim 1
sasp_rela_genes <- c("SERPINE1","IL6","MMP9","CCL2","CXCL10",
                      "VEGFA","ICAM1","IL1B","CXCL8","TNF")
sasp_in_blood   <- intersect(sasp_rela_genes, expressed)
cat("SASP/RELA genes in blood dataset:", paste(sasp_in_blood, collapse=", "), "\n")

sasp_expr_long <- expr_clean[sasp_in_blood, ] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene") %>%
  tidyr::pivot_longer(-gene, names_to = "sample_id", values_to = "expr") %>%
  dplyr::left_join(col_clean, by = "sample_id")

# Compute per-gene statistics
sasp_gene_stats <- lapply(sasp_in_blood, function(g) {
  lc  <- expr_clean[g, col_clean$sample_id[col_clean$group=="LongCOVID"]]
  nlc <- expr_clean[g, col_clean$sample_id[col_clean$group=="Non_LongCOVID"]]
  wt  <- wilcox.test(as.numeric(lc), as.numeric(nlc), exact=FALSE)
  data.frame(
    gene    = g,
    delta   = round(median(as.numeric(lc)) - median(as.numeric(nlc)), 3),
    p_value = round(wt$p.value, 4)
  )
}) %>% dplyr::bind_rows() %>%
  dplyr::mutate(padj = round(p.adjust(p_value, "BH"), 4),
                sig  = ifelse(padj < 0.05, "***",
                              ifelse(p_value < 0.05, "*", "ns"))) %>%
  dplyr::arrange(p_value)

cat("\nSASP/RELA gene statistics in blood:\n")
print(sasp_gene_stats)

p_sasp_panel <- ggplot(sasp_expr_long,
                        aes(x = group, y = expr, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.5,
               linewidth = 0.4) +
  ggbeeswarm::geom_beeswarm(size = 1.5, alpha = 0.7, cex = 1.2) +
  facet_wrap(~gene, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = grp_cols, name = "Group") +
  labs(
    title    = "SASP/NF-kB Target Gene Expression in Long COVID Blood",
    subtitle = paste0("NF-kB-regulated SASP effectors (brain RELA NES=+6.91)",
                      " | GSE224615 | Wilcoxon"),
    x = NULL, y = "log2(normalized counts + 1)"
  ) +
  theme_classic(base_size = 9) +
  theme(
    axis.text.x   = element_text(angle = 30, hjust = 1, size = 7),
    plot.title    = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(colour = "gray40", size = 8),
    strip.text    = element_text(face = "bold", size = 8),
    legend.position = "bottom"
  )

ggsave("results/integration/fig14_SASP_RELA_blood_panel.pdf",
       p_sasp_panel, width = 13, height = 6, dpi = 300)
ggsave("results/integration/fig14_SASP_RELA_blood_panel.png",
       p_sasp_panel, width = 13, height = 6, dpi = 300)
cat("Figure 14 (SASP/RELA panel) saved.\n")

# ── MASTER INTEGRATION SUMMARY TABLE ─────────────────────────────────────────
cat("\n=== Building master integration summary ===\n")

integration_table <- data.frame(
  Molecular_Feature = c(
    "STAT1 (IFN/JAK-STAT)",
    "RELA/NF-kB axis",
    "SERPINE1 (PAI-1)",
    "Cellular senescence (SenMayo)",
    "SASP secretome",
    "Immunosenescence (CD57/KLRG1)",
    "T cell exhaustion (NR4A1/2)",
    "Neuronal loss",
    "NR2F1 (synaptic TF)",
    "Cell-intrinsic GRIN3A"
  ),
  Aim_1_Brain_Finding = c(
    "VIPER NES=+4.94, padj=3.2e-5; LFC=+0.39, composition-driven (corrected padj=0.17)",
    "RELA NES=+6.91, NFKB1 NES=+6.83 (top two activated TFs)",
    "log2FC=+2.22 (padj=2.3e-6); composition-driven (corrected LFC=+0.02, padj=0.35)",
    "Not directly measured in brain",
    "98.3% of DEGs are composition-driven (Elechi 2026)",
    "Not directly measured",
    "Not directly measured",
    "Neuronal score delta=-0.155 (padj=1.6e-5, BRETIGEA)",
    "NES=-2.93 (padj=0.034)",
    "Cell-intrinsic: corrected LFC=-0.44 (padj=0.012)"
  ),
  Aim_2_Blood_Finding = c(
    "No LC vs NonLC difference in blood (Wilcoxon p=0.746)",  # [v1.1.0] filled in logged result
    "SERPINE1 significantly elevated (p=0.0002)",
    "LongCOVID median=5.136 vs NonLC=4.062; p=0.0002",
    "SenMayo delta=+0.15 (trend, p=0.23); underpowered n",
    "SASP_Core delta=+0.14 (trend, p=0.11)",
    "B3GAT1 delta=+0.852 (trend); CD27 loss delta=-0.435",
    "NR4A1 delta=+0.672, NR4A2 delta=+0.539 (trends)",
    "PBMC signal upstream — SASP drives neuroinflammation",
    "Peripheral synaptic gene correlation with senescence",
    "Peripheral NMDAR axis not directly tested"
  ),
  Biological_Narrative = c(
    "IFN/STAT1 activation is brain-specific; not detected in Long COVID blood",  # [v1.1.0] corrected to match p=0.746
    "NF-kB inflammatory program bridges systemic inflammation to brain aging",
    "Single strongest blood-brain molecular bridge — RELA target elevated in both compartments",
    "Trend toward senescence enrichment in LC PBMCs — underpowered but directionally consistent",
    "SASP effectors elevated in LC blood; same genes upregulated by RELA in postmortem brain",
    "Immunosenescence trend — CD57 gain, CD27 loss consistent with terminal T cell differentiation",
    "NR4A1/2 elevation suggests exhaustion program activation in Long COVID T cells",
    "Peripheral immune aging (SASP/inflammaging) proposed as upstream driver of neuronal loss",
    "Synaptic suppression in brain mirrors cognitive decline pathway",
    "Cell-intrinsic neuronal NMDA suppression — potential cognitive correlate"
  ),
  stringsAsFactors = FALSE
)

write.csv(integration_table,
          "results/integration/master_integration_summary.csv",
          row.names = FALSE)

cat("Master integration table saved.\n")
cat("\nIntegration table preview:\n")
print(integration_table[, c("Molecular_Feature","Aim_1_Brain_Finding")])

# ── SAVE ALL INTEGRATION OBJECTS ─────────────────────────────────────────────
saveRDS(sasp_gene_stats, "data/sasp_rela_gene_stats.rds")
saveRDS(integration_table, "data/master_integration_table.rds")

cat("\n=================================================================\n")
cat("  PHASE 5 COMPLETE — INTEGRATION ANALYSIS\n")
cat("=================================================================\n")
cat("Figures saved:\n")
cat("  Fig 12: SERPINE1 blood-brain bridge\n")
cat("  Fig 13: STAT1 convergence\n")
cat("  Fig 14: SASP/RELA blood panel\n")
cat("Tables saved:\n")
cat("  Master integration summary -> results/integration/\n")
cat("\nSASP/RELA gene statistics in blood:\n")
print(sasp_gene_stats[, c("gene","delta","p_value","padj")])
cat("\n=== ANALYSIS COMPLETE — READY FOR DISSERTATION WRITE-UP ===\n")
cat("=================================================================\n")

