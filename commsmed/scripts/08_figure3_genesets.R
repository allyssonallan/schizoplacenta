# Fig 3: exploratory gene-set patterns across the six face-by-domain comparisons.
# Tiles = GSEA NES (pre-ranked, gene permutation); * = GSEA FDR < 0.05; outlined = camera FDR < 0.05 (correlation-adjusted).
# Columns grouped by model: primary (sex + maternal age), + RIN-PC1, without RN01.
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
ROOT <- getwd(); FIG <- file.path(ROOT, "commsmed", "figures"); TAB <- file.path(ROOT, "commsmed", "tables")
g <- fread(file.path(TAB, "R3_gsea_prerank_face_stratified.tsv.gz"))
ge <- file.path(TAB, "R3_gsea_prerank_face_stratified_external.tsv.gz")
if (file.exists(ge)) g <- rbind(g[collection != "external"], fread(ge))
cam <- fread(file.path(TAB, "R3_camera_face_stratified.tsv"))
sel <- c(KEGG_RIBOSOME = "KEGG ribosome", REACTOME_EUKARYOTIC_TRANSLATION_ELONGATION = "Reactome translation elongation",
         REACTOME_EUKARYOTIC_TRANSLATION_INITIATION = "Reactome translation initiation",
         REACTOME_INTERFERON_ALPHA_BETA_SIGNALING = "Reactome interferon alpha/beta signalling",
         `COVID up Gao 2023` = "SARS-CoV-2 placenta up (Gao 2023)", `COVID down Gao 2023` = "SARS-CoV-2 placenta down (Gao 2023)",
         `SCZ TWAS Ursini 2023` = "Schizophrenia placental TWAS (Ursini 2023)",
         `GSE171381 Syncytiotrophoblast (STB) markers` = "Syncytiotrophoblast markers",
         `GSE171381 Villous cytotrophoblast (CTB) markers` = "Cytotrophoblast markers",
         `GSE171381 Hofbauer cell markers` = "Hofbauer cell markers", `GSE171381 Endothelial cell markers` = "Endothelial markers")
d <- merge(g[gene_set %in% names(sel) & model %in% c("base", "rinPC1", "noRN01")],
           cam[, .(face, domain, model, gene_set, cam_FDR = FDR)], by = c("face", "domain", "model", "gene_set"), all.x = TRUE)
d[, set := factor(sel[gene_set], rev(sel))]
d[, model := factor(c(base = "Primary", rinPC1 = "+ RIN-PC1", noRN01 = "Without RN01")[model], c("Primary", "+ RIN-PC1", "Without RN01"))]
d[, contrast := factor(paste(substr(domain, 1, 3), ifelse(face == "fetal", "F", "M")), paste(rep(c("Cog", "Lan", "Mot"), each = 2), c("F", "M")))]
d[, star := ifelse(FDR < 0.05, "*", "")]
p <- ggplot(d, aes(contrast, set, fill = NES)) + geom_tile(colour = "white") +
  geom_text(aes(label = star), size = 3.5, vjust = 0.75) + facet_wrap(~ model) +
  # colourbar guide fails with ggplot2 4.0.5 in this R install, so a stepped legend is used
  scale_fill_gradient2(low = "#2c7bb6", mid = "white", high = "#d7191c", limits = c(-4, 4), breaks = -3:3, guide = "legend", name = "NES\n(DD vs TD)") +
  labs(x = "Comparison: Cog/Lan/Mot = cognitive/language/motor; F = fetal-facing, M = maternal-facing", y = NULL) +
  theme_minimal(base_size = 8.5) + theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"),
                                         axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
if (nrow(d[cam_FDR < 0.05])) p <- p + geom_tile(data = d[cam_FDR < 0.05], colour = "black", linewidth = 0.6, fill = NA)
ggsave(file.path(FIG, "Fig5_geneset_patterns.png"), p, width = 180, height = 85, units = "mm", dpi = 300)
ggsave(file.path(FIG, "Fig5_geneset_patterns.pdf"), p, width = 180, height = 85, units = "mm")
fwrite(d[order(model, set, contrast)], file.path(TAB, "R3_fig3_values.tsv"), sep = "\t")
