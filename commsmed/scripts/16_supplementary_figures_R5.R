# Supplementary figures carried over from the previous submission (R5), redrawn from the face-stratified models.
# Plot functions are those of R/04_supplementary_figures.R and R/06_celltype_marker_gsea.R (same display rules);
# only the input tables changed. Figures that do not depend on the model (normalization, PCA, gestational age)
# are reused unchanged from the R5 supplement by 15_build_supplementary_figures.py.
#   SuppFig_GSEA_C2CP_<domain>, SuppFig_GSEA_C7_<domain>   top 15 sets per direction and face (R5 Figs S5-S12)
#   SuppFig_face_concordance                                fetal- vs maternal-facing log2FC (R5 Figs S13-S15, panel d)
#   SuppFig_external_gene_sets                              published placental sets, primary and without RN01 (R5 Fig S20a)
#   SuppFig_pathway_sensitivity                             NES primary vs sensitivity models (R5 Fig S22)
#   SuppFig_celltype_marker_sets_GSEA + table               15 cell-type marker sets (R5 Fig S23, Supplementary Table 18)
# Run from the project root: Rscript commsmed/scripts/16_supplementary_figures_R5.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(patchwork) })
ROOT <- getwd(); W <- file.path(ROOT, "commsmed"); TAB <- file.path(W, "tables"); FIG <- file.path(W, "figures")
DOMS <- c("Cognitive", "Language", "Motor")
theme_pub <- function(b = 10) theme_classic(base_size = b) + theme(plot.title = element_text(face = "bold", size = rel(1)), axis.title = element_text(face = "bold"), legend.title = element_text(face = "bold"), strip.background = element_blank(), strip.text = element_text(face = "bold"))
sentence <- function(x) { x <- tolower(x); paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x))) }
clean <- function(x) { x <- sentence(gsub("_", " ", x)); ifelse(nchar(x) > 62, paste0(substr(x, 1, 59), "..."), x) }
sv <- function(p, fn, w, h) { ggsave(file.path(FIG, paste0(fn, ".png")), p, width = w, height = h, dpi = 300, bg = "white"); ggsave(file.path(FIG, paste0(fn, ".pdf")), p, width = w, height = h) }
XL <- "Normalized enrichment score (pre-ranked GSEA; positive = higher in DD)"

gsea <- fread(file.path(TAB, "R3_gsea_prerank_face_stratified.tsv.gz"))
for (sfx in c("external", "C7")) { f <- file.path(TAB, sprintf("R3_gsea_prerank_face_stratified_%s.tsv.gz", sfx))
  if (file.exists(f)) gsea <- rbind(gsea[collection != sfx], fread(f)) }
setnames(gsea, "face", "contrast"); gsea[model == "base", model := "primary"]
gsea[, Direction := ifelse(NES > 0, "Up", "Down")]; gsea[, domain := factor(domain, levels = DOMS)]
rk <- fread(file.path(TAB, "R3_face_stratified_rankings.tsv.gz"))[model == "base"]

# ---- GSEA lollipops: top n sets higher and lower in DD per face, by FDR then |NES| (R5 lolli_gsea)
lolli_gsea <- function(ce, fn, title, n = 15, w = 9, h = 10.2) {
  ce <- ce[order(contrast, FDR, -abs(NES))]
  ce <- rbind(ce[NES > 0, head(.SD, n), by = contrast], ce[NES < 0, head(.SD, n), by = contrast])
  ce[, label := clean(gene_set)]; ce[, sig := ifelse(FDR < 0.05, "FDR < 0.05", "FDR >= 0.05")]
  ce[, contrast := factor(ifelse(contrast == "fetal", "Fetal-facing DD vs TD", "Maternal-facing DD vs TD"), levels = c("Fetal-facing DD vs TD", "Maternal-facing DD vs TD"))]
  ce[, key := paste(contrast, gene_set)]
  p <- ggplot(ce, aes(NES, reorder(key, NES))) + geom_segment(aes(x = 0, xend = NES, yend = reorder(key, NES), colour = Direction)) + geom_point(aes(size = NGenes, colour = Direction, alpha = sig)) +
    facet_wrap(~contrast, scales = "free_y", ncol = 1) + scale_y_discrete(labels = function(x) clean(sub("^[^ ]+-facing DD vs TD ", "", x))) +
    scale_colour_manual(values = c(Up = "#C43C39", Down = "#2C7FB8"), name = "Direction in DD") + scale_alpha_manual(values = c(`FDR < 0.05` = 1, `FDR >= 0.05` = 0.35), name = NULL) + scale_size_continuous(range = c(1.5, 5), name = "Genes in set") +
    geom_vline(xintercept = 0, colour = "grey60") + labs(x = XL, y = NULL, title = title) + theme_pub(11) + theme(axis.text.y = element_text(size = 9), legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0), plot.title.position = "plot")
  sv(p, fn, w, h)
}
for (D in DOMS) {
  base <- gsea[domain == D & model == "primary"]
  lolli_gsea(base[collection == "C2CP"], paste0("SuppFig_GSEA_C2CP_", D), paste(D, "domain: MSigDB C2 canonical pathways"))
  if ("C7" %in% base$collection) lolli_gsea(base[collection == "C7"], paste0("SuppFig_GSEA_C7_", D), paste(D, "domain: MSigDB C7 immunologic signatures"))
}

# ---- concordance of DD-TD effects between faces (R5 face_fig, panel d), one panel per domain
w <- dcast(rk, domain + gene ~ face, value.var = "logFC"); w[, domain := factor(domain, levels = DOMS)]
rho <- w[, .(rho = cor(fetal, maternal, method = "spearman")), by = domain]; fwrite(rho, file.path(TAB, "R3_face_concordance.tsv"), sep = "\t")
rho[, lab := sprintf("%s (Spearman rho = %.2f)", domain, rho)]; rho[, lab := factor(lab, levels = lab[order(domain)])]
w <- merge(w, rho[, .(domain, lab)], by = "domain")
pc <- ggplot(w, aes(maternal, fetal)) + geom_point(size = 0.5, alpha = 0.3, colour = "#264653") + geom_abline(linetype = 2, colour = "#C43C39") + geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
  facet_wrap(~lab, nrow = 1) + labs(title = "Concordance of DD-TD effects between placental faces", x = "Maternal-facing log2 fold change (DD vs TD)", y = "Fetal-facing log2 fold change (DD vs TD)") + theme_pub(11)
sv(pc, "SuppFig_face_concordance", 12, 4.6)

# ---- published placental gene sets: GSEA NES, primary and without RN01 (R5 Fig S20a)
short <- c("SCZ TWAS Ursini 2023" = "SCZ placental TWAS (Ursini 2023)", "SCZ prioritized Ursini 2023" = "SCZ placenta-prioritized (Ursini 2023)",
           "SCZ GWAS placenta-implicated (Ursini 2023 S1; 56)" = "SCZ GWAS placenta-implicated (Ursini 2023)", "PlacPRS1 schizophrenia genes (Ursini 2021; 66)" = "PlacPRS1 genes (Ursini 2021)",
           "SCZ CpG annotation Cilleros 2025" = "SCZ CpG-annotated (Cilleros-Portet 2025)", "SCZ eQTM Cilleros 2025" = "SCZ eQTM targets (Cilleros-Portet 2025)",
           "ADHD TWAS Ursini 2023" = "ADHD placental TWAS (Ursini 2023)", "COVID up Gao 2023" = "Up in COVID placenta (Gao 2023)", "COVID down Gao 2023" = "Down in COVID placenta (Gao 2023)")
ce <- copy(gsea[collection == "external" & model %in% c("primary", "noRN01")])
ce[, contrast := factor(ifelse(contrast == "fetal", "Fetal-facing", "Maternal-facing"), levels = c("Fetal-facing", "Maternal-facing"))]
ce[, model := factor(ifelse(model == "primary", "All 15 pregnancies", "Without RN01"), levels = c("All 15 pregnancies", "Without RN01"))]
ce[, gene_set := ifelse(gene_set %in% names(short), short[gene_set], gene_set)]; ce[, gene_set := factor(gene_set, levels = rev(sort(unique(gene_set))))]
ce[, sig := ifelse(FDR < 0.05, "FDR < 0.05", "FDR >= 0.05")]
p20 <- ggplot(ce, aes(NES, gene_set, colour = Direction, shape = model)) + geom_vline(xintercept = 0, colour = "grey60") + geom_point(aes(size = NGenes, alpha = sig), position = position_dodge(width = 0.6)) + facet_grid(domain ~ contrast) +
  scale_colour_manual(values = c(Up = "#C43C39", Down = "#2C7FB8"), name = "Direction in DD") + scale_shape_manual(values = c(16, 1), name = "Model") + scale_alpha_manual(values = c(`FDR < 0.05` = 1, `FDR >= 0.05` = 0.35), name = NULL) + scale_size_continuous(range = c(1.5, 5), name = "Genes tested") +
  labs(x = XL, y = NULL, title = "Published placental gene sets in the DD-vs-TD comparisons") + theme_pub(11) + theme(axis.text.y = element_text(size = 9.5), legend.position = "bottom", legend.box = "vertical")
sv(p20, "SuppFig_external_gene_sets", 11, 9.5)

# ---- pathway-level stability (GSEA NES, C2:CP): primary vs sensitivity models (R5 Fig S22), both faces
cc <- gsea[collection == "C2CP"]; ww <- dcast(cc, contrast + domain + gene_set ~ model, value.var = "NES")
rs <- ww[, .(rho_noRN01 = cor(primary, noRN01, method = "spearman", use = "complete.obs"), rho_continuous = cor(primary, continuous, method = "spearman", use = "complete.obs"),
             rho_rinPC1 = cor(primary, rinPC1, method = "spearman", use = "complete.obs")), by = .(contrast, domain)]
fwrite(rs, file.path(TAB, "R3_GSEA_C2CP_sensitivity_concordance.tsv"), sep = "\t")
wl <- melt(ww, id.vars = c("contrast", "domain", "gene_set", "primary"), variable.name = "sensitivity", value.name = "NES_sens")
wl[, sensitivity := factor(sensitivity, levels = c("noRN01", "continuous", "rinPC1"), labels = c("Without RN01", "Continuous score", "RIN-PC1 adjusted"))]
p22 <- function(f, ttl) ggplot(wl[contrast == f], aes(primary, NES_sens)) + geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") + geom_abline(linetype = 2, colour = "#C43C39") + geom_point(size = 0.6, alpha = 0.4, colour = "#264653") +
  facet_grid(sensitivity ~ domain) + labs(x = "Primary model: NES", y = "Sensitivity model: NES", title = ttl) + theme_pub(10)
sv((p22("fetal", "Fetal-facing") | p22("maternal", "Maternal-facing")) + plot_annotation(tag_levels = "a"), "SuppFig_pathway_sensitivity", 13, 7.5)

# ---- placental cell-type marker sets in the six primary comparisons (R5 Fig S23 and Supplementary Table 18)
ct <- copy(gsea[collection == "celltype" & model == "primary"])
ct[, celltype := sub(" markers$", "", sub("^GSE171381 ", "", gene_set))]
ord <- c("Syncytiotrophoblast (STB)", "Villous cytotrophoblast (CTB)", "Extravillous trophoblast (EVT)", "Villous fibroblast", "Decidual stromal cell", "Decidual fibroblast", "Smooth muscle cell", "Endothelial cell",
         "Hofbauer cell", "Antigen-presenting cell", "Monocyte", "Granulocyte", "NK cell", "T cell", "B cell", "Erythroid")
ct[, celltype := factor(celltype, levels = rev(c(intersect(ord, unique(celltype)), setdiff(unique(celltype), ord))))]
ct[, face_lab := factor(ifelse(contrast == "fetal", "Fetal-facing DD vs TD", "Maternal-facing DD vs TD"), levels = c("Fetal-facing DD vs TD", "Maternal-facing DD vs TD"))]
ct[, sig := ifelse(FDR < 0.05, "FDR < 0.05", "FDR >= 0.05")]
ct[, fdr_lab := ifelse(FDR < 0.05, ifelse(FDR < 0.01, "FDR < 0.01", sprintf("FDR = %.3f", FDR)), "")]
fwrite(ct[order(domain, face_lab, FDR)][, .(domain, face = contrast, cell_type = celltype, NGenes, NES, Direction, PValue, FDR, leading_edge)], file.path(TAB, "R3_celltype_marker_GSEA.tsv"), sep = "\t")
xmax <- max(abs(ct$NES)) * 1.45
p23 <- ggplot(ct, aes(NES, celltype)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_segment(aes(x = 0, xend = NES, yend = celltype, colour = Direction)) + geom_point(aes(size = NGenes, colour = Direction, alpha = sig)) +
  geom_text(aes(label = fdr_lab, hjust = ifelse(NES > 0, -0.35, 1.35)), size = 2.4, colour = "grey25") +
  facet_grid(domain ~ face_lab) + scale_x_continuous(limits = c(-xmax, xmax)) +
  scale_colour_manual(values = c(Up = "#C43C39", Down = "#2C7FB8"), name = "Direction in DD") + scale_alpha_manual(values = c(`FDR < 0.05` = 1, `FDR >= 0.05` = 0.35), name = NULL) + scale_size_continuous(range = c(1.5, 5), name = "Genes tested") +
  labs(x = XL, y = NULL, title = "Placental cell-type marker sets (GSE171381, control donors) in the six DD-vs-TD comparisons") +
  theme_pub(11) + theme(axis.text.y = element_text(size = 9), legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"), panel.spacing.x = unit(8, "mm"), panel.spacing.y = unit(4, "mm"))
sv(p23, "SuppFig_celltype_marker_sets_GSEA", 11.5, 11.5)
cat("done;", ct[FDR < 0.05, .N], "cell-type sets at FDR < 0.05\n")
