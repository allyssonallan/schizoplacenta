# Figures 2-4: one figure per Bayley-III domain from the primary face-stratified models
# (offspring sex + maternal age + gestational age at birth).
#   a  PCA of all 30 biopsies (TMM log-CPM, 1,000 most variable genes), coloured by DD/TD in that domain
#   b,c volcano plots, fetal-facing and maternal-facing DD vs TD; highlighted: P < 0.001 and |log2FC| >= 1
#       (descriptive threshold, Methods); genes with FDR < 0.05 are labelled in bold
#   d   pre-ranked GSEA (both faces): published placental sets, placental cell-type markers and the canonical pathways
#       with the largest |NES| among those at FDR < 0.05; filled = FDR < 0.05, open = not significant
# Run from the project root: Rscript commsmed/scripts/14_figures_per_domain.R
suppressPackageStartupMessages({ library(data.table); library(limma); library(edgeR); library(ggplot2); library(ggrepel); library(patchwork) })
ROOT <- getwd(); W <- file.path(ROOT, "commsmed"); TAB <- file.path(W, "tables"); FIG <- file.path(W, "figures")
o <- readRDS(file.path(W, "R3_objects.rds")); meta <- as.data.table(o$meta)
counts <- readRDS(file.path(ROOT, "reviewer2_revision", "results", "cache", "study_lengthScaledTPM_gene_counts.rds"))[o$keep, meta$sample]
lc <- cpm(calcNormFactors(DGEList(counts)), log = TRUE)
top <- head(order(apply(lc, 1, var), decreasing = TRUE), 1000)
pc <- prcomp(t(lc[top, ])); ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pcs <- data.table(sample = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2])[meta, on = "sample"]
rk <- fread(file.path(TAB, "R3_face_stratified_rankings.tsv.gz"))[model == "base"]
g <- fread(file.path(TAB, "R3_gsea_prerank_face_stratified.tsv.gz"))[model == "base"]
ge <- file.path(TAB, "R3_gsea_prerank_face_stratified_external.tsv.gz")
if (file.exists(ge)) g <- rbind(g[collection != "external"], fread(ge)[model == "base"])
pal <- c(TD = "#2c7bb6", DD = "#d7191c")
th <- theme_classic(base_size = 8) + theme(plot.title = element_text(size = 8.5, face = "bold"), legend.key.size = unit(3, "mm"))
fixed <- c(`COVID down Gao 2023` = "SARS-CoV-2 placenta down (Gao 2023)", `COVID up Gao 2023` = "SARS-CoV-2 placenta up (Gao 2023)",
           `SCZ TWAS Ursini 2023` = "Schizophrenia placental TWAS (Ursini 2023)",
           `SCZ GWAS placenta-implicated (Ursini 2023 S1; 56)` = "Schizophrenia GWAS, placenta-implicated (Ursini 2023)",
           `PlacPRS1 schizophrenia genes (Ursini 2021; 66)` = "Placental PRS genes (Ursini 2021)",
           `GSE171381 Syncytiotrophoblast (STB) markers` = "Syncytiotrophoblast markers",
           `GSE171381 Villous cytotrophoblast (CTB) markers` = "Cytotrophoblast markers",
           `GSE171381 Endothelial cell markers` = "Endothelial cell markers", `GSE171381 Hofbauer cell markers` = "Hofbauer cell markers")
nice <- function(x) {
  src <- c(KEGG = "KEGG", REACTOME = "Reactome", PID = "PID", BIOCARTA = "BioCarta")
  p <- sub("_.*", "", x); r <- tolower(gsub("_", " ", sub("^[A-Z0-9]+_", "", x)))
  out <- ifelse(p %in% names(src), paste0(src[p], ": ", r), x)
  ifelse(nchar(out) > 48, paste0(substr(out, 1, 46), "..."), out)
}
DOMS <- c(cog = "Cognitive", lang = "Language", mot = "Motor"); NUM <- c(cog = 2, lang = 3, mot = 4)
for (dk in names(DOMS)) {
  dn <- DOMS[[dk]]
  pcs[, grp := factor(get(paste0(dk, "_grp")), c("DD", "TD"))]
  n <- pcs[face == "fetal", table(grp)]
  a <- ggplot(pcs, aes(PC1, PC2, colour = grp)) + stat_ellipse(aes(group = grp), level = 0.95, linewidth = 0.3) +
    geom_point(aes(shape = face), size = 1.8, stroke = 0.6) +
    scale_shape_manual(values = c(maternal = 1, fetal = 16), labels = c(maternal = "Maternal-facing", fetal = "Fetal-facing"), name = NULL) +
    scale_colour_manual(values = pal, labels = c(DD = sprintf("DD (n = %d)", n[["DD"]]), TD = sprintf("TD (n = %d)", n[["TD"]])), name = NULL) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]), title = "All biopsies", subtitle = "PCA, 1,000 most variable genes") + th + theme(plot.subtitle = element_text(size = 7)) + theme(legend.position = "bottom", legend.box = "vertical", legend.margin = margin())
  volc <- function(fc) {
    d <- rk[face == fc & domain == dn][, `:=`(lp = -log10(P), hi = P < 0.001 & abs(logFC) >= 1)]
    d[, col := fifelse(hi & logFC > 0, "up", fifelse(hi & logFC < 0, "down", "none"))]
    labd <- rbind(d[hi == TRUE][order(P)][1:min(.N, 8)], d[FDR < 0.05])[!is.na(gene)]; labd <- unique(labd, by = "gene")
    ggplot(d, aes(logFC, lp)) + geom_point(data = d[col == "none"], colour = "grey75", size = 0.3) +
      geom_point(data = d[col != "none"], aes(colour = col), size = 0.9) +
      geom_hline(yintercept = 3, linetype = 2, linewidth = 0.25, colour = "grey40") + geom_vline(xintercept = c(-1, 1), linetype = 2, linewidth = 0.25, colour = "grey40") +
      geom_text_repel(data = labd, aes(label = gene, fontface = ifelse(FDR < 0.05, "bold", "plain")), size = 2.1, max.overlaps = 30, segment.size = 0.2, min.segment.length = 0, box.padding = 0.4, force = 3, seed = 1) +
      scale_colour_manual(values = c(up = "#d7191c", down = "#2c7bb6"), guide = "none") + scale_y_continuous(expand = expansion(mult = c(0.02, 0.22))) +
      labs(x = "log2 fold change (DD vs TD)", y = "-log10 P", title = paste(ifelse(fc == "fetal", "Fetal", "Maternal"), "facing", sep = "-"), subtitle = sprintf("%d genes with P < 0.001 and fold change >= 2", sum(d$hi))) + th + theme(plot.subtitle = element_text(size = 7))
  }
  lolli <- function() {
    d <- g[domain == dn]
    pick <- d[gene_set %in% names(fixed)][, `:=`(lab = fixed[gene_set], grp = ifelse(collection == "celltype", "Cell-type\nmarkers", "Published\nplacental sets"))]
    top <- d[collection == "C2CP" & FDR < 0.05][order(-abs(NES))]
    cps <- unique(c(head(top[face == "fetal"]$gene_set, 6), head(top[face == "maternal"]$gene_set, 6)))
    cp <- d[collection == "C2CP" & gene_set %in% cps][, `:=`(lab = nice(gene_set), grp = "Canonical\npathways")]
    x <- rbind(pick, cp, use.names = TRUE)
    x[, sig := factor(ifelse(FDR < 0.05, "FDR < 0.05", "Not significant"), c("FDR < 0.05", "Not significant"))]
    x[, grp := factor(grp, c("Published\nplacental sets", "Cell-type\nmarkers", "Canonical\npathways"))]
    ord <- x[face == "fetal"][order(grp, NES)]$lab; x[, lab := factor(lab, unique(c(ord, x$lab)))]
    x[, face := factor(ifelse(face == "fetal", "Fetal-facing", "Maternal-facing"), c("Fetal-facing", "Maternal-facing"))]
    x[, up := factor(ifelse(NES > 0, "up", "down"), c("up", "down"))]
    stopifnot(!anyNA(x$NES))
    ggplot(x, aes(x = NES, y = lab)) + geom_vline(xintercept = 0, linewidth = 0.25) +
      geom_segment(aes(x = 0, xend = NES, y = lab, yend = lab, colour = up), linewidth = 0.4) +
      geom_point(aes(size = NGenes, shape = sig, colour = up), fill = "white", stroke = 0.6) +
      scale_shape_manual(values = c(`FDR < 0.05` = 16, `Not significant` = 21), name = NULL, drop = FALSE) +
      scale_size(range = c(0.8, 3), name = "Genes in set", breaks = c(25, 100, 300)) +
      scale_colour_manual(values = c(up = "#d7191c", down = "#2c7bb6"), guide = "none") +
      facet_grid(grp ~ face, scales = "free_y", space = "free_y") +
      labs(x = "Normalized enrichment score, NES (positive = higher in DD)", y = NULL, title = "Pre-ranked GSEA") +
      th + theme(strip.text.y = element_text(angle = 0, hjust = 0, size = 6.5), strip.text.x = element_text(face = "bold"), strip.background = element_blank(),
                 panel.border = element_rect(fill = NA, colour = "grey80"), legend.position = "right")
  }
  top_row <- (a + labs(tag = "a")) | (volc("fetal") + labs(tag = "b")) | (volc("maternal") + labs(tag = "c"))
  p <- wrap_elements(full = top_row) / wrap_elements(full = lolli() + labs(tag = "d")) +
    plot_layout(heights = c(1, 1.25)) + plot_annotation(title = sprintf("%s development", dn), theme = theme(plot.title = element_text(size = 10, face = "bold")))
  f <- sprintf("Fig%d_%s", NUM[[dk]], tolower(dn))
  ggsave(file.path(FIG, paste0(f, ".png")), p, width = 180, height = 210, units = "mm", dpi = 300)
  ggsave(file.path(FIG, paste0(f, ".pdf")), p, width = 180, height = 210, units = "mm")
  cat(f, "\n")
}
