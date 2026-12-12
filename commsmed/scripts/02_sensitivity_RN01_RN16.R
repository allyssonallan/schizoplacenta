# Sensitivity of the face-stratified models to RN01 (lowest scores) and RN16 (chrY signal in a female fetal-facing library)
suppressPackageStartupMessages({ library(data.table); library(limma); library(edgeR) })
ROOT <- getwd(); TAB <- file.path(ROOT, "commsmed", "tables")
o <- readRDS(file.path(ROOT, "commsmed", "R3_objects.rds")); meta <- o$meta
counts <- readRDS(file.path(ROOT, "reviewer2_revision", "results", "cache", "study_lengthScaledTPM_gene_counts.rds"))[o$keep, meta$sample]
DOM <- c(cog = "Cognitive", lang = "Language", mot = "Motor")
fitf <- function(fc, dom, outcome, drop) {
  m <- copy(meta[face == fc & !participant %in% drop]); m[, age_z := as.numeric(scale(ageM))]
  m[, x := if (outcome == "group") get(paste0(dom, "_grp")) else -as.numeric(scale(get(dom)))]
  if ("ga_birth_weeks" %in% names(m)) m[, ga_z := as.numeric(scale(ga_birth_weeks))]
  des <- model.matrix(as.formula(paste("~ x + sex + age_z", if ("ga_z" %in% names(m)) "+ ga_z" else "")), m); v <- voom(calcNormFactors(DGEList(counts[, m$sample])), des)
  as.data.table(topTable(eBayes(lmFit(v, des), robust = TRUE), coef = 2, number = Inf, sort.by = "none"), keep.rownames = "gene")[, .(gene, logFC, P.Value)]
}
grid <- CJ(face = c("fetal", "maternal"), dom = names(DOM), outcome = c("group", "continuous"), drop = c("none", "RN01", "RN16", "RN01+RN16"))
out <- rbindlist(lapply(seq_len(nrow(grid)), function(i) { g <- grid[i]; dr <- if (g$drop == "none") character() else strsplit(g$drop, "\\+")[[1]]
  fitf(g$face, g$dom, g$outcome, dr)[, `:=`(face = g$face, domain = DOM[g$dom], outcome = g$outcome, excluded = g$drop)] }))
out[, FDR_within := p.adjust(P.Value, "BH"), by = .(face, domain, outcome, excluded)]
out[, FDR_pooled6 := p.adjust(P.Value, "BH"), by = .(outcome, excluded)]
s <- out[, .(nominal_P05 = sum(P.Value < 0.05), FDR05_within = sum(FDR_within < 0.05), FDR05_pooled6 = sum(FDR_pooled6 < 0.05),
             top_genes_pooled = paste(head(gene[order(P.Value)][sort(FDR_pooled6, index.return = TRUE)$ix <= sum(FDR_pooled6 < 0.05)], 0), collapse = "")), by = .(outcome, excluded, face, domain)]
s[, top_genes_pooled := NULL]
hits <- out[FDR_pooled6 < 0.05, .(outcome, excluded, face, domain, gene, logFC = round(logFC, 2), P = signif(P.Value, 2), FDR_pooled6 = signif(FDR_pooled6, 2))][order(outcome, excluded, P)]
fwrite(s, file.path(TAB, "R3_sensitivity_RN01_RN16_summary.tsv"), sep = "\t"); fwrite(hits, file.path(TAB, "R3_sensitivity_RN01_RN16_pooledFDR_hits.tsv"), sep = "\t")
print(dcast(s, outcome + face + domain ~ excluded, value.var = "FDR05_pooled6")); print(hits)
