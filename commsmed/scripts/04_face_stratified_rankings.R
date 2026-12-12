# Communications Medicine rewrite (Luca's plan): separate maternal-facing and fetal-facing models.
# For each face x domain: limma-voom DD vs TD, covariates offspring sex + standardized maternal age
# (gestational age to be added when the per-child file commsmed/data/participant_clinical.tsv exists).
# Writes moderated-t rankings for pre-ranked GSEA (scripts/05_gsea_prerank.py) and camera results
# (correlation-aware sensitivity) for the same gene-set collections.
# Models: base; noRN01; rinPC1 (PC1 of the 500 most RIN-associated genes, see 03_rin_gene_pcs.R); continuous score.
suppressPackageStartupMessages({ library(data.table); library(limma); library(edgeR) })
ROOT <- getwd(); TAB <- file.path(ROOT, "commsmed", "tables"); R4 <- file.path(ROOT, "commsmed", "data", "round4")  # round-4 data folder (link or copy)
o <- readRDS(file.path(ROOT, "commsmed", "R3_objects.rds")); meta <- o$meta
counts <- readRDS(file.path(ROOT, "reviewer2_revision", "results", "cache", "study_lengthScaledTPM_gene_counts.rds"))[o$keep, meta$sample]
clin_f <- file.path(ROOT, "commsmed", "data", "participant_clinical.tsv"); HAS_GA <- file.exists(clin_f)
if (HAS_GA && !"ga_birth_weeks" %in% names(meta)) meta <- merge(meta, fread(clin_f)[, .(participant, ga_birth_weeks)], by = "participant", sort = FALSE)
COVS <- if (HAS_GA) c("sex", "age_z", "ga_z") else c("sex", "age_z")
DOM <- c(cog = "Cognitive", lang = "Language", mot = "Motor")
read_gmt <- function(f) { l <- strsplit(readLines(f), "\t"); setNames(lapply(l, function(x) x[-(1:2)]), sapply(l, `[`, 1)) }
ext <- fread(file.path(ROOT, "commsmed", "data", "external_gene_sets_R5.tsv"))
coll <- list(C2CP = read_gmt(file.path(ROOT, "c2.cp.v7.1.symbols.gmt")), external = split(ext$gene, ext$gene_set),
             celltype = read_gmt(file.path(R4, "placenta_celltype_markers_GSE171381.gmt")))
rk <- list(); cam <- list()
for (fc in c("fetal", "maternal")) {
  M <- copy(meta[face == fc]); M[, age_z := as.numeric(scale(ageM))]
  if (HAS_GA) M[, ga_z := as.numeric(scale(ga_birth_weeks))]
  D <- calcNormFactors(DGEList(counts[, M$sample])); lc <- cpm(D, log = TRUE)
  mr <- M[!is.na(rin)]; dr <- model.matrix(as.formula(paste("~ scale(rin) +", paste(COVS, collapse = " + "))), mr)
  tr <- topTable(eBayes(lmFit(voom(D[, mr$sample], dr), dr), robust = TRUE), coef = 2, number = Inf)
  M[, rinPC1 := prcomp(t(lc[rownames(tr)[1:500], ]), scale. = TRUE)$x[, 1]]
  for (dm in names(DOM)) for (mod in c("base", "noRN01", "rinPC1", "continuous")) {
    m <- copy(M); if (mod == "noRN01") m <- m[participant != "RN01"]
    m[, x := if (mod == "continuous") -as.numeric(scale(get(dm))) else factor(get(paste0(dm, "_grp")), c("TD", "DD"))]
    covs <- c(COVS, if (mod == "rinPC1") "rinPC1")
    d <- calcNormFactors(DGEList(counts[, m$sample]))
    des <- model.matrix(as.formula(paste("~ x +", paste(covs, collapse = " + "))), m); cf <- colnames(des)[2]
    v <- voom(d, des); f <- eBayes(lmFit(v, des), robust = TRUE); tt <- topTable(f, coef = cf, number = Inf, sort.by = "none")
    rk[[paste(fc, dm, mod)]] <- data.table(face = fc, domain = DOM[dm], model = mod, gene = rownames(tt), logFC = tt$logFC, t = tt$t, P = tt$P.Value, FDR = tt$adj.P.Val)
    for (cn in names(coll)) {
      ce <- camera(v, ids2indices(coll[[cn]], rownames(v), remove.empty = TRUE), des, contrast = cf, inter.gene.cor = NA, sort = FALSE)
      cam[[paste(fc, dm, mod, cn)]] <- data.table(face = fc, domain = DOM[dm], model = mod, collection = cn, gene_set = rownames(ce), NGenes = ce$NGenes, Direction = ce$Direction, PValue = ce$PValue, FDR = ce$FDR)
    }
  }
}
rk <- rbindlist(rk); cam <- rbindlist(cam)
fwrite(rk, file.path(TAB, "R3_face_stratified_rankings.tsv.gz"), sep = "\t")
fwrite(cam, file.path(TAB, "R3_camera_face_stratified.tsv"), sep = "\t")
fwrite(rk[, .(FDR05 = sum(FDR < 0.05), nominal_P05 = sum(P < 0.05), nominal_P05_LFC1 = sum(P < 0.05 & abs(logFC) >= 1)), by = .(face, domain, model)],
       file.path(TAB, "R3_face_stratified_DE_counts.tsv"), sep = "\t")
cat("GA covariate:", HAS_GA, "\n"); print(cam[FDR < 0.05, .N, by = .(model, collection)])
