# Luca's suggestion: PCs of RIN-associated genes as covariates (per face)
# RIN-associated genes are selected within each face from a model ~ RIN + sex + maternal age (outcome not used),
# then PC1-2 of those genes enter the DD/TD model. Sample with missing RIN (maternal-facing RN07) is kept:
# its PCs are computed from expression, so no RIN value is needed downstream.
suppressPackageStartupMessages({ library(data.table); library(limma); library(edgeR) })
ROOT <- getwd(); TAB <- file.path(ROOT, "commsmed", "tables")
o <- readRDS(file.path(ROOT, "commsmed", "R3_objects.rds")); meta <- o$meta
counts <- readRDS(file.path(ROOT, "reviewer2_revision", "results", "cache", "study_lengthScaledTPM_gene_counts.rds"))[o$keep, meta$sample]
DOM <- c(cog = "Cognitive", lang = "Language", mot = "Motor")
read_gmt <- function(f) { l <- strsplit(readLines(f), "\t"); setNames(lapply(l, function(x) x[-(1:2)]), sapply(l, `[`, 1)) }
cp <- read_gmt(file.path(ROOT, "c2.cp.v7.1.symbols.gmt"))
ext <- fread(file.path(ROOT, "reviewer2_yellow_revision_2026-09-08", "tables", "R2_external_gene_sets.tsv"))
fam <- c(split(ext$gene, ext$gene_set)[c("COVID up Gao 2023", "COVID down Gao 2023", "SCZ TWAS Ursini 2023")],
         list(`Reactome IFN a/b` = cp$REACTOME_INTERFERON_ALPHA_BETA_SIGNALING, `KEGG ribosome` = cp$KEGG_RIBOSOME))
res <- list(); info <- list()
for (fc in c("fetal", "maternal")) {
  m <- copy(meta[face == fc]); m[, age_z := as.numeric(scale(ageM))]
  GA <- "ga_birth_weeks" %in% names(m); if (GA) m[, ga_z := as.numeric(scale(ga_birth_weeks))]
  d <- calcNormFactors(DGEList(counts[, m$sample])); lc <- cpm(d, log = TRUE)
  mr <- m[!is.na(rin)]; dr <- model.matrix(as.formula(paste("~ scale(rin) + sex + age_z", if (GA) "+ ga_z" else "")), mr)
  fr <- eBayes(lmFit(voom(d[, mr$sample], dr), dr), robust = TRUE); tr <- topTable(fr, coef = 2, number = Inf)
  rg <- rownames(tr)[tr$adj.P.Val < 0.05]; if (length(rg) < 50) rg <- rownames(tr)[1:500]
  pc <- prcomp(t(lc[rg, ]), scale. = TRUE); m[, `:=`(rinPC1 = pc$x[, 1], rinPC2 = pc$x[, 2])]
  info[[fc]] <- data.table(face = fc, RIN_genes_FDR05 = sum(tr$adj.P.Val < 0.05), genes_used = length(rg),
                           PC1_var = summary(pc)$importance[2, 1], rho_PC1_RIN = cor(m$rinPC1, m$rin, method = "spearman", use = "complete"))
  for (dm in names(DOM)) {
    m[, x := get(paste0(dm, "_grp"))]
    info[[paste(fc, dm)]] <- data.table(face = fc, domain = DOM[dm], PC1_DD_vs_TD_wilcoxP = wilcox.test(rinPC1 ~ x, m, exact = FALSE)$p.value)
    for (cv in list(c(), "rinPC1", c("rinPC1", "rinPC2"))) {
      des <- model.matrix(as.formula(paste("~ x + sex + age_z", if (GA) "+ ga_z" else "", if (length(cv)) paste("+", paste(cv, collapse = " + ")) else "")), m)
      v <- voom(d, des); f <- eBayes(lmFit(v, des), robust = TRUE)
      tt <- topTable(f, coef = "xDD", number = Inf, sort.by = "none")
      idx <- ids2indices(fam, rownames(v)); ce <- camera(v, idx, des, contrast = which(colnames(des) == "xDD"), inter.gene.cor = NA)
      lab <- if (length(cv)) paste(cv, collapse = "+") else "none"
      res[[paste(fc, dm, lab)]] <- list(genes = data.table(face = fc, domain = DOM[dm], adj = lab, gene = rownames(tt), P = tt$P.Value),
        sets = data.table(face = fc, domain = DOM[dm], adj = lab, set = rownames(ce), dir = ce$Direction, P = ce$PValue))
    }
  }
}
g <- rbindlist(lapply(res, `[[`, "genes")); s <- rbindlist(lapply(res, `[[`, "sets"))
g[, FDR_pooled6 := p.adjust(P, "BH"), by = adj]; s[, FDR_pooled := p.adjust(P, "BH"), by = adj]
gs <- g[, .(nominal_P05 = sum(P < 0.05), FDR05_pooled6 = sum(FDR_pooled6 < 0.05)), by = .(adj, face, domain)]
fwrite(rbindlist(info, fill = TRUE), file.path(TAB, "R3_rinPC_info.tsv"), sep = "\t"); fwrite(gs, file.path(TAB, "R3_rinPC_DE_summary.tsv"), sep = "\t"); fwrite(s, file.path(TAB, "R3_rinPC_camera_family.tsv"), sep = "\t")
print(rbindlist(info, fill = TRUE)); print(dcast(gs, face + domain ~ adj, value.var = c("nominal_P05", "FDR05_pooled6")))
print(s[, .(min_P = signif(min(P), 2), min_FDR = signif(min(FDR_pooled), 2)), by = adj])
print(dcast(s[set == "KEGG ribosome" & face == "fetal"], domain ~ adj, value.var = "P"))
