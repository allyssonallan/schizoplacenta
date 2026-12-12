# =============================================================================
# Reviewer 3 (Mol Psychiatry 2026MP000357R) reanalysis for Communications Medicine
#  - face-stratified models (fetal-facing and maternal-facing fitted separately)
#  - offspring sex always in the model; gestational age at birth when available
#  - Bayley assessment timing (number of visits, age at assessment) by DD/TD
#  - multiple-testing correction pooled across the three Bayley domains
#  - correlation-aware gene-set tests (camera, inter.gene.cor estimated) on a
#    small pre-specified family of sets, pooled BH across domains x faces x sets
#  - tissue composition of the maternal-facing biopsies (XIST / chrY genes)
#  - RNA-quality diagnostics (RIN by group, transcript-length bias, ribosome score)
# Run from the project root:  Rscript commsmed/scripts/01_reviewer3_reanalysis.R
# Optional: commsmed/data/participant_clinical.tsv with columns
#   participant, ga_birth_weeks, preeclampsia (0/1), gdm (0/1), ... (see README)
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(limma); library(edgeR) })
set.seed(20261211)
ROOT <- getwd()
OUT  <- file.path(ROOT, "commsmed"); TAB <- file.path(OUT, "tables"); dir.create(TAB, recursive = TRUE, showWarnings = FALSE)
for (d in c(file.path(OUT, "manuscript"), file.path(OUT, "figures"))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, f) fwrite(as.data.table(x), file.path(TAB, f), sep = "\t", na = "NA")
DOM <- c(cog = "Cognitive", lang = "Language", mot = "Motor")

# ------------------------------------------------------------------ metadata
visits <- fread(file.path(ROOT, "0_TableCode.tsv"))
first  <- visits[!duplicated(mascgenRN)]
per <- visits[, .(n_visits = .N, mean_age_assess = mean(ageRN), min_age = min(ageRN), max_age = max(ageRN),
                  cog = mean(QuantCRN), lang = mean(QuantLRN), mot = mean(QuantQRN)), by = .(participant = mascgenRN)]
part <- merge(first[, .(participant = mascgenRN, f = masctranscRN, m = masctransM, sex, ageM, RINrn, RINm, PPRN, VUSRN)], per, by = "participant", sort = FALSE)
clin_file <- file.path(OUT, "data", "participant_clinical.tsv")
HAS_GA <- file.exists(clin_file)
if (HAS_GA) { clin <- fread(clin_file); part <- merge(part, clin, by = "participant", all.x = TRUE, sort = FALSE) }
for (d in names(DOM)) part[, (paste0(d, "_grp")) := factor(ifelse(get(d) < 90, "DD", "TD"), levels = c("TD", "DD"))]
wt(part, "R3_participant_table.tsv")

# ------------------------------------------------------------------ Bayley timing by group (reviewer point on age at assessment)
timing <- rbindlist(lapply(names(DOM), function(d) {
  g <- part[[paste0(d, "_grp")]]
  rbindlist(lapply(c("n_visits", "mean_age_assess", "min_age", "max_age"), function(v) {
    x <- part[[v]]
    data.table(domain = DOM[d], variable = v, DD_mean = mean(x[g == "DD"]), DD_sd = sd(x[g == "DD"]), TD_mean = mean(x[g == "TD"]), TD_sd = sd(x[g == "TD"]),
               wilcox_P = suppressWarnings(wilcox.test(x ~ g, exact = FALSE)$p.value),
               spearman_rho_with_score = suppressWarnings(cor(x, part[[d]], method = "spearman")))
  }))
}))
wt(timing, "R3_bayley_timing_by_group.tsv")
# within-child change across visits (children with >= 2 visits)
traj <- visits[, if (.N >= 2) .(n = .N, span_months = max(ageRN) - min(ageRN), d_cog = QuantCRN[which.max(ageRN)] - QuantCRN[which.min(ageRN)],
                               d_lang = QuantLRN[which.max(ageRN)] - QuantLRN[which.min(ageRN)], d_mot = QuantQRN[which.max(ageRN)] - QuantQRN[which.min(ageRN)]), by = .(participant = mascgenRN)]
wt(traj, "R3_bayley_within_child_change.tsv")
# does the DD/TD label change if the first, last or closest-to-24-month visit is used instead of the mean?
lab <- rbindlist(lapply(names(DOM), function(d) {
  sc <- c(cog = "QuantCRN", lang = "QuantLRN", mot = "QuantQRN")[d]
  v <- visits[, .(first = get(sc)[which.min(ageRN)], last = get(sc)[which.max(ageRN)], c24 = get(sc)[order(abs(ageRN - 24), -ageRN)][1], mean = mean(get(sc))), by = .(participant = mascgenRN)]
  data.table(domain = DOM[d], agree_first = mean((v$first < 90) == (v$mean < 90)), agree_last = mean((v$last < 90) == (v$mean < 90)), agree_closest24 = mean((v$c24 < 90) == (v$mean < 90)))
}))
wt(lab, "R3_bayley_label_agreement.tsv")

# ------------------------------------------------------------------ counts (cached tximport lengthScaledTPM, EnsDb v86 gene symbols)
counts <- readRDS(file.path(ROOT, "reviewer2_revision", "results", "cache", "study_lengthScaledTPM_gene_counts.rds"))
meta <- rbind(part[, .(sample = m, participant, face = "maternal", rin = RINm)], part[, .(sample = f, participant, face = "fetal", rin = RINrn)])
meta <- merge(meta, part[, !c("f", "m", "RINrn", "RINm")], by = "participant", sort = FALSE)
meta[, face := factor(face, levels = c("maternal", "fetal"))]; meta[, sex := factor(sex, levels = c("F", "M"))]; meta[, participant := factor(participant)]
counts <- counts[, meta$sample]
dge0 <- DGEList(counts); keep <- rowSums(cpm(dge0) > 1) >= 5
dge  <- calcNormFactors(dge0[keep, , keep.lib.sizes = FALSE], method = "TMM")
logcpm <- cpm(dge, log = TRUE)
cat("Genes retained:", nrow(dge), "(manuscript: 18,972)\n")

# ------------------------------------------------------------------ tissue composition of the biopsies (reviewer point on maternal tissue / tissue-specificity)
ygenes <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY", "TXLNGY", "NLGN4Y"), rownames(logcpm))
cpmlin <- cpm(dge)
comp <- meta[, .(sample, participant, face, sex)]
comp[, Y_cpm := colSums(cpmlin[ygenes, sample, drop = FALSE])]
# XIST is non-coding and absent from the kallisto cDNA index, so composition is estimated from chrY genes only:
# in a male pregnancy, chrY transcripts come only from fetal (placental) cells; the paired fetal-facing (chorionic) biopsy is the reference
comp <- merge(comp, comp[face == "fetal", .(participant, Y_ref = Y_cpm)], by = "participant")
comp[sex == "M", fetal_fraction_Y_vs_paired_fetal := Y_cpm / Y_ref]
wt(comp, "R3_tissue_composition_sex_genes.tsv")
cat("\nchrY expression (sum CPM) by face; ratio = maternal-facing / paired fetal-facing in male pregnancies\n"); print(comp[, .(participant, sex, face, Y_cpm = round(Y_cpm, 1), ratio_vs_paired_fetal = round(fetal_fraction_Y_vs_paired_fetal, 2))][order(sex, participant, face)])

# ------------------------------------------------------------------ RNA quality diagnostics
ri <- rbindlist(lapply(meta$sample, function(s) {
  dir <- visits[masctranscRN == s, masctranscRN1][1]; if (is.na(dir)) dir <- visits[masctransM == s, masctransM1][1]
  j <- jsonlite::fromJSON(file.path(ROOT, dir, "run_info.json")); data.table(sample = s, n_processed = j$n_processed, p_pseudoaligned = j$p_pseudoaligned)
}))
# gene length (median Ensembl cDNA length per gene symbol) -> per-sample transcript-length bias index
hdr <- fread(cmd = sprintf("gzcat '%s' | grep '>' ", file.path(ROOT, "Homo_sapiens.GRCh38.cdna.all.fa.gz")), header = FALSE, sep = "\n")[[1]]
glen <- data.table(tx = sub(">(\\S+).*", "\\1", hdr), gene = sub(".*gene_symbol:(\\S+).*", "\\1", hdr))
abund <- fread(file.path(ROOT, "commsmed", "data", "transcript_lengths.tsv"))[, .(tx = target_id, length)]  # kallisto index transcript lengths
glen <- merge(glen, abund, by = "tx")[, .(len = median(length)), by = gene]
gl <- glen[gene %in% rownames(logcpm)]; lc <- logcpm[gl$gene, ] - rowMeans(logcpm[gl$gene, ])
ri[, length_bias_slope := sapply(sample, function(s) coef(lm(lc[, s] ~ log2(gl$len)))[2])]
ribo <- intersect(grep("^RP[SL][0-9]", rownames(logcpm), value = TRUE), rownames(logcpm))
ri[, ribosomal_protein_score := colMeans(t(scale(t(logcpm[ribo, sample]))))]
ri <- merge(meta[, .(sample, participant, face, rin, cog_grp, lang_grp, mot_grp)], ri, by = "sample")
wt(ri, "R3_rna_quality_per_sample.tsv")
qsum <- rbindlist(lapply(c("rin", "length_bias_slope", "ribosomal_protein_score", "p_pseudoaligned"), function(v) rbindlist(lapply(levels(ri$face), function(fc) {
  x <- ri[face == fc]; data.table(face = fc, metric = v, spearman_with_RIN = if (v == "rin") NA else cor(x[[v]], x$rin, method = "spearman", use = "complete"),
    rbindlist(lapply(names(DOM), function(d) { g <- x[[paste0(d, "_grp")]]; data.table(domain = DOM[d], DD_mean = mean(x[[v]][g == "DD"], na.rm = TRUE), TD_mean = mean(x[[v]][g == "TD"], na.rm = TRUE),
      wilcox_P = suppressWarnings(wilcox.test(x[[v]] ~ g, exact = FALSE)$p.value)) })))
}))))
wt(qsum, "R3_rna_quality_by_group.tsv")

# ------------------------------------------------------------------ differential expression
# A) face-stratified (primary for Communications Medicine): one model per face, n = 15 pregnancies
fit_face <- function(fc, dom, covs = c("sex", "age_z"), outcome = c("group", "continuous"), drop = NULL) {
  outcome <- match.arg(outcome)
  m <- copy(meta[face == fc]); if (!is.null(drop)) m <- m[!participant %in% drop]
  need <- c(rin_z = "rin", ga_z = "ga_birth_weeks")[intersect(c("rin_z", "ga_z"), covs)]
  if (length(need)) m <- m[complete.cases(m[, need, with = FALSE])]
  m[, age_z := as.numeric(scale(ageM))]; m[, rin_z := as.numeric(scale(rin))]; m[, assess_z := as.numeric(scale(mean_age_assess))]
  if ("ga_z" %in% covs) m[, ga_z := as.numeric(scale(ga_birth_weeks))]
  m[, x := if (outcome == "group") get(paste0(dom, "_grp")) else -as.numeric(scale(get(dom)))]  # continuous oriented: positive = lower score
  d <- calcNormFactors(DGEList(counts[keep, m$sample]))
  des <- model.matrix(as.formula(paste("~ x +", paste(covs, collapse = " + "))), m); colnames(des) <- make.names(colnames(des))
  stopifnot(qr(des)$rank == ncol(des))
  v <- voom(d, des); fit <- eBayes(lmFit(v, des), robust = TRUE)
  cf <- grep("^x", colnames(des), value = TRUE)
  list(tab = as.data.table(topTable(fit, coef = cf, number = Inf, sort.by = "none"), keep.rownames = "gene"), v = v, des = des, coef = cf, n = nrow(m), df = nrow(m) - ncol(des))
}
# primary covariates (Luca): offspring sex + maternal age + gestational age at birth when available
B <- if (HAS_GA) c("sex", "age_z", "ga_z") else c("sex", "age_z")
covsets <- list(base = B, assess_age = c(B, "assess_z"), rin = c(B, "rin_z"))
if (HAS_GA) covsets$noGA <- c("sex", "age_z")
res <- list()
for (cs in names(covsets)) for (fc in c("fetal", "maternal")) for (d in names(DOM)) {
  res[[paste(cs, fc, d, "group", sep = "|")]] <- fit_face(fc, d, covsets[[cs]])
  if (cs == "base") { res[[paste(cs, fc, d, "continuous", sep = "|")]] <- fit_face(fc, d, covsets[[cs]], "continuous")
                      res[[paste("noRN01", fc, d, "group", sep = "|")]] <- fit_face(fc, d, covsets[[cs]], drop = "RN01") }
}
de <- rbindlist(lapply(names(res), function(k) { p <- strsplit(k, "\\|")[[1]]; res[[k]]$tab[, .(gene, logFC, t, P.Value, adj.P.Val, model = p[1], face = p[2], domain = DOM[p[3]], outcome = p[4], n = res[[k]]$n, resid_df = res[[k]]$df)] }))
# pooled BH across the three domains (per face) and across all six domain x face tests (reviewer request)
de[, FDR_pooled_3domains := p.adjust(P.Value, "BH"), by = .(model, outcome, face)]
de[, FDR_pooled_6tests := p.adjust(P.Value, "BH"), by = .(model, outcome)]
fwrite(de, file.path(TAB, "R3_DE_face_stratified_all_models.tsv.gz"), sep = "\t")
de_sum <- de[, .(n = n[1], resid_df = resid_df[1], min_P = min(P.Value), nominal_P05 = sum(P.Value < 0.05), expected_by_chance = round(0.05 * .N),
                 FDR05_within = sum(adj.P.Val < 0.05), FDR05_pooled_3domains = sum(FDR_pooled_3domains < 0.05), FDR05_pooled_6 = sum(FDR_pooled_6tests < 0.05),
                 min_FDR_within = min(adj.P.Val), min_FDR_pooled6 = min(FDR_pooled_6tests)), by = .(model, outcome, face, domain)]
wt(de_sum, "R3_DE_summary.tsv"); cat("\nGene-level summary (face-stratified)\n"); print(de_sum)

# P-value histograms: uniform = no signal beyond chance; pi0 estimate
pi0 <- de[, .(pi0 = propTrueNull(P.Value, method = "lfdr")), by = .(model, outcome, face, domain)]
wt(pi0, "R3_DE_pi0.tsv")

# B) the previous joint model (both faces, face x outcome, pregnancy-blocked), with pooled correction, for comparison only
joint <- rbindlist(lapply(names(DOM), function(d) {
  m <- copy(meta); m[, age_z := as.numeric(scale(ageM))]; m[, x := get(paste0(d, "_grp"))]
  des <- model.matrix(~ face * x + age_z + sex, m); colnames(des) <- make.names(colnames(des))
  v0 <- voom(dge, des); dc <- duplicateCorrelation(v0, des, block = m$participant)
  v <- voom(dge, des, block = m$participant, correlation = dc$consensus.correlation)
  fit <- lmFit(v, des, block = m$participant, correlation = dc$consensus.correlation)
  cm <- makeContrasts(fetal = xDD + facefetal.xDD, maternal = xDD, levels = des)
  f2 <- eBayes(contrasts.fit(fit, cm), robust = TRUE)
  rbind(as.data.table(topTable(f2, "fetal", Inf, sort.by = "none"), keep.rownames = "gene")[, face := "fetal"],
        as.data.table(topTable(f2, "maternal", Inf, sort.by = "none"), keep.rownames = "gene")[, face := "maternal"])[, domain := DOM[d]]
}))
joint[, FDR_pooled_6tests := p.adjust(P.Value, "BH")]
jsum <- joint[, .(nominal_P05_absLFC1 = sum(P.Value < 0.05 & abs(logFC) >= 1), FDR05_within = sum(adj.P.Val < 0.05), FDR05_pooled = sum(FDR_pooled_6tests < 0.05), min_FDR_within = min(adj.P.Val)), by = .(domain, face)]
wt(jsum, "R3_DE_joint_model_reproduction.tsv"); cat("\nJoint model reproduction (manuscript: 280/445, 251/622, 285/726 nominal)\n"); print(jsum)

# ------------------------------------------------------------------ correlation-aware gene-set tests on a pre-specified family
read_gmt <- function(f) { l <- strsplit(readLines(f), "\t"); setNames(lapply(l, function(x) x[-(1:2)]), sapply(l, `[`, 1)) }
cp <- read_gmt(file.path(ROOT, "c2.cp.v7.1.symbols.gmt"))
ext <- fread(file.path(ROOT, "reviewer2_yellow_revision_2026-09-08", "tables", "R2_external_gene_sets.tsv"))
fam <- c(split(ext$gene, ext$gene_set)[c("COVID up Gao 2023", "COVID down Gao 2023", "SCZ TWAS Ursini 2023")],
         list(`Reactome interferon alpha/beta signaling` = cp$REACTOME_INTERFERON_ALPHA_BETA_SIGNALING, `KEGG ribosome` = cp$KEGG_RIBOSOME))
cam <- rbindlist(lapply(names(res), function(k) {
  p <- strsplit(k, "\\|")[[1]]; r <- res[[k]]
  idx <- ids2indices(fam, rownames(r$v)); idx <- idx[lengths(idx) >= 5]
  ce <- camera(r$v, idx, r$des, contrast = which(colnames(r$des) == r$coef), inter.gene.cor = NA)
  cf <- camera(r$v, idx, r$des, contrast = which(colnames(r$des) == r$coef), inter.gene.cor = 0.01)
  data.table(gene_set = rownames(ce), n_genes = ce$NGenes, direction = ce$Direction, P_camera_estimated = ce$PValue, P_camera_fixed0.01 = cf[rownames(ce), "PValue"],
             model = p[1], face = p[2], domain = DOM[p[3]], outcome = p[4])
}))
cam[, FDR_family_pooled := p.adjust(P_camera_estimated, "BH"), by = .(model, outcome)]  # 5 sets x 3 domains x 2 faces = 30 tests
wt(cam, "R3_camera_prespecified_family.tsv")
cat("\nPre-specified gene-set family (camera, estimated inter-gene correlation), base model\n"); print(cam[model == "base" & outcome == "group", .(domain, face, gene_set, direction, P = signif(P_camera_estimated, 2), FDR = signif(FDR_family_pooled, 2))][order(P)])

# full C2 canonical pathways, face-stratified base model: how many sets beat chance?
c2 <- rbindlist(lapply(grep("^base\\|.*\\|group$", names(res), value = TRUE), function(k) {
  p <- strsplit(k, "\\|")[[1]]; r <- res[[k]]; idx <- ids2indices(cp, rownames(r$v)); idx <- idx[lengths(idx) >= 10 & lengths(idx) <= 500]
  ce <- camera(r$v, idx, r$des, contrast = which(colnames(r$des) == r$coef), inter.gene.cor = NA)
  data.table(face = p[2], domain = DOM[p[3]], tested = nrow(ce), P05 = sum(ce$PValue < 0.05), expected = round(0.05 * nrow(ce)), FDR05 = sum(ce$FDR < 0.05), min_FDR = min(ce$FDR))
}))
wt(c2, "R3_camera_C2CP_summary.tsv"); cat("\nC2 canonical pathways (camera, estimated correlation), face-stratified\n"); print(c2)
saveRDS(list(meta = meta, part = part, keep = keep), file.path(OUT, "R3_objects.rds"))
cat("\nGA available:", HAS_GA, "\n")
