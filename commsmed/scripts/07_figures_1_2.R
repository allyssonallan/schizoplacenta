# Fig 1: Bayley-III composite scores by age at assessment (per child) and timing by group.
# Fig 2: gene-level P-value distributions of the six face-stratified DD-vs-TD models (primary analysis).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
ROOT <- getwd(); FIG <- file.path(ROOT, "commsmed", "figures"); TAB <- file.path(ROOT, "commsmed", "tables")
o <- readRDS(file.path(ROOT, "commsmed", "R3_objects.rds")); part <- o$part
v <- fread(file.path(ROOT, "0_TableCode.tsv"))[, .(participant = mascgenRN, age = ageRN, Cognitive = QuantCRN, Language = QuantLRN, Motor = QuantQRN)]
v <- melt(v, id.vars = c("participant", "age"), variable.name = "domain", value.name = "score")
g <- melt(part[, .(participant, Cognitive = cog_grp, Language = lang_grp, Motor = mot_grp)], id.vars = "participant", variable.name = "domain", value.name = "group")
v <- merge(v, g, by = c("participant", "domain")); v[, group := factor(group, c("TD", "DD"))]
pal <- c(TD = "#2c7bb6", DD = "#d7191c"); th <- theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
a <- ggplot(v, aes(age, score, group = participant, colour = group)) + geom_hline(yintercept = 90, linetype = 2, colour = "grey50") +
  geom_line(alpha = 0.6) + geom_point(size = 1.6) + facet_wrap(~ domain) + scale_colour_manual(values = pal, name = NULL) +
  labs(x = "Chronological age at assessment (months)", y = "Bayley-III composite score") + th
last <- v[, .(last = max(age)), by = .(participant, domain, group)]
b <- ggplot(last, aes(group, last, colour = group)) + geom_boxplot(outlier.shape = NA, width = 0.5) + geom_jitter(width = 0.12, height = 0, size = 1.6) +
  facet_wrap(~ domain) + scale_colour_manual(values = pal, guide = "none") + labs(x = NULL, y = "Age at last assessment (months)") + th
p1 <- a / b + plot_layout(heights = c(1.4, 1)) + plot_annotation(tag_levels = "a")
ggsave(file.path(FIG, "Fig1_Bayley_timing.png"), p1, width = 180, height = 150, units = "mm", dpi = 300)
ggsave(file.path(FIG, "Fig1_Bayley_timing.pdf"), p1, width = 180, height = 150, units = "mm")
rk <- fread(file.path(TAB, "R3_face_stratified_rankings.tsv.gz"))[model == "base"]
rk[, face := factor(ifelse(face == "fetal", "Fetal-facing", "Maternal-facing"), c("Fetal-facing", "Maternal-facing"))]
pi0 <- fread(file.path(TAB, "R3_DE_pi0.tsv")); print(pi0)
lab <- rk[, .(lab = sprintf("min FDR = %s", formatC(min(FDR), digits = 2, format = "fg", flag = "#")), n = .N), by = .(face, domain)]
p2 <- ggplot(rk, aes(P)) + geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey60", colour = "white", linewidth = 0.2) +
  geom_hline(data = lab, aes(yintercept = n / 20), linetype = 2, colour = "#d7191c") +
  geom_text(data = lab, aes(x = 0.5, y = Inf, label = lab), vjust = 1.5, size = 2.8) +
  facet_grid(face ~ domain) + labs(x = "Unadjusted P value (DD vs TD)", y = "Genes") + th
ggsave(file.path(FIG, "SuppFig1_gene_level_P_distributions.png"), p2, width = 180, height = 100, units = "mm", dpi = 300)
ggsave(file.path(FIG, "SuppFig1_gene_level_P_distributions.pdf"), p2, width = 180, height = 100, units = "mm")
