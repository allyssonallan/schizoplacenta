# Table 1 split by DD/TD for each Bayley-III domain, from the data on disk (sex, maternal age, assessments,
# composite scores, RIN). Clinical rows (gestational age, PE, GDM, ethnicity, ...) need the per-child clinical file.
suppressPackageStartupMessages(library(data.table))
ROOT <- getwd(); o <- readRDS(file.path(ROOT, "commsmed", "R3_objects.rds")); p <- copy(o$part)
p[, rin_f := RINrn]; p[, rin_m := RINm]
ms <- function(x, d = 1) sprintf(paste0("%.", d, "f ± %.", d, "f"), mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
col <- function(s) c(n = nrow(s), male = sprintf("%d (%.0f%%)", sum(s$sex == "M"), 100 * mean(s$sex == "M")),
  maternal_age = ms(s$ageM), visits = ms(s$n_visits), age_first = ms(s$min_age), age_last = ms(s$max_age),
  cog = ms(s$cog), lang = ms(s$lang), mot = ms(s$mot), rin_f = ms(s$rin_f), rin_m = ms(s$rin_m))
cols <- list(All = col(p))
for (d in c("cog", "lang", "mot")) for (g in c("DD", "TD")) cols[[paste(d, g)]] <- col(p[get(paste0(d, "_grp")) == g])
tab <- data.table(row = names(cols$All), do.call(cbind, cols))
pw <- function(v, d) signif(wilcox.test(p[[v]] ~ p[[paste0(d, "_grp")]], exact = FALSE)$p.value, 2)
pv <- rbindlist(lapply(c("cog", "lang", "mot"), function(d) data.table(domain = d, var = c("ageM", "min_age", "max_age", "rin_f", "rin_m", "n_visits"),
  P = sapply(c("ageM", "min_age", "max_age", "rin_f", "rin_m", "n_visits"), pw, d = d),
  sex_fisherP = signif(fisher.test(table(p$sex, p[[paste0(d, "_grp")]]))$p.value, 2))))
fwrite(tab, file.path(ROOT, "commsmed", "tables", "R3_table1_by_group.tsv"), sep = "\t")
fwrite(pv, file.path(ROOT, "commsmed", "tables", "R3_table1_by_group_P.tsv"), sep = "\t")
print(tab); print(pv)
