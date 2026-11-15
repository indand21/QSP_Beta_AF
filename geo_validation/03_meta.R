# R2 meta-analysis of the chronic-AF datasets for the 22 pre-specified target genes.
#
# Inputs : targets_per_dataset.csv (02_de_limma.R), dataset_audit.csv (01_audit.py),
#          first_revision/af_inflammation_DE.csv (R1 results, for comparison only)
# Output : meta_target_genes.csv (long format; column 'analysis' = PRIMARY or SENS_*)
#
# Signed Stouffer:  z_i = sign(log2FC_i) * qnorm(1 - p_i/2);  w_i = sqrt(independent patients_i)
#                   Z = sum(w_i z_i) / sqrt(sum(w_i^2));  two-sided p; BH over the 22 target genes
#                   (the correction family), separately within each analysis. Unweighted Stouffer also given.
# Consistency    :  metafor random-effects (REML) on log2FC with SE_i = log2FC_i / t_i (limma moderated t):
#                   pooled log2FC, 95% CI, Cochran's Q p, I^2, tau^2; fixed-effect estimate for reference;
#                   sign concordance = number of datasets sharing the sign of the pooled estimate.
# Eligibility    :  only datasets with >= 5 independent patients in every group (dataset_audit.csv,
#                   meets_BJP_n5 == "yes") enter the PRIMARY analysis.

suppressPackageStartupMessages(library(metafor))
args <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
setwd(HERE)

TARGETS <- c("NLRP3","CASP1","PYCARD","IL1B","IL18","AIM2","NFKB1","RELA","NFKBIA","TLR2","TLR4",
             "MYD88","TNF","IL6","CXCL8","CCL2","VCAM1","ICAM1","MPO","S100A8","S100A9","FCGR3B")
TT  <- read.csv("targets_per_dataset.csv", stringsAsFactors = FALSE)
aud <- read.csv("dataset_audit.csv", stringsAsFactors = FALSE)
chronic <- c("GSE41177", "GSE79768", "GSE115574")
eligible <- aud$dataset[aud$dataset %in% chronic & aud$meets_BJP_n5 == "yes"]
ineligible <- setdiff(chronic, eligible)
cat("Eligible chronic datasets (>=5 patients per group):", paste(eligible, collapse = ", "), "\n")
cat("Ineligible (descriptive only):", paste(ineligible, collapse = ", "), "\n")
if (length(eligible) < 2) stop("Fewer than two eligible chronic datasets: no inferential meta-analysis possible.")

P <- "patient_level_primary"
analyses <- list(
  PRIMARY = list(desc = paste0("Patient-level limma; eligible datasets only (", paste(eligible, collapse = " + "), ")"),
                 sets = lapply(eligible, function(d) c(d, P))),
  SENS_A_plus_GSE41177_without_shared_patients = list(
    desc = "Adds GSE41177 (below n=5 SR) after removing its patients who also appear in GSE79768",
    sets = c(lapply(eligible, function(d) c(d, P)),
             list(c("GSE41177", "patient_level_excluding_patients_shared_with_GSE79768")))),
  SENS_B_plus_GSE41177_all_patients = list(
    desc = "Adds all GSE41177 patients (below n=5 SR; 4 patients double-counted with GSE79768)",
    sets = c(lapply(eligible, function(d) c(d, P)), list(c("GSE41177", P)))),
  SENS_C_array_level_duplicateCorrelation = list(
    desc = "Eligible datasets; all arrays, region fixed effect, duplicateCorrelation (block = patient)",
    sets = lapply(eligible, function(d) c(d, "array_level_duplicateCorrelation"))),
  SENS_D_excluding_genotype_discordant_pairs = list(
    desc = "Eligible datasets, patient-level; labelled pairs with genotype-discordant arrays removed",
    sets = lapply(eligible, function(d) {
      alt <- "patient_level_excluding_genotype_discordant_pairs"
      if (any(TT$dataset == d & TT$analysis == alt)) c(d, alt) else c(d, P) }))
)

r1 <- read.csv(file.path("first_revision", "af_inflammation_DE.csv"), stringsAsFactors = FALSE)
r1$R1_meta_p_BH22 <- p.adjust(as.numeric(r1$meta_p), "BH")

rows <- list()
for (an in names(analyses)) {
  A <- analyses[[an]]
  res <- lapply(TARGETS, function(g) {
    d <- do.call(rbind, lapply(A$sets, function(s) TT[TT$dataset == s[1] & TT$analysis == s[2] & TT$gene == g, ]))
    d <- d[!is.na(d$log2FC), ]
    n <- d$n_case + d$n_SR
    z <- sign(d$log2FC) * qnorm(d$P / 2, lower.tail = FALSE)
    w <- sqrt(n)
    Zw <- sum(w * z) / sqrt(sum(w^2)); Zu <- sum(z) / sqrt(length(z))
    se <- d$log2FC / d$t
    re <- tryCatch(rma(yi = d$log2FC, sei = se, method = "REML", control = list(stepadj = 0.5, maxiter = 1000)),
                   error = function(e) NULL)
    fe <- rma(yi = d$log2FC, sei = se, method = "FE")
    est <- if (!is.null(re)) as.numeric(re$b) else NA
    out <- data.frame(analysis = an, gene = g, k = nrow(d), datasets = paste(d$dataset, collapse = "+"),
                      patients = paste(n, collapse = "+"),
                      stouffer_Z_weighted = Zw, p_weighted = 2 * pnorm(-abs(Zw)),
                      stouffer_Z_unweighted = Zu, p_unweighted = 2 * pnorm(-abs(Zu)),
                      RE_log2FC = est,
                      RE_CI_low = if (!is.null(re)) re$ci.lb else NA, RE_CI_high = if (!is.null(re)) re$ci.ub else NA,
                      RE_p = if (!is.null(re)) re$pval else NA,
                      Q = fe$QE, Q_p = fe$QEp,
                      I2 = if (!is.null(re)) re$I2 else NA, tau2 = if (!is.null(re)) re$tau2 else NA,
                      FE_log2FC = as.numeric(fe$b), FE_CI_low = fe$ci.lb, FE_CI_high = fe$ci.ub,
                      sign_concordance = sprintf("%d/%d", sum(sign(d$log2FC) == sign(ifelse(is.na(est), Zw, est))), nrow(d)),
                      stringsAsFactors = FALSE)
    for (i in seq_len(nrow(d))) {
      pre <- d$dataset[i]
      out[[paste0(pre, "_log2FC")]] <- d$log2FC[i]; out[[paste0(pre, "_t")]] <- d$t[i]
      out[[paste0(pre, "_p")]] <- d$P[i]; out[[paste0(pre, "_FDR_genomewide")]] <- d$FDR_genomewide[i]
      out[[paste0(pre, "_n_patients")]] <- n[i]
    }
    out
  })
  all_cols <- unique(unlist(lapply(res, names)))
  res <- do.call(rbind, lapply(res, function(x) { x[setdiff(all_cols, names(x))] <- NA; x[all_cols] }))
  res$BH_weighted_22 <- p.adjust(res$p_weighted, "BH")
  res$BH_unweighted_22 <- p.adjust(res$p_unweighted, "BH")
  res$analysis_description <- A$desc
  m <- match(res$gene, r1$gene)
  res$R1_meta_Z_array_level <- r1$meta_Z[m]; res$R1_meta_p_unadjusted <- as.numeric(r1$meta_p[m])
  res$R1_meta_p_BH22_recomputed <- r1$R1_meta_p_BH22[m]
  rows[[an]] <- res
}
all_cols <- unique(unlist(lapply(rows, names)))
M <- do.call(rbind, lapply(rows, function(x) { x[setdiff(all_cols, names(x))] <- NA; x[all_cols] }))
front <- c("analysis", "gene", "k", "datasets", "patients", "stouffer_Z_weighted", "p_weighted", "BH_weighted_22",
           "stouffer_Z_unweighted", "p_unweighted", "BH_unweighted_22", "RE_log2FC", "RE_CI_low", "RE_CI_high", "RE_p",
           "Q", "Q_p", "I2", "tau2", "FE_log2FC", "FE_CI_low", "FE_CI_high", "sign_concordance")
M <- M[, c(front, setdiff(names(M), front))]
write.csv(M, "meta_target_genes.csv", row.names = FALSE)

for (an in names(rows)) {
  x <- rows[[an]]
  cat(sprintf("\n%s: genes with BH(weighted) < 0.05: %s\n", an,
              paste(x$gene[x$BH_weighted_22 < 0.05], collapse = ", ")))
}
P1 <- rows$PRIMARY
print(data.frame(gene = P1$gene, Z = round(P1$stouffer_Z_weighted, 2), p = signif(P1$p_weighted, 2),
                 BH = signif(P1$BH_weighted_22, 2), BHu = signif(P1$BH_unweighted_22, 2),
                 RE = round(P1$RE_log2FC, 3), lo = round(P1$RE_CI_low, 3), hi = round(P1$RE_CI_high, 3),
                 I2 = round(P1$I2, 1), Qp = signif(P1$Q_p, 2), sign = P1$sign_concordance), row.names = FALSE)
