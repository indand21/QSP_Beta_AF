# R2 patient-level differential expression (reviewer comment 4, BJP).
#
# For each dataset:
#   log2 series-matrix values -> quantile normalisation over all arrays (limma)
#   -> probe-to-gene collapse BEFORE testing: one probe per gene, the probe with the highest
#      mean normalised expression across ALL arrays (blind to group); probes annotated to
#      more than one gene ("///") and control probes are not used
#   -> PRIMARY: patient-level aggregation (mean of each patient's arrays) then
#      limma lmFit/eBayes with group (AF or POAF vs SR) as the effect; BH across all genes
#   -> SENSITIVITY (datasets with repeated arrays): all arrays, design ~ group + region,
#      limma duplicateCorrelation with block = patient; BH across all genes
# GSE62871 (Agilent): primary input = per-GSM feature-extraction files (absolute intensities;
#   normexp background correction, quantile normalisation, replicate probes averaged), because
#   the submitter's matrix is median-centred per probe so mean expression cannot be used for the
#   collapse; the submitter's matrix (used in R1) is analysed as a secondary check.
#
# Run from any directory:  Rscript 02_de_limma.R      (needs 01_audit.py outputs)

suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = FALSE)
HERE <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
RAW <- normalizePath(file.path(HERE, "raw"))
setwd(HERE)

TARGETS <- c("NLRP3","CASP1","PYCARD","IL1B","IL18","AIM2","NFKB1","RELA","NFKBIA","TLR2","TLR4",
             "MYD88","TNF","IL6","CXCL8","CCL2","VCAM1","ICAM1","MPO","S100A8","S100A9","FCGR3B")
smap <- read.csv("sample_patient_map.csv", stringsAsFactors = FALSE)

read_series_matrix <- function(gse) {
  con <- gzfile(file.path(RAW, paste0(gse, "_series_matrix.txt.gz")), "rt")
  L <- readLines(con, warn = FALSE); close(con)
  b <- grep("^!series_matrix_table_begin", L); e <- grep("^!series_matrix_table_end", L)
  x <- read.delim(text = L[(b + 1):(e - 1)], row.names = 1, check.names = FALSE, quote = "\"")
  as.matrix(x)
}
read_gpl <- function(file, idcol, symcol) {
  L <- readLines(file.path(RAW, file), warn = FALSE)
  h <- grep(paste0("^", idcol, "\t"), L)[1]; e <- grep("^!platform_table_end", L)
  x <- read.delim(text = L[h:(e - 1)], quote = "", comment.char = "", check.names = FALSE,
                  colClasses = "character")
  x
}

# probe -> gene symbol (single-gene probes only)
gpl570 <- read_gpl("GPL570_table.txt", "ID", "Gene Symbol")
ann570 <- setNames(trimws(gpl570[["Gene Symbol"]]), gpl570$ID)
ann570 <- ann570[ann570 != "" & !grepl("///", ann570) & !grepl("^AFFX", names(ann570))]
gpl17077 <- read_gpl("GPL17077_table.txt", "ID", "GENE_SYMBOL")
gpl17077 <- gpl17077[gpl17077$CONTROL_TYPE == "FALSE", ]
ann17077 <- setNames(trimws(gpl17077$GENE_SYMBOL), gpl17077$ID)
ann17077[ann17077 == "IL8"] <- "CXCL8"          # GPL17077 uses the pre-2014 alias
ann17077 <- ann17077[ann17077 != "" & !grepl("///|,", ann17077)]

collapse_by_mean <- function(E, ann) {
  # E: normalised log2 probes x arrays. Keep one probe per gene: highest mean over ALL arrays.
  p <- intersect(rownames(E), names(ann))
  m <- rowMeans(E[p, , drop = FALSE])
  df <- data.frame(probe = p, gene = ann[p], mean = m, stringsAsFactors = FALSE)
  df <- df[order(df$gene, -df$mean), ]
  nprob <- table(df$gene)
  keep <- df[!duplicated(df$gene), ]
  G <- E[keep$probe, , drop = FALSE]; rownames(G) <- keep$gene
  list(G = G, map = data.frame(gene = keep$gene, probe = keep$probe, mean_expr_all_arrays = keep$mean,
                               n_probes_for_gene = as.integer(nprob[keep$gene]), stringsAsFactors = FALSE))
}

fit_patient <- function(G, info, case) {
  # aggregate arrays to patients (mean of normalised log2 values), then limma
  P <- avearrays(G, ID = info$patient_id)
  pinfo <- info[!duplicated(info$patient_id), ]; pinfo <- pinfo[match(colnames(P), pinfo$patient_id), ]
  grp <- factor(pinfo$group, levels = c("SR", case))
  design <- model.matrix(~ grp)
  fit <- eBayes(lmFit(P, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none", adjust.method = "BH")
  data.frame(gene = rownames(tt), logFC = tt$logFC, t = tt$t, P = tt$P.Value, FDR = tt$adj.P.Val,
             AveExpr = tt$AveExpr, n_case = sum(grp == case), n_SR = sum(grp == "SR"),
             stringsAsFactors = FALSE)
}

fit_dupcor <- function(G, info, case) {
  grp <- factor(info$group, levels = c("SR", case)); reg <- factor(info$region)
  design <- model.matrix(~ grp + reg)
  dc <- duplicateCorrelation(G, design, block = info$patient_id)
  fit <- eBayes(lmFit(G, design, block = info$patient_id, correlation = dc$consensus.correlation))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none", adjust.method = "BH")
  list(res = data.frame(gene = rownames(tt), logFC = tt$logFC, t = tt$t, P = tt$P.Value, FDR = tt$adj.P.Val,
                        stringsAsFactors = FALSE),
       rho = dc$consensus.correlation)
}

summary_rows <- list(); target_rows <- list()
add_targets <- function(ds, analysis, res, map, extra = list()) {
  r <- res[match(TARGETS, res$gene), ]
  out <- data.frame(dataset = ds, analysis = analysis, gene = TARGETS,
                    probe = map$probe[match(TARGETS, map$gene)],
                    n_probes_for_gene = map$n_probes_for_gene[match(TARGETS, map$gene)],
                    log2FC = r$logFC, t = r$t, P = r$P, FDR_genomewide = r$FDR,
                    stringsAsFactors = FALSE)
  for (k in names(extra)) out[[k]] <- extra[[k]]
  target_rows[[length(target_rows) + 1]] <<- out
}

# ----------------------------------------------------------------- GPL570 datasets
for (ds in c("GSE41177", "GSE79768", "GSE115574")) {
  X <- read_series_matrix(ds)
  info <- smap[smap$dataset == ds, ]; info <- info[match(colnames(X), info$gsm), ]
  stopifnot(all(info$gsm == colnames(X)))
  if (max(X, na.rm = TRUE) > 50) X <- log2(X + 1)          # all three are already log2 (max < 16)
  E <- normalizeBetweenArrays(X, method = "quantile")
  cg <- collapse_by_mean(E, ann570); G <- cg$G
  prim <- fit_patient(G, info, "AF")
  dcr <- fit_dupcor(G, info, "AF")
  out <- merge(cg$map, prim, by = "gene")
  names(out)[names(out) %in% c("logFC", "t", "P", "FDR")] <- paste0(c("logFC", "t", "P", "FDR"), "_patient")
  d2 <- dcr$res; names(d2)[-1] <- paste0(names(d2)[-1], "_dupcor")
  out <- merge(out, d2, by = "gene")
  out$dupcor_consensus_rho <- dcr$rho
  extra_note <- ""
  if (ds == "GSE41177") {
    # sensitivity variant: drop patients who also appear in GSE79768 (independence across series)
    dup_pids <- unique(info$patient_id[info$also_in_other_series != ""])
    keep <- !(info$patient_id %in% dup_pids)
    pd <- fit_patient(G[, keep], info[keep, ], "AF")
    names(pd)[2:5] <- paste0(c("logFC", "t", "P", "FDR"), "_patient_noOverlap")
    out <- merge(out, pd[, c(1:5, 7, 8)], by = "gene", suffixes = c("", "_noOverlap"))
    add_targets(ds, "patient_level_excluding_patients_shared_with_GSE79768",
                setNames(pd[, 1:5], c("gene", "logFC", "t", "P", "FDR")), cg$map,
                list(n_case = pd$n_case[1], n_SR = pd$n_SR[1], n_arrays = sum(keep)))
    extra_note <- paste("excluded shared patients:", paste(dup_pids, collapse = ","))
  }
  # sensitivity variant: drop labelled pairs whose arrays are genotype-discordant (01_audit.py)
  disc_pids <- unique(info$patient_id[grepl("^DISCORDANT", info$identity_status)])
  if (length(disc_pids) > 0) {
    keep <- !(info$patient_id %in% disc_pids)
    pdd <- fit_patient(G[, keep], info[keep, ], "AF")
    add_targets(ds, "patient_level_excluding_genotype_discordant_pairs",
                setNames(pdd[, 1:5], c("gene", "logFC", "t", "P", "FDR")), cg$map,
                list(n_case = pdd$n_case[1], n_SR = pdd$n_SR[1], n_arrays = sum(keep)))
    extra_note <- trimws(paste0(extra_note, ifelse(extra_note == "", "", "; "),
                                "genotype-discordant pair(s) excluded in a sensitivity fit: ",
                               paste(disc_pids, collapse = ",")))
  }
  out <- out[order(out$P_patient), ]
  write.csv(out, sprintf("de_%s_genes.csv", ds), row.names = FALSE)
  add_targets(ds, "patient_level_primary", prim, cg$map,
              list(n_case = prim$n_case[1], n_SR = prim$n_SR[1], n_arrays = ncol(G)))
  add_targets(ds, "array_level_duplicateCorrelation", dcr$res, cg$map,
              list(n_case = prim$n_case[1], n_SR = prim$n_SR[1], n_arrays = ncol(G)))
  summary_rows[[ds]] <- data.frame(dataset = ds, n_genes_tested = nrow(G), n_arrays = ncol(G),
      n_patients = length(unique(info$patient_id)), n_case = prim$n_case[1], n_SR = prim$n_SR[1],
      dupcor_consensus_rho = round(dcr$rho, 3),
      n_FDR05_patient = sum(prim$FDR < 0.05), n_FDR05_dupcor = sum(dcr$res$FDR < 0.05), note = extra_note)
  cat(sprintf("%s: %d genes; %d arrays; %d patients (AF %d, SR %d); dupCor rho = %.3f; FDR<0.05 genes: patient %d, dupcor %d\n",
              ds, nrow(G), ncol(G), length(unique(info$patient_id)), prim$n_case[1], prim$n_SR[1], dcr$rho,
              sum(prim$FDR < 0.05), sum(dcr$res$FDR < 0.05)))
}

# ----------------------------------------------------------------- GSE62871 (Agilent GPL17077)
info <- smap[smap$dataset == "GSE62871", ]
fe_dir <- file.path(RAW, "GSE62871_RAW")
files <- file.path(fe_dir, info$supplementary_file)
if (!all(file.exists(files)))
  stop("GSE62871 feature-extraction files missing in raw/GSE62871_RAW: run 01_audit.py first (it downloads and verifies them)")
RG <- read.maimages(files, source = "agilent", green.only = TRUE, other.columns = "gIsWellAboveBG",
                    verbose = FALSE)
colnames(RG$E) <- info$gsm
RGb <- backgroundCorrect(RG, method = "normexp", offset = 16, verbose = FALSE)
RGn <- normalizeBetweenArrays(RGb, method = "quantile")          # log2 + quantile
ctrl <- RGn$genes$ControlType != 0
RGn <- RGn[!ctrl, ]
Eave <- avereps(RGn$E, ID = RGn$genes$ProbeName)                 # replicate spots of a probe
cg <- collapse_by_mean(Eave, ann17077); G <- cg$G
prim <- fit_patient(G, info, "POAF")
out <- merge(cg$map, prim, by = "gene")
names(out)[names(out) %in% c("logFC", "t", "P", "FDR")] <- paste0(c("logFC", "t", "P", "FDR"), "_patient")

# secondary: submitter-normalised matrix (as in R1), quantile-normalised, one row per gene chosen by
# the highest mean raw-derived log2 intensity of the row's constituent probes (blind to group)
N <- read.delim(gzfile(file.path(RAW, "GSE62871_Normalized_data.txt.gz")), row.names = 1, check.names = FALSE)
col2gsm <- setNames(info$gsm, sub("^Heart_human_right atrial tissue_(SR|POAF)_sample-(\\d+)$",
                                  "Heart_human_right atrial tissue_\\1-\\2", info$title))
colnames(N) <- col2gsm[colnames(N)]; N <- as.matrix(N[, info$gsm])
Nq <- normalizeBetweenArrays(N, method = "quantile")
probe_mean <- rowMeans(Eave)
rid_probes <- strsplit(sub("\\|.*$", "", rownames(Nq)), ",")
rid_gene <- vapply(rid_probes, function(p) { s <- unique(ann17077[p]); s <- s[!is.na(s)]
                                            if (length(s) == 1) s else NA_character_ }, "")
rid_mean <- vapply(rid_probes, function(p) { v <- probe_mean[p]; v <- v[!is.na(v)]
                                            if (length(v)) mean(v) else NA_real_ }, 0)
ok <- !is.na(rid_gene) & !is.na(rid_mean)
df <- data.frame(rid = rownames(Nq)[ok], gene = rid_gene[ok], m = rid_mean[ok], stringsAsFactors = FALSE)
df <- df[order(df$gene, -df$m), ]; df <- df[!duplicated(df$gene), ]
Gs <- Nq[df$rid, ]; rownames(Gs) <- df$gene
sec <- fit_patient(Gs, info, "POAF")
s2 <- sec[, 1:5]; names(s2)[-1] <- paste0(names(s2)[-1], "_submitterMatrix")
out <- merge(out, s2, by = "gene", all.x = TRUE)
out <- out[order(out$P_patient), ]
write.csv(out, "de_GSE62871_genes.csv", row.names = FALSE)
add_targets("GSE62871", "patient_level_primary", prim, cg$map,
            list(n_case = prim$n_case[1], n_SR = prim$n_SR[1], n_arrays = ncol(G)))
add_targets("GSE62871", "secondary_submitter_matrix", sec,
            data.frame(gene = df$gene, probe = df$rid, n_probes_for_gene = NA),
            list(n_case = sec$n_case[1], n_SR = sec$n_SR[1], n_arrays = ncol(Gs)))
summary_rows[["GSE62871"]] <- data.frame(dataset = "GSE62871", n_genes_tested = nrow(G), n_arrays = ncol(G),
    n_patients = nrow(info), n_case = prim$n_case[1], n_SR = prim$n_SR[1], dupcor_consensus_rho = NA,
    n_FDR05_patient = sum(prim$FDR < 0.05), n_FDR05_dupcor = NA,
    note = sprintf("secondary (submitter matrix): %d genes, FDR<0.05: %d", nrow(Gs), sum(sec$FDR < 0.05)))
cat(sprintf("GSE62871: %d genes; POAF %d, SR %d; FDR<0.05 genes: %d (secondary submitter matrix: %d of %d)\n",
            nrow(G), prim$n_case[1], prim$n_SR[1], sum(prim$FDR < 0.05), sum(sec$FDR < 0.05), nrow(Gs)))

TT <- do.call(rbind, lapply(target_rows, function(x) { for (k in c("n_case","n_SR","n_arrays")) if (is.null(x[[k]])) x[[k]] <- NA; x }))
write.csv(TT, "targets_per_dataset.csv", row.names = FALSE)
write.csv(do.call(rbind, summary_rows), "de_summary.csv", row.names = FALSE)
cat("done\n")
