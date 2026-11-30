############################################################
# R2_01_classifier_and_GSE16134.R
#
# Part 1. Technical check of the MTRNR2L family against the mitochondrial fraction
# Part 2. Random forest with bidirectional dataset-held-out validation
#           Fold A: train gse164241, test gse152042
#           Fold B: train gse152042, test gse164241
#         In each fold, DEG ranking, candidate filtering, Gini ranking and
#         model fitting use the training dataset only. A sensitivity analysis
#         adds byrd20 controls to the training data only. The final 20-gene
#         panel is derived from gse164241 and gse152042 together and is not
#         evaluated on these folds. gse207502 is not used in this script.
# Part 3. Evaluation of a score derived from the final panel in GSE16134
#         (310 gingival sites from 120 patients). Rules fixed in advance:
#           1. Direction of each gene = sign of its single-cell log2FC in the
#              final paired-dataset DEG table.
#           2. Probes are averaged per gene (label-free).
#           3. Primary score = mean over panel genes of direction x
#              within-cohort z-score (standardization uses expression only).
#           4. Primary metric = AUC (healthy < diseased site) with a
#              patient-clustered bootstrap 95% CI; sensitivity and specificity
#              at score > 0.
#           5. Sensitivity analysis = Gini-weighted score.
#           6. Null = 1000 random gene sets matched by bulk mean-expression
#              decile, no gene repeated within a set, with the panel's
#              direction vector.
#         The cell-level random forest is not applied to bulk samples.
############################################################
source("R2_00_config.R")

obj <- load_seurat(HARMONIZED_RDS)
obj <- prepare_metadata(obj)
md <- obj@meta.data

# ==========================================================================
# Part 1. MTRNR2L family check
# ==========================================================================

mt_genes <- grep("^MT-", rownames(obj), value = TRUE)
counts <- Seurat::GetAssayData(obj, assay = "RNA", layer = "counts")
pct_mt <- if ("percent.mt" %in% colnames(md)) md$percent.mt else
  100 * Matrix::colSums(counts[mt_genes, , drop = FALSE]) / Matrix::colSums(counts)
mtr <- grep("^MTRNR2L", rownames(obj), value = TRUE)
mtr_check <- purrr::map_dfr(mtr, function(g) {
  x <- as.numeric(counts[g, ])
  tibble::tibble(gene = g, pct_cells_detected = 100 * mean(x > 0),
                 spearman_rho_with_percent_mt = suppressWarnings(cor(x, pct_mt, method = "spearman")))
})
mtr_by_ds <- tibble::tibble(rev_dataset = obj$rev_dataset, rev_group = as.character(obj$rev_group),
                            MTRNR2L12 = if ("MTRNR2L12" %in% rownames(obj)) as.numeric(counts["MTRNR2L12", ]) else NA_real_,
                            pct_mt = pct_mt) %>%
  dplyr::group_by(rev_dataset, rev_group) %>%
  dplyr::summarise(n = dplyr::n(), pct_detected_MTRNR2L12 = 100 * mean(MTRNR2L12 > 0),
                   mean_percent_mt = mean(pct_mt), .groups = "drop")
save_table(mtr_check, "QC_MTRNR2L_family_vs_percent_mt.csv")
save_table(mtr_by_ds, "QC_MTRNR2L12_by_dataset_group.csv")
print(mtr_check); print(mtr_by_ds)
counts <- NULL

# ==========================================================================
# Part 2. Random forest, dataset-held-out validation and final panel
# ==========================================================================

# ---------------------------------------------------------
# Load and restrict to eligible datasets
# ---------------------------------------------------------
keep <- obj$rev_dataset %in% c(PAIRED_DATASETS, CONTROL_ONLY_DS)
obj <- subset(obj, cells = colnames(obj)[keep])
if (any(obj$rev_dataset == EXCLUDED_DS)) stop("gse207502 cells are still present")
print(table(obj$rev_dataset, obj$rev_group))

# ---------------------------------------------------------
# Helpers
# ---------------------------------------------------------
run_deg_cached <- function(o, tag) {
  f <- file.path(CACHE_DIR_R2, paste0("DEG_", tag, ".rds"))
  if (file.exists(f)) { message("Using cached DEG: ", f); return(readRDS(f)) }
  message("FindMarkers PD vs Control: ", tag, " (", ncol(o), " cells) ...")
  Seurat::Idents(o) <- o$rev_group
  deg <- Seurat::FindMarkers(o, ident.1 = "PD", ident.2 = "Control",
                             test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0.25)
  saveRDS(deg, f)
  deg
}

make_model_df <- function(o, genes) {
  expr <- t(as.matrix(safe_get_expr(o, genes)))
  df <- as.data.frame(expr)
  colnames(df) <- make.names(colnames(df), unique = TRUE)
  df$PD_flag <- factor(as.character(o$rev_group), levels = c("Control", "PD"))
  df
}

fit_rf <- function(train_df, seed) {
  set.seed(seed)
  randomForest::randomForest(PD_flag ~ ., data = train_df, ntree = NTREE, importance = FALSE)
}

metrics_cell <- function(prob, truth) {
  pred <- factor(ifelse(prob >= 0.5, "PD", "Control"), levels = c("Control", "PD"))
  cm <- caret::confusionMatrix(pred, truth, positive = "PD")
  tibble::tibble(auc = auc_fixed(truth, prob),
                 sensitivity = unname(cm$byClass["Sensitivity"]),
                 specificity = unname(cm$byClass["Specificity"]),
                 accuracy = unname(cm$overall["Accuracy"]))
}

run_fold <- function(train_ds, test_ds, design, tag) {
  message("\n=== ", design, ": train ", paste(train_ds, collapse = "+"), " -> test ", test_ds, " ===")
  o_train <- subset(obj, cells = colnames(obj)[obj$rev_dataset %in% train_ds])
  o_test  <- subset(obj, cells = colnames(obj)[obj$rev_dataset == test_ds])
  deg <- run_deg_cached(o_train, tag)
  cand <- filter_candidate_genes(deg, N_CANDIDATE)
  train_df <- make_model_df(o_train, cand)
  test_df  <- make_model_df(o_test, cand)
  rf50 <- fit_rf(train_df, SEED)
  imp <- as.data.frame(randomForest::importance(rf50))
  imp$feature <- rownames(imp)
  imp$gene <- cand[match(imp$feature, make.names(cand, unique = TRUE))]
  imp <- imp %>% dplyr::arrange(dplyr::desc(MeanDecreaseGini)) %>% dplyr::mutate(rank = dplyr::row_number())

  res <- list(); preds <- list()
  for (n in TOPN_VALUES) {
    feats <- head(imp$feature, n)
    rf_n <- fit_rf(train_df[, c(feats, "PD_flag")], SEED + n)
    prob <- predict(rf_n, test_df[, c(feats, "PD_flag")], type = "prob")[, "PD"]
    m <- metrics_cell(prob, test_df$PD_flag)
    res[[as.character(n)]] <- m %>% dplyr::mutate(
      design = design, fold = tag, train_datasets = paste(train_ds, collapse = ";"), test_dataset = test_ds,
      topN = n, genes = paste(head(imp$gene, n), collapse = ";"),
      n_train_control = sum(train_df$PD_flag == "Control"), n_train_pd = sum(train_df$PD_flag == "PD"),
      n_test_control = sum(test_df$PD_flag == "Control"), n_test_pd = sum(test_df$PD_flag == "PD"))
    preds[[as.character(n)]] <- tibble::tibble(fold = tag, design = design, topN = n,
                                               truth = test_df$PD_flag, prob = prob)
  }
  list(results = dplyr::bind_rows(res), preds = dplyr::bind_rows(preds),
       importance = imp %>% dplyr::mutate(fold = tag, design = design,
                                          panel_role = "fold_panel"))
}

# ---------------------------------------------------------
# Main bidirectional held-out validation
# ---------------------------------------------------------
main_A <- run_fold("gse164241", "gse152042", "main_paired_holdout", "foldA_train164241_test152042")
main_B <- run_fold("gse152042", "gse164241", "main_paired_holdout", "foldB_train152042_test164241")

# ---------------------------------------------------------
# Sensitivity: byrd20 controls added to training only
# ---------------------------------------------------------
sens_A <- run_fold(c("gse164241", CONTROL_ONLY_DS), "gse152042", "sensitivity_train_plus_byrd20", "sensA_train164241byrd20_test152042")
sens_B <- run_fold(c("gse152042", CONTROL_ONLY_DS), "gse164241", "sensitivity_train_plus_byrd20", "sensB_train152042byrd20_test164241")

all_runs <- list(main_A, main_B, sens_A, sens_B)
fold_res <- dplyr::bind_rows(lapply(all_runs, `[[`, "results"))
fold_imp <- dplyr::bind_rows(lapply(all_runs, `[[`, "importance"))
fold_pred <- dplyr::bind_rows(lapply(all_runs, `[[`, "preds"))
save_table(fold_res, "RF_fold_results_all.csv")
save_table(fold_imp, "RF_fold_top50_importance_CV_only.csv")
saveRDS(fold_pred, file.path(CACHE_DIR_R2, "RF_fold_predictions.rds"))

summary_res <- fold_res %>%
  dplyr::group_by(design, topN) %>%
  dplyr::summarise(n_folds = dplyr::n(), mean_auc = mean(auc), min_auc = min(auc), max_auc = max(auc),
                   mean_sensitivity = mean(sensitivity), mean_specificity = mean(specificity), .groups = "drop")
save_table(summary_res, "RF_fold_summary_by_topN.csv")
print(summary_res)

# ---------------------------------------------------------
# Final locked panel from the two paired datasets
# ---------------------------------------------------------
o_pair <- subset(obj, cells = colnames(obj)[obj$rev_dataset %in% PAIRED_DATASETS])
deg_final <- run_deg_cached(o_pair, "FINAL_paired_datasets")
cand_final <- filter_candidate_genes(deg_final, N_CANDIDATE)
df_final <- make_model_df(o_pair, cand_final)
rf_final50 <- fit_rf(df_final, SEED)
imp_final <- as.data.frame(randomForest::importance(rf_final50))
imp_final$feature <- rownames(imp_final)
imp_final$gene <- cand_final[match(imp_final$feature, make.names(cand_final, unique = TRUE))]
imp_final <- imp_final %>% dplyr::arrange(dplyr::desc(MeanDecreaseGini)) %>% dplyr::mutate(rank = dplyr::row_number())
deg_final$gene <- rownames(deg_final)
imp_final <- imp_final %>%
  dplyr::left_join(deg_final %>% dplyr::select(gene, avg_log2FC, pct.1, pct.2, p_val_adj), by = "gene") %>%
  dplyr::mutate(sc_direction = sign(avg_log2FC))
final_panel <- imp_final %>% dplyr::slice_head(n = FINAL_PANEL_SIZE) %>%
  dplyr::mutate(panel_role = "final_panel")
save_table(imp_final, "RF_final_top50_importance.csv")
save_table(final_panel, "RF_FINAL_locked_panel_top20.csv")

# Final model on the locked panel
rf_final20 <- fit_rf(df_final[, c(final_panel$feature, "PD_flag")], SEED + FINAL_PANEL_SIZE)
saveRDS(rf_final20, file.path(CACHE_DIR_R2, "RF_final20_model.rds"))

# Overlap between the fold-specific top-20 panels and the final panel
fold_vs_final <- fold_imp %>%
  dplyr::filter(design == "main_paired_holdout", rank <= FINAL_PANEL_SIZE) %>%
  dplyr::group_by(fold) %>%
  dplyr::summarise(fold_top20 = paste(gene, collapse = ";"),
                   n_shared_with_final = sum(gene %in% final_panel$gene), .groups = "drop") %>%
  dplyr::mutate(final_panel = paste(final_panel$gene, collapse = ";"))
save_table(fold_vs_final, "RF_fold_top20_vs_final_panel.csv")
print(fold_vs_final %>% dplyr::select(fold, n_shared_with_final))

# ==========================================================================
# Part 3. GSE16134 evaluation of the panel-derived score
# ==========================================================================

panel_file <- file.path(OUT_DIR_R2, "RF_FINAL_locked_panel_top20.csv")
if (!file.exists(panel_file)) stop("Locked panel not found: ", panel_file)
panel <- readr::read_csv(panel_file, show_col_types = FALSE)
message("Locked panel: ", paste(panel$gene, collapse = ", "))

# ---------------------------------------------------------
# Read the series matrix
# ---------------------------------------------------------
series_file <- resolve_gse16134_file()
message("Series matrix: ", series_file)
con <- if (grepl("\\.gz$", series_file)) gzfile(series_file, "rt") else file(series_file, "rt")
lines <- readLines(con); close(con)
beg <- grep("^!series_matrix_table_begin", lines)
end <- grep("^!series_matrix_table_end", lines)
tab <- read.delim(text = paste(lines[(beg + 1):(end - 1)], collapse = "\n"),
                  header = TRUE, row.names = 1, check.names = FALSE)
colnames(tab) <- gsub('"', "", colnames(tab))
ex <- as.matrix(tab)
ex <- ex[rowSums(is.na(ex)) == 0, , drop = FALSE]
if (max(ex, na.rm = TRUE) > 50) ex <- log2(ex + 1)
message("Expression: ", nrow(ex), " probes x ", ncol(ex), " samples")

sample_field <- function(prefix_regex, value_regex = NULL) {
  hit <- grep(prefix_regex, lines, value = TRUE)
  if (!is.null(value_regex)) hit <- hit[grepl(value_regex, hit, ignore.case = TRUE)]
  lapply(hit, function(h) strsplit(gsub('"', "", h), "\t")[[1]][-1])
}

# ---------------------------------------------------------
# Validation of GSM order, site labels and patient IDs (any failure stops)
# ---------------------------------------------------------
checks <- list()

# 2a. GSM accession order must match the expression columns
gsm <- sample_field("^!Sample_geo_accession")
if (length(gsm) != 1) stop("!Sample_geo_accession line not found exactly once")
gsm <- gsm[[1]]
checks$n_samples <- c(observed = length(gsm), expected = GSE16134_EXPECTED$n_samples)
if (length(gsm) != GSE16134_EXPECTED$n_samples) stop("sample number ", length(gsm), " differs from expected ", GSE16134_EXPECTED$n_samples)
if (!identical(gsm, colnames(ex))) stop("GSM order in the header does not match the expression matrix columns")

# 2b. Site labels: exactly one characteristics line must classify every sample
lab_lines <- sample_field("^!Sample_characteristics", "diseas|healthy")
lab_ok <- Filter(function(f) all(grepl("diseas|healthy", f, ignore.case = TRUE)), lab_lines)
if (length(lab_ok) != 1) stop("expected exactly one characteristics line labeling every sample as diseased or healthy; found ", length(lab_ok))
lab_raw <- lab_ok[[1]]
grp <- factor(ifelse(grepl("diseas", lab_raw, ignore.case = TRUE), "PD",
                     ifelse(grepl("healthy", lab_raw, ignore.case = TRUE), "Control", NA)),
              levels = c("Control", "PD"))
if (any(is.na(grp))) stop("unclassified site labels")
checks$n_diseased <- c(observed = sum(grp == "PD"), expected = GSE16134_EXPECTED$n_diseased)
checks$n_healthy  <- c(observed = sum(grp == "Control"), expected = GSE16134_EXPECTED$n_healthy)
if (sum(grp == "PD") != GSE16134_EXPECTED$n_diseased || sum(grp == "Control") != GSE16134_EXPECTED$n_healthy)
  stop("site counts ", sum(grp == "PD"), " diseased / ", sum(grp == "Control"), " healthy differ from expected ",
       GSE16134_EXPECTED$n_diseased, " / ", GSE16134_EXPECTED$n_healthy)
message("Label line example: ", paste(head(unique(lab_raw), 2), collapse = " | "))

# 2c. Patient IDs
# GSE16134 stores the patient number in two independent header fields:
#   !Sample_title           "Sample 1 from patient 1, Affected site"
#   !Sample_source_name_ch1 "Patient 1 gingival tissue sample collected as Affected"
# Both must parse for every sample and agree exactly.
title  <- sample_field("^!Sample_title")
source <- sample_field("^!Sample_source_name_ch1")
if (length(title) != 1 || length(source) != 1) stop("!Sample_title or !Sample_source_name_ch1 not found exactly once")
title <- title[[1]]; source <- source[[1]]
pid_title  <- stringr::str_match(title, "(?i)from patient (\\d+)")[, 2]
pid_source <- stringr::str_match(source, "(?i)^Patient (\\d+) ")[, 2]
if (any(is.na(pid_title)) || any(is.na(pid_source))) stop("patient number could not be parsed for ",
                                                         sum(is.na(pid_title) | is.na(pid_source)), " samples")
if (!identical(pid_title, pid_source)) stop("patient number differs between title and source name for ",
                                            sum(pid_title != pid_source), " samples")
# The title also states the site status; it must agree with the phenotype line
site_title <- ifelse(grepl("Unaffected", title), "Control", ifelse(grepl("Affected", title), "PD", NA))
if (any(is.na(site_title)) || any(site_title != as.character(grp))) stop("site status in title disagrees with phenotype for ",
                                                                        sum(is.na(site_title) | site_title != as.character(grp)), " samples")
patient <- paste0("P", pid_title)
patient_source <- "series matrix !Sample_title and !Sample_source_name_ch1 (agree for all samples; title site status agrees with phenotype)"
if (any(is.na(patient) | patient == "")) stop("empty patient IDs")
checks$n_patients <- c(observed = length(unique(patient)), expected = GSE16134_EXPECTED$n_patients)
if (length(unique(patient)) != GSE16134_EXPECTED$n_patients)
  stop("", length(unique(patient)), " unique patient IDs, expected ", GSE16134_EXPECTED$n_patients)

per_patient <- tibble::tibble(patient = patient, grp = grp) %>%
  dplyr::group_by(patient) %>%
  dplyr::summarise(n_sites = dplyr::n(), n_diseased = sum(grp == "PD"), n_healthy = sum(grp == "Control"), .groups = "drop")
validation <- tibble::tibble(check = names(checks),
                             observed = unname(sapply(checks, `[`, "observed")),
                             expected = unname(sapply(checks, `[`, "expected"))) %>%
  dplyr::mutate(passed = observed == expected, note = NA_character_) %>%
  dplyr::bind_rows(tibble::tibble(check = c("gsm_order_matches_matrix", "patient_id_source"),
                                  passed = TRUE, note = c("identical", patient_source)))
save_table(validation, "GSE16134_validation_checks.csv")
save_table(per_patient, "GSE16134_sites_per_patient.csv")
print(validation)
message("Sites per patient: ", paste(names(table(per_patient$n_sites)), table(per_patient$n_sites), sep = " sites x ", collapse = "; "))

# ---------------------------------------------------------
# Probe -> gene, averaged (label-free)
# ---------------------------------------------------------
sym <- AnnotationDbi::mapIds(hgu133plus2.db::hgu133plus2.db, keys = rownames(ex),
                             column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
keep <- !is.na(sym) & sym != ""
probe_n <- table(sym[keep])
gex <- rowsum(ex[keep, , drop = FALSE], group = sym[keep])
gex <- as.matrix(gex / as.numeric(probe_n[rownames(gex)]))
gex <- gex[apply(gex, 1, sd) > 0, , drop = FALSE]
message("Gene-level matrix: ", nrow(gex), " genes")

genes_on_array <- intersect(panel$gene, rownames(gex))
missing_genes <- setdiff(panel$gene, rownames(gex))
message("Panel genes on array: ", length(genes_on_array), " of ", nrow(panel),
        if (length(missing_genes) > 0) paste0(" (missing: ", paste(missing_genes, collapse = ", "), ")") else "")

zmat <- t(scale(t(gex)))
dir_vec <- setNames(panel$sc_direction, panel$gene)[genes_on_array]
gini_w  <- setNames(panel$MeanDecreaseGini, panel$gene)[genes_on_array]
score_primary <- colMeans(zmat[genes_on_array, , drop = FALSE] * dir_vec)
score_gini    <- colSums(zmat[genes_on_array, , drop = FALSE] * dir_vec * (gini_w / sum(gini_w)))

# ---------------------------------------------------------
# Metrics (patient-clustered bootstrap)
# ---------------------------------------------------------
eval_score <- function(s, name) {
  ci <- cluster_boot_auc(grp, s, patient)
  pred <- factor(ifelse(s > SCORE_THRESHOLD, "PD", "Control"), levels = c("Control", "PD"))
  tibble::tibble(score = name, n_genes = length(genes_on_array),
                 genes_missing_on_array = paste(missing_genes, collapse = ";"),
                 n_sites_healthy = sum(grp == "Control"), n_sites_diseased = sum(grp == "PD"),
                 n_patients = length(unique(patient)),
                 auc = auc_fixed(grp, s), auc_ci_low = ci["ci_low"], auc_ci_high = ci["ci_high"],
                 n_boot_valid = ci["n_valid"], threshold = SCORE_THRESHOLD,
                 sensitivity_at_threshold = mean(pred[grp == "PD"] == "PD"),
                 specificity_at_threshold = mean(pred[grp == "Control"] == "Control"),
                 note = "site-level; within-cohort standardization")
}
res <- dplyr::bind_rows(eval_score(score_primary, "primary_unweighted_direction_score"),
                        eval_score(score_gini, "sensitivity_gini_weighted_score"))
save_table(res, "GSE16134_score_performance.csv")
print(res)

# ---------------------------------------------------------
# Expression-matched random gene sets, no repeats within a set
# ---------------------------------------------------------
excluded <- unique(c(BASE_EXCLUDE, MANUAL_EXTRA, DATASET_SPECIFIC_EXCLUDE))
bg <- rownames(gex)
bg <- bg[!bg %in% c(panel$gene, excluded) & !grepl(PREFIX_PATTERN, bg) & !grepl("^(SNHG|LINC)", bg)]
mean_expr <- rowMeans(gex)
bins <- cut(mean_expr, breaks = unique(quantile(mean_expr, probs = seq(0, 1, 0.1))), include.lowest = TRUE)
names(bins) <- names(mean_expr)
bg_by_bin <- split(bg, as.character(bins[bg]))
panel_bins <- as.character(bins[genes_on_array])
need <- table(panel_bins)
for (b in names(need)) if (length(bg_by_bin[[b]]) < need[[b]]) stop("background bin ", b, " has too few genes")
set.seed(SEED)
null_auc <- replicate(N_RANDOM_SETS, {
  rg <- character(length(genes_on_array))
  for (b in names(need)) rg[panel_bins == b] <- sample(bg_by_bin[[b]], need[[b]], replace = FALSE)
  auc_fixed(grp, colMeans(zmat[rg, , drop = FALSE] * dir_vec))
})
obs <- res$auc[1]
null_tab <- tibble::tibble(observed_auc = obs, null_mean = mean(null_auc), null_sd = sd(null_auc),
                           null_q95 = unname(quantile(null_auc, 0.95)),
                           empirical_p = (1 + sum(null_auc >= obs)) / (1 + N_RANDOM_SETS),
                           n_random_sets = N_RANDOM_SETS,
                           matching = "bulk mean-expression decile, no repeats within a set; panel direction vector")
save_table(null_tab, "GSE16134_random_geneset_null.csv")
saveRDS(null_auc, file.path(CACHE_DIR_R2, "GSE16134_null_auc.rds"))
print(null_tab)

# ---------------------------------------------------------
# Per-gene concordance (Supplementary Table S6), limma with patient as a blocking factor
# ---------------------------------------------------------
design <- model.matrix(~ grp)
dc <- limma::duplicateCorrelation(gex, design, block = patient)
fit <- limma::eBayes(limma::lmFit(gex, design, block = patient, correlation = dc$consensus.correlation))
tt <- limma::topTable(fit, coef = 2, number = Inf)
tt$gene <- rownames(tt)
conc <- panel %>%
  dplyr::select(gene, rank, MeanDecreaseGini, sc_log2FC = avg_log2FC) %>%
  dplyr::left_join(tt %>% dplyr::select(gene, bulk_log2FC = logFC, bulk_adj_p = adj.P.Val), by = "gene") %>%
  dplyr::mutate(on_array = !is.na(bulk_log2FC),
                significant_in_bulk = on_array & bulk_adj_p < 0.05,
                concordant = significant_in_bulk & sign(bulk_log2FC) == sign(sc_log2FC))
n_sig <- sum(conc$significant_in_bulk); n_conc <- sum(conc$concordant)
conc_summary <- tibble::tibble(n_panel = nrow(conc), n_on_array = sum(conc$on_array),
                               n_significant = n_sig, n_concordant = n_conc,
                               binomial_p = if (n_sig > 0) binom.test(n_conc, n_sig, 0.5)$p.value else NA_real_,
                               limma_patient_block_correlation = dc$consensus.correlation)
save_table(conc, "GSE16134_per_gene_concordance.csv")
save_table(conc_summary, "GSE16134_per_gene_concordance_summary.csv")
openxlsx::write.xlsx(list(Concordance = conc, Summary = conc_summary),
                     file.path(OUT_DIR_R2, "GSE16134_per_gene_concordance.xlsx"), overwrite = TRUE)
print(conc_summary)

# ---------------------------------------------------------
# Figures
# ---------------------------------------------------------
r <- pROC::roc(grp, score_primary, levels = c("Control", "PD"), direction = "<", quiet = TRUE)
roc_df <- tibble::tibble(fpr = 1 - r$specificities, tpr = r$sensitivities)
p_roc <- ggplot2::ggplot(roc_df, ggplot2::aes(fpr, tpr)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  ggplot2::geom_path(color = "black", linewidth = 0.8) +
  ggplot2::coord_equal() +
  ggplot2::annotate("text", x = 0.6, y = 0.12, color = "black", size = 3.4,
                    label = sprintf("AUC = %.3f (95%% CI %.3f-%.3f)", res$auc[1], res$auc_ci_low[1], res$auc_ci_high[1])) +
  ggplot2::labs(x = "1 - Specificity", y = "Sensitivity",
                title = "GSE16134: diseased vs clinically healthy sites") + BASE_THEME
save_fig(p_roc, "FigS8A_GSE16134_ROC", 5, 5)

p_box <- tibble::tibble(group = ifelse(grp == "PD", "Diseased site", "Healthy site"), score = score_primary) %>%
  dplyr::mutate(group = factor(group, levels = c("Healthy site", "Diseased site"))) %>%
  ggplot2::ggplot(ggplot2::aes(group, score, fill = group)) +
  ggplot2::geom_boxplot(outlier.shape = NA, color = "black", width = 0.6) +
  ggplot2::geom_jitter(width = 0.15, size = 0.6, color = "black", alpha = 0.5) +
  ggplot2::geom_hline(yintercept = SCORE_THRESHOLD, linetype = "dashed", color = "black") +
  ggplot2::scale_fill_manual(values = c("Healthy site" = CTRL_COL, "Diseased site" = PD_COL)) +
  ggplot2::labs(x = NULL, y = "Signature score") + BASE_THEME + ggplot2::theme(legend.position = "none")
save_fig(p_box, "FigS8B_GSE16134_score_box", 4, 5)

p_null <- ggplot2::ggplot(tibble::tibble(auc = null_auc), ggplot2::aes(auc)) +
  ggplot2::geom_histogram(bins = 40, fill = "grey75", color = "black", linewidth = 0.2) +
  ggplot2::geom_vline(xintercept = obs, color = PD_COL, linewidth = 1) +
  ggplot2::labs(x = "AUC of expression-matched random gene sets", y = "Count") + BASE_THEME
save_fig(p_null, "FigS8C_GSE16134_random_null", 5, 4)

