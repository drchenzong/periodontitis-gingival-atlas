# rm(list = ls()); gc()
############################################
# Integrated-6: Donor-Level Analysis
# (A) Per-dataset cell-type proportion statistics + Wilcoxon test
# (B) Dataset held-out sensitivity analysis
# (C) Paired held-out cross-validation for Random Forest classifier
# (D) External validation using bulk RNA-seq (GEO: GSE16134)
############################################

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)
library(randomForest)
library(pROC)
library(harmony)
library(rstatix)
library(tibble)

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

# ============================================================
# PART A: Per-dataset cell-type proportion analysis
# ============================================================

seurat_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")

seurat_obj@meta.data <- seurat_obj@meta.data %>%
  mutate(
    dataset_id = paste0(orig.ident, "_", group),
    group      = factor(group, levels = c("Control", "PD"))
  )

dataset_summary <- seurat_obj@meta.data %>%
  group_by(group, dataset_id) %>%
  summarise(n_cells = n(), .groups = "drop")
print(dataset_summary)

annot_col <- "celltype"

prop_df <- seurat_obj@meta.data %>%
  group_by(dataset_id, group, .data[[annot_col]]) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(dataset_id) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

cell_types <- unique(prop_df[[annot_col]])

wilcox_results <- map_dfr(cell_types, function(ct) {
  sub <- prop_df %>% filter(.data[[annot_col]] == ct)
  ctrl_vals <- sub$proportion[sub$group == "Control"]
  pd_vals   <- sub$proportion[sub$group == "PD"]
  if (length(ctrl_vals) < 2 | length(pd_vals) < 2) {
    return(data.frame(cell_type = ct, p_value = NA, effect_size_r = NA,
                      mean_ctrl = mean(ctrl_vals), mean_pd = mean(pd_vals),
                      direction = ifelse(mean(pd_vals) > mean(ctrl_vals), "Up_in_PD", "Down_in_PD")))
  }
  wt <- wilcox.test(ctrl_vals, pd_vals, exact = FALSE)
  n_total <- length(ctrl_vals) + length(pd_vals)
  z_score <- qnorm(wt$p.value / 2) * sign(mean(pd_vals) - mean(ctrl_vals))
  r <- abs(z_score) / sqrt(n_total)
  data.frame(
    cell_type     = ct,
    p_value       = wt$p.value,
    effect_size_r = round(r, 3),
    mean_ctrl     = round(mean(ctrl_vals), 4),
    mean_pd       = round(mean(pd_vals), 4),
    direction     = ifelse(mean(pd_vals) > mean(ctrl_vals), "Up_in_PD", "Down_in_PD")
  )
})
wilcox_results$p_adj <- p.adjust(wilcox_results$p_value, method = "BH")
wilcox_results <- wilcox_results %>% arrange(p_adj)
print(wilcox_results)
write.csv(wilcox_results, "S_Tab_Wilcoxon_DonorLevel.csv", row.names = FALSE)
message("Part A complete. Wilcoxon results saved.")

top_ct <- wilcox_results %>%
  filter(!is.na(effect_size_r)) %>%
  arrange(desc(effect_size_r)) %>%
  slice_head(n = 8) %>%
  pull(cell_type)

prop_plot_df <- prop_df %>% filter(.data[[annot_col]] %in% top_ct)

p_prop <- ggplot(prop_plot_df, aes(x = group, y = proportion, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, color = "black") +
  geom_jitter(width = 0.15, size = 2, color = "black", alpha = 0.8) +
  facet_wrap(as.formula(paste0("~ `", annot_col, "`")), scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c(Control = "dodgerblue", PD = "firebrick")) +
  labs(title = "Cell-type proportions per dataset (Control vs PD)", x = NULL, y = "Proportion") +
  theme_minimal(base_size = 13) +
  theme(
    text            = element_text(color = "black"),
    axis.text       = element_text(color = "black"),
    strip.text      = element_text(color = "black", face = "bold"),
    legend.position = "none"
  )
ggsave("S_Fig_Proportions_Boxplot.png", p_prop, width = 14, height = 8, dpi = 300, bg = "white")
message("Part A boxplot saved.")

# ============================================================
# PART B: Dataset held-out sensitivity analysis
# ============================================================

merged_raw <- seurat_obj

dataset_ids_all <- unique(seurat_obj@meta.data$dataset_id)
message("Datasets to iterate: ", paste(dataset_ids_all, collapse = ", "))

holdout_results <- map_dfr(dataset_ids_all, function(held_out) {
  message("=== Holding out: ", held_out, " ===")
  cells_keep <- rownames(seurat_obj@meta.data)[seurat_obj@meta.data$dataset_id != held_out]
  sub_obj <- subset(seurat_obj, cells = cells_keep)
  sub_obj <- sub_obj %>%
    NormalizeData(verbose = FALSE) %>%
    FindVariableFeatures(nfeatures = 2000, verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(npcs = 20, verbose = FALSE) %>%
    RunHarmony(group.by.vars = "orig.ident", max_iter = 20, verbose = FALSE) %>%
    FindNeighbors(reduction = "harmony", dims = 1:20, verbose = FALSE) %>%
    FindClusters(resolution = 0.5, verbose = FALSE)
  prop_sub <- sub_obj@meta.data %>%
    group_by(dataset_id, group, .data[[annot_col]]) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(dataset_id) %>%
    mutate(proportion = n / sum(n)) %>%
    ungroup()
  wilcox_sub <- map_dfr(cell_types, function(ct) {
    s  <- prop_sub %>% filter(.data[[annot_col]] == ct)
    cv <- s$proportion[s$group == "Control"]
    pv <- s$proportion[s$group == "PD"]
    if (length(cv) < 2 | length(pv) < 2) return(NULL)
    wt <- wilcox.test(cv, pv, exact = FALSE)
    data.frame(
      held_out  = held_out,
      cell_type = ct,
      p_value   = wt$p.value,
      direction = ifelse(mean(pv) > mean(cv), "Up_in_PD", "Down_in_PD")
    )
  })
  wilcox_sub
})

consistency_summary <- holdout_results %>%
  group_by(cell_type) %>%
  summarise(
    n_runs_sig           = sum(p_value < 0.05, na.rm = TRUE),
    n_runs_total         = n(),
    consistent_direction = n_distinct(direction) == 1,
    direction            = first(direction),
    .groups = "drop"
  ) %>%
  mutate(pct_consistent = round(n_runs_sig / n_runs_total * 100, 1)) %>%
  arrange(desc(n_runs_sig))

saveRDS(holdout_results,     "holdout_results_raw.rds")
saveRDS(consistency_summary, "holdout_consistency_summary.rds")

message("Part B complete. Results saved.")
print(consistency_summary)

# ============================================================
# PART C: Paired held-out cross-validation for Random Forest
# ============================================================

rf_model_full <- readRDS("rf_model_top50genes_ntree1000.rds")
rf_genes      <- rownames(rf_model_full$importance)
genes_found   <- rf_genes[rf_genes %in% rownames(seurat_obj)]
gene_expr     <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")[genes_found, ]
expr_cv       <- as.data.frame(t(gene_expr))
expr_cv$PD_flag    <- factor(seurat_obj@meta.data$group, levels = c("Control", "PD"))
expr_cv$dataset_id <- seurat_obj@meta.data$dataset_id

paired_folds <- list(
  list(ctrl = "gse164241_Control", pd = "gse164241_PD"),
  list(ctrl = "gse152042_Control", pd = "gse152042_PD"),
  list(ctrl = "byrd20_Control",    pd = "gse207502_PD")
)

set.seed(42)
cv_results <- map_dfr(seq_along(paired_folds), function(i) {
  held_ctrl <- paired_folds[[i]]$ctrl
  held_pd   <- paired_folds[[i]]$pd
  message(sprintf("CV fold %d: held-out = %s + %s", i, held_ctrl, held_pd))
  train_df <- expr_cv %>% filter(!dataset_id %in% c(held_ctrl, held_pd)) %>% select(-dataset_id)
  test_df  <- expr_cv %>% filter( dataset_id %in% c(held_ctrl, held_pd)) %>% select(-dataset_id)
  if (length(unique(test_df$PD_flag)) < 2) {
    message("Skipping fold ", i, ": test set has only one class.")
    return(NULL)
  }
  rf_cv  <- randomForest(PD_flag ~ ., data = train_df, importance = FALSE, ntree = 500)
  probs  <- predict(rf_cv, newdata = test_df, type = "prob")[, "PD"]
  labels <- ifelse(test_df$PD_flag == "PD", 1, 0)
  roc_cv <- roc(response = labels, predictor = probs, quiet = TRUE)
  data.frame(
    fold          = i,
    held_out_ctrl = held_ctrl,
    held_out_pd   = held_pd,
    n_test_cells  = nrow(test_df),
    AUC           = round(as.numeric(roc_cv$auc), 3)
  )
})

message("\nPaired held-out CV AUC results:")
print(cv_results)
mean_auc <- mean(cv_results$AUC, na.rm = TRUE)
sd_auc   <- sd(cv_results$AUC,  na.rm = TRUE)
message(sprintf("Mean AUC = %.3f, SD = %.3f", mean_auc, sd_auc))

saveRDS(cv_results, "cv_results_paired_holdout.rds")
write.csv(cv_results, "S_Tab_S3_CV_AUC.csv", row.names = FALSE)

p_cv <- ggplot(cv_results, aes(x = factor(fold), y = AUC)) +
  geom_col(fill = "steelblue", color = "black", width = 0.55) +
  geom_hline(yintercept = mean_auc, linetype = "dashed", color = "black") +
  annotate("text", x = Inf, y = mean_auc + 0.03,
           label = sprintf("Mean = %.3f", mean_auc),
           hjust = 1.1, size = 4, color = "black") +
  scale_x_discrete(labels = c("1: gse164241 pair", "2: gse152042 pair", "3: byrd20/gse207502 pair")) +
  ylim(0, 1) +
  labs(title = "Paired dataset held-out cross-validation AUC", x = "Fold", y = "AUC") +
  theme_minimal(base_size = 13) +
  theme(
    text        = element_text(color = "black"),
    axis.text   = element_text(color = "black"),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )
ggsave("S_Fig_CV_AUC_BarChart.png", p_cv, width = 7, height = 5, dpi = 300, bg = "white")
message("Part C complete.")

# ============================================================
# PART D: External validation on bulk RNA-seq (GSE16134)
# ============================================================
# 前置步骤（只做一次）：
# 1. 浏览器下载 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE16nnn/GSE16134/matrix/GSE16134_series_matrix.txt.gz
# 2. 放到 rds_path 文件夹
# 3. 运行下面的读取代码生成RDS

library(hgu133plus2.db)
library(AnnotationDbi)
library(tibble)

rds_path <- "/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human/Integration-7 revision/"

bulk_data  <- readRDS(paste0(rds_path, "GSE16134_bulk.rds"))
expr_bulk  <- bulk_data$expr
pheno_bulk <- bulk_data$pheno

probe_ids           <- rownames(expr_bulk)
symbol_map          <- mapIds(hgu133plus2.db, keys = probe_ids,
                              column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
rownames(expr_bulk) <- symbol_map

expr_df_bulk <- as.data.frame(expr_bulk) %>%
  rownames_to_column("gene") %>%
  filter(!is.na(gene), gene != "") %>%
  group_by(gene) %>%
  summarise(across(everything(), mean), .groups = "drop") %>%
  column_to_rownames("gene")

saveRDS(expr_df_bulk, paste0(rds_path, "GSE16134_expr_mapped.rds"))

imp_df      <- as.data.frame(randomForest::importance(rf_model_full))
top20_genes <- rownames(imp_df)[order(imp_df$MeanDecreaseGini, decreasing = TRUE)][1:20]

genes_in_bulk <- top20_genes[top20_genes %in% rownames(expr_df_bulk)]
message("Top 20 genes found in bulk dataset: ", length(genes_in_bulk), " / ", length(top20_genes))
message("Missing: ", paste(setdiff(top20_genes, rownames(expr_df_bulk)), collapse = ", "))

pd_numeric <- as.integer(grepl("Diseased", pheno_bulk$disease_status))
message("External cohort: ", sum(pd_numeric == 0), " controls, ", sum(pd_numeric == 1), " PD samples")

expr_t         <- as.data.frame(t(expr_df_bulk[genes_in_bulk, ]))
expr_t$PD_flag <- factor(ifelse(pd_numeric == 1, "PD", "Control"), levels = c("Control", "PD"))

genes_found_sc <- genes_in_bulk[genes_in_bulk %in% colnames(expr_cv)]
train_sc       <- expr_cv[, c(genes_found_sc, "PD_flag")]

set.seed(42)
rf_external <- randomForest(PD_flag ~ ., data = train_sc, importance = FALSE, ntree = 500)
saveRDS(rf_external, paste0(rds_path, "rf_external_GSE16134.rds"))

test_bulk  <- expr_t[, c(genes_found_sc, "PD_flag")]
probs_ext  <- predict(rf_external, newdata = test_bulk, type = "prob")[, "PD"]
labels_ext <- ifelse(test_bulk$PD_flag == "PD", 1, 0)
roc_ext    <- roc(response = labels_ext, predictor = probs_ext, quiet = TRUE)
message(sprintf("External validation AUC (GSE16134): %.3f", as.numeric(roc_ext$auc)))

saveRDS(roc_ext, paste0(rds_path, "roc_external_GSE16134.rds"))

roc_ext_df <- data.frame(fpr = 1 - roc_ext$specificities, tpr = roc_ext$sensitivities)
p_roc_ext  <- ggplot(roc_ext_df, aes(x = fpr, y = tpr)) +
  geom_path(color = "firebrick", linewidth = 1.2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  coord_fixed() +
  labs(
    title = sprintf("External Validation ROC (GSE16134, AUC = %.3f)", as.numeric(roc_ext$auc)),
    x = "False Positive Rate",
    y = "True Positive Rate"
  ) +
  theme_minimal(base_size = 13) +
  theme(text = element_text(color = "black"), axis.text = element_text(color = "black"))
ggsave("S_Fig_External_ROC_GSE16134.png",
       p_roc_ext, width = 5, height = 5, dpi = 300, bg = "white")
message("Part D complete.")

message("\n===== SUMMARY =====")
message(sprintf("Part A: %d datasets analyzed. Wilcoxon + effect size saved.", length(dataset_ids_all)))
message("Part B: Directional consistency across held-out iterations saved.")
message(sprintf("Part C: Mean AUC = %.3f (SD = %.3f) across %d paired folds.", mean_auc, sd_auc, nrow(cv_results)))
message(sprintf("Part D: External AUC (GSE16134) = %.3f using %d/%d top-20 genes.",
                as.numeric(roc_ext$auc), length(genes_in_bulk), length(top20_genes)))






#######

#######

# ---- Directional concordance validation ----
# Step 1: 在GSE16134 bulk数据里计算每个基因的Diseased vs Healthy差异
bulk_diseased <- expr_df_bulk[genes_in_bulk, pheno_bulk$disease_status %in% 
                                grep("Diseased", pheno_bulk$disease_status, value = TRUE)]
bulk_healthy  <- expr_df_bulk[genes_in_bulk, pheno_bulk$disease_status %in% 
                                grep("Healthy", pheno_bulk$disease_status, value = TRUE)]

bulk_fc <- data.frame(
  gene      = genes_in_bulk,
  mean_PD   = rowMeans(bulk_diseased),
  mean_Ctrl = rowMeans(bulk_healthy)
) %>% mutate(
  logFC_bulk    = log2(mean_PD / mean_Ctrl),
  direction_bulk = ifelse(logFC_bulk > 0, "Up_in_PD", "Down_in_PD")
)

# Step 2: 在scRNA-seq数据里计算同样20个基因的方向
sc_expr <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")[genes_in_bulk, ]
sc_pd   <- rowMeans(sc_expr[, seurat_obj@meta.data$group == "PD"])
sc_ctrl <- rowMeans(sc_expr[, seurat_obj@meta.data$group == "Control"])

sc_fc <- data.frame(
  gene      = genes_in_bulk,
  mean_PD_sc   = sc_pd,
  mean_Ctrl_sc = sc_ctrl
) %>% mutate(
  logFC_sc    = log2(mean_PD_sc / mean_Ctrl_sc),
  direction_sc = ifelse(logFC_sc > 0, "Up_in_PD", "Down_in_PD")
)

# Step 3: 合并比较
concordance <- merge(bulk_fc, sc_fc, by = "gene")
concordance$concordant <- concordance$direction_bulk == concordance$direction_sc

n_concordant <- sum(concordance$concordant)
n_total      <- nrow(concordance)
binom_p      <- binom.test(n_concordant, n_total, p = 0.5, alternative = "greater")$p.value

message(sprintf("Directional concordance: %d/%d genes (%.1f%%), binomial p = %.4f",
                n_concordant, n_total, n_concordant/n_total*100, binom_p))
print(concordance[, c("gene", "logFC_bulk", "direction_bulk", "logFC_sc", "direction_sc", "concordant")])

# Step 4: Wilcoxon检验每个基因在bulk里是否显著差异
bulk_wilcox <- map_dfr(genes_in_bulk, function(g) {
  pd_vals   <- as.numeric(bulk_diseased[g, ])
  ctrl_vals <- as.numeric(bulk_healthy[g, ])
  wt <- wilcox.test(pd_vals, ctrl_vals)
  data.frame(gene = g, p_value_bulk = wt$p.value)
})
concordance <- merge(concordance, bulk_wilcox, by = "gene")
concordance$p_adj_bulk <- p.adjust(concordance$p_value_bulk, method = "BH")

n_sig_concordant <- sum(concordance$concordant & concordance$p_adj_bulk < 0.05)
message(sprintf("Significant AND concordant: %d/%d genes", n_sig_concordant, n_total))

write.csv(concordance, "SupplementaryTable_ExternalValidation_Concordance.csv", row.names = FALSE)
saveRDS(concordance, paste0(rds_path, "concordance_GSE16134.rds"))

# Step 5: 可视化
concordance$label <- ifelse(concordance$concordant, "Concordant", "Discordant")
p_conc <- ggplot(concordance, aes(x = logFC_sc, y = logFC_bulk, color = label)) +
  geom_point(size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text(aes(label = gene), size = 2.5, vjust = -0.8, color = "black") +
  scale_color_manual(values = c(Concordant = "forestgreen", Discordant = "firebrick")) +
  labs(
    title = sprintf("Cross-platform concordance: %d/%d genes (p = %.4f)",
                    n_concordant, n_total, binom_p),
    x = "log2FC (scRNA-seq: PD vs Control)",
    y = "log2FC (GSE16134 bulk: Diseased vs Healthy)",
    color = NULL # 检查barcode结构，看有没有donor前缀
    head(rownames(seurat_obj@meta.data), 20)
    
    # 检查有没有其他可能的donor列
    colnames(seurat_obj@meta.data)
    
    # 看看每个dataset里barcode的前缀分布
    library(stringr)
    meta <- seurat_obj@meta.data
    meta$barcode_prefix <- str_extract(rownames(meta), "^[^_]+")
    table(meta$orig.ident, meta$barcode_prefix)
  ) +
  theme_minimal(base_size = 13) +
  theme(text = element_text(color = "black"), axis.text = element_text(color = "black"))

message("Concordance validation complete.")

sig_genes <- concordance[concordance$p_adj_bulk < 0.05, ]
n_sig <- nrow(sig_genes)
n_sig_conc <- sum(sig_genes$concordant)
binom_sig <- binom.test(n_sig_conc, n_sig, p = 0.5, alternative = "greater")$p.value
message(sprintf("Among bulk-significant genes: %d/%d concordant (%.1f%%), p = %.4f",
                n_sig_conc, n_sig, n_sig_conc/n_sig*100, binom_sig))




# ============================================================
# PART A OPTIMIZATION: Bootstrap 95% CI
# ============================================================

set.seed(42)
n_boot <- 10000

boot_results <- map_dfr(cell_types, function(ct) {
  sub <- prop_df %>% filter(.data[[annot_col]] == ct)
  ctrl_vals <- sub$proportion[sub$group == "Control"]
  pd_vals   <- sub$proportion[sub$group == "PD"]
  if (length(ctrl_vals) < 2 | length(pd_vals) < 2) return(NULL)
  
  obs_diff <- mean(pd_vals) - mean(ctrl_vals)
  
  boot_diffs <- replicate(n_boot, {
    bc <- sample(ctrl_vals, replace = TRUE)
    bp <- sample(pd_vals, replace = TRUE)
    mean(bp) - mean(bc)
  })
  
  ci_lower <- quantile(boot_diffs, 0.025)
  ci_upper <- quantile(boot_diffs, 0.975)
  ci_excludes_zero <- (ci_lower > 0) | (ci_upper < 0)
  
  data.frame(
    cell_type        = ct,
    mean_diff        = round(obs_diff, 4),
    CI_lower         = round(ci_lower, 4),
    CI_upper         = round(ci_upper, 4),
    CI_excludes_zero = ci_excludes_zero,
    direction        = ifelse(obs_diff > 0, "Up_in_PD", "Down_in_PD")
  )
})

boot_results <- boot_results %>% arrange(desc(abs(mean_diff)))
print(boot_results)
write.csv(boot_results, "S_Tab_S2_Bootstrap_CI.csv", row.names = FALSE)

p_boot <- ggplot(boot_results, aes(x = reorder(cell_type, mean_diff), y = mean_diff)) +
  geom_point(aes(color = CI_excludes_zero), size = 3) +
  geom_errorbar(aes(ymin = CI_lower, ymax = CI_upper, color = CI_excludes_zero), width = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey40"),
                     labels = c("Includes zero", "Excludes zero")) +
  coord_flip() +
  labs(
    title = "Cell-type proportion differences (PD - Control) with 95% Bootstrap CI",
    x = NULL,
    y = "Proportion difference (PD - Control)",
    color = "95% CI"
  ) +
  theme_minimal(base_size = 13) +
  theme(text = element_text(color = "black"), axis.text = element_text(color = "black"))
ggsave("S_Fig_Bootstrap_ForestPlot.png",
       p_boot, width = 10, height = 7, dpi = 300, bg = "white")
saveRDS(boot_results, paste0(rds_path, "boot_results_proportions.rds"))
message("Part A bootstrap optimization complete.")

# ============================================================
# PART B OPTIMIZATION: Effect size heatmap
# ============================================================

holdout_effect <- map_dfr(dataset_ids_all, function(held_out) {
  cells_keep <- rownames(seurat_obj@meta.data)[seurat_obj@meta.data$dataset_id != held_out]
  sub_meta <- seurat_obj@meta.data[cells_keep, ]
  
  prop_sub <- sub_meta %>%
    group_by(dataset_id, group, .data[[annot_col]]) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(dataset_id) %>%
    mutate(proportion = n / sum(n)) %>%
    ungroup()
  
  map_dfr(cell_types, function(ct) {
    s  <- prop_sub %>% filter(.data[[annot_col]] == ct)
    cv <- s$proportion[s$group == "Control"]
    pv <- s$proportion[s$group == "PD"]
    if (length(cv) < 2 | length(pv) < 2) return(NULL)
    diff <- mean(pv) - mean(cv)
    data.frame(
      held_out  = held_out,
      cell_type = ct,
      diff      = round(diff, 4),
      direction = ifelse(diff > 0, "Up", "Down")
    )
  })
})

holdout_wide <- holdout_effect %>%
  dplyr::select(held_out, cell_type, direction) %>%
  pivot_wider(names_from = held_out, values_from = direction)

direction_summary <- holdout_effect %>%
  group_by(cell_type) %>%
  summarise(
    n_up         = sum(direction == "Up"),
    n_down       = sum(direction == "Down"),
    n_total      = n(),
    pct_majority = round(max(n_up, n_down) / n_total * 100, 1),
    majority_dir = ifelse(n_up >= n_down, "Up_in_PD", "Down_in_PD"),
    mean_diff    = round(mean(diff), 4),
    .groups = "drop"
  ) %>%
  arrange(desc(pct_majority))

print(direction_summary)
write.csv(direction_summary, "S_Tab_S2_Direction_Consistency.csv", row.names = FALSE)

holdout_effect$cell_type <- factor(holdout_effect$cell_type,
                                   levels = direction_summary$cell_type)
p_heatmap <- ggplot(holdout_effect, aes(x = held_out, y = cell_type, fill = diff)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "dodgerblue", mid = "white", high = "firebrick",
                       midpoint = 0, name = "PD - Control") +
  labs(
    title = "Cell-type proportion differences across held-out iterations",
    x = "Held-out dataset",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    text        = element_text(color = "black"),
    axis.text   = element_text(color = "black"),
    axis.text.x = element_text(angle = 35, hjust = 1)
  )
ggsave("S_Fig_S2_HeldOut_Heatmap.png",
       p_heatmap, width = 10, height = 7, dpi = 300, bg = "white")
saveRDS(holdout_effect, paste0(rds_path, "holdout_effect_sizes.rds"))
message("Part B effect size optimization complete.")

# ============================================================
# PART D OPTIMIZATION: Spearman correlation
# ============================================================

concordance_finite <- concordance[is.finite(concordance$logFC_sc) & is.finite(concordance$logFC_bulk), ]

cor_test <- cor.test(concordance_finite$logFC_sc, concordance_finite$logFC_bulk, method = "spearman")
message(sprintf("Spearman rho = %.3f, p = %.4f (n = %d genes)",
                cor_test$estimate, cor_test$p.value, nrow(concordance_finite)))

cor_pearson <- cor.test(concordance_finite$logFC_sc, concordance_finite$logFC_bulk, method = "pearson")
message(sprintf("Pearson r = %.3f, p = %.4f", cor_pearson$estimate, cor_pearson$p.value))

p_conc2 <- ggplot(concordance_finite, aes(x = logFC_sc, y = logFC_bulk)) +
  geom_point(aes(color = label), size = 3) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.8, linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
  geom_text(aes(label = gene), size = 2.5, vjust = -0.8, color = "black") +
  scale_color_manual(values = c(Concordant = "forestgreen", Discordant = "firebrick")) +
  labs(
    title = sprintf("Cross-platform validation (Spearman rho = %.2f, p = %.3f)",
                    cor_test$estimate, cor_test$p.value),
    x = "log2FC (scRNA-seq: PD vs Control)",
    y = "log2FC (GSE16134 bulk: Diseased vs Healthy)",
    color = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(text = element_text(color = "black"), axis.text = element_text(color = "black"))
ggsave("S_Fig_Spearman_Correlation.png",
       p_conc2, width = 7, height = 6, dpi = 300, bg = "white")

# 生成正确的 Fig. S7（不覆盖任何已有文件）
concordance <- readRDS(paste0(rds_path, "concordance_GSE16134.rds"))
concordance$label <- ifelse(concordance$concordant, "Concordant", "Discordant")

# 去掉logFC为Inf的3个基因（MICOS10, SEPTIN7, TLE5），它们把x轴拉歪了
conc_plot <- concordance[is.finite(concordance$logFC_sc) & is.finite(concordance$logFC_bulk), ]

# 标题用9/12 bulk-significant framing
sig_conc <- sum(concordance$concordant[concordance$p_adj_bulk < 0.05], na.rm = TRUE)
sig_total <- sum(concordance$p_adj_bulk < 0.05, na.rm = TRUE)

p_s7 <- ggplot(conc_plot, aes(x = logFC_sc, y = logFC_bulk, color = label)) +
  geom_point(size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text(aes(label = gene), size = 2.5, vjust = -0.8, color = "black") +
  scale_color_manual(values = c(Concordant = "forestgreen", Discordant = "firebrick")) +
  labs(
    title = sprintf("Cross-platform validation: %d/%d bulk-significant genes concordant (75%%)",
                    sig_conc, sig_total),
    x = "log2FC (scRNA-seq: PD vs Control)",
    y = "log2FC (GSE16134 bulk: Diseased vs Healthy)",
    color = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(text = element_text(color = "black"), axis.text = element_text(color = "black"))
ggsave("Fig_S7_ExternalValidation_Concordance.png",
       p_s7, width = 7, height = 6, dpi = 300, bg = "white")
message("Fig S7 corrected and saved.")


# 补入MICOS10和SEPTIN7（有bulk显著性但scRNA-seq logFC为Inf，被排除出图）
concordance_export <- concordance  # 用完整对象导出，不用conc_plot
concordance_export$label <- ifelse(concordance_export$concordant, "Concordant", "Discordant")
write.csv(concordance_export, "Supplementary_Tab_S4_concordance.csv", row.names = FALSE)

message("Part D Spearman optimization complete.")

message("\n===== OPTIMIZATION SUMMARY =====")
message(sprintf("Part A: Bootstrap CI complete. Check how many CIs exclude zero."))
message(sprintf("Part B: %d/%d cell types with >=83%% directional consistency.",
                sum(direction_summary$pct_majority >= 83.3), nrow(direction_summary)))
message(sprintf("Part D: Spearman rho = %.3f, p = %.4f (n = %d genes)",
                cor_test$estimate, cor_test$p.value, nrow(concordance_finite)))