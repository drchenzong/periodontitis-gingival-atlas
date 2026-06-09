############################################
# Full Continuous Code with Extended Reporting,
# Directional Information, Pathway Activity, and Causal Analysis
# (先排除 housekeeping 基因，再选择 top 50)
############################################

# Step 0: Clean Environment (optional)
rm(list = ls())
gc()

# Step 1: Set Working Directory (adjust as needed)
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

# Step 2: Load Required Packages
if (!require(Seurat)) { install.packages("Seurat"); library(Seurat) }
if (!require(randomForest)) { install.packages("randomForest"); library(randomForest) }
if (!require(caret)) { install.packages("caret"); library(caret) }
if (!require(pROC)) { install.packages("pROC"); library(pROC) }
if (!require(dplyr)) { install.packages("dplyr"); library(dplyr) }
if (!require(tibble)) install.packages("tibble"); library(tibble)
if (!require(clusterProfiler)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install("clusterProfiler")
  library(clusterProfiler)
}
if (!require(org.Hs.eg.db)) { BiocManager::install("org.Hs.eg.db"); library(org.Hs.eg.db) }
if (!require(enrichplot)) { BiocManager::install("enrichplot"); library(enrichplot) }
if (!require(GSVA)) { 
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install("GSVA")
  library(GSVA)
}
if (!require(mediation)) { install.packages("mediation"); library(mediation) }

library(GSVA)
library(SummarizedExperiment)

# Step 3: Load Integrated Seurat Object (contains both PD and Control cells)
seurat_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")

# ---- Step 3.1: Remove Mitochondrial Genes ----
mt_genes <- grep("^MT[-\\.]", rownames(seurat_obj), value = TRUE, ignore.case = TRUE)
if (length(mt_genes) > 0) {
  seurat_obj <- subset(seurat_obj, features = setdiff(rownames(seurat_obj), mt_genes))
  cat("Removed", length(mt_genes), "mitochondrial genes from analysis.\n")
} else {
  cat("No mitochondrial genes found to remove.\n")
}

# 检查 meta.data 中的列，确定 PD 分组
cat("Meta data column names:\n")
print(colnames(seurat_obj@meta.data))

# 使用 "group" 列作为 PD 状态
if ("group" %in% colnames(seurat_obj@meta.data)) {
  seurat_obj@meta.data$PD_flag <- as.factor(seurat_obj@meta.data$group)
} else {
  stop("No grouping column found in meta.data. Please verify your data.")
}
cat("Summary of PD_flag:\n")
print(summary(seurat_obj@meta.data$PD_flag))
# e.g., Control: 47233, PD: 55540

# Step 4: Differential Expression Analysis between PD and Control
degs <- FindMarkers(seurat_obj,
                    ident.1 = "PD", 
                    ident.2 = "Control", 
                    group.by = "PD_flag",
                    test.use = "wilcox",
                    min.pct = 0.1,
                    logfc.threshold = 0.25)
cat("Number of DEGs identified (with adjusted p < 0.05):\n")
degs_sig <- degs[degs$p_val_adj < 0.05, ]
print(nrow(degs_sig))  # 例如 3403 个显著 DEG

# 按 adjusted p-value 排序
degs_sig <- degs_sig[order(degs_sig$p_val_adj), ]

# ---- Step 4.1: Exclude Housekeeping Genes and select top 50 ----
# 更新的排除列表，包含原来的 housekeeping 基因以及下面列出的明显属于基础、内参或核糖体、翻译相关的基因
excluded_genes <- c(
  # 原始排除列表：
  "EEF1G", "RPL22L1",
  "ATP5F1E", "ATP5E", "ATP5MG", "ATP5MC2", "ATP5L",
  "ATP5G2", "ATP5I", "ATP6V0C", "ATP5F1D", "ATP5PF",
  "TUBB4B",
  "RNASEK",
  "HSPA1A", "HSPA1B", "HSPA5", "HSPH1",
  "RACK1", "GNB2L1",
  # 新增要排除的基因：
  "NOP53", "SLC38A2", "TOMM6", "TRIR", "CIAO2B",
  "HBB", "SHFM1", "DNAJA1", "DDX3X", "RPL17",
  "ATP5F1B", "CSRNP1", "LINC-PINT", "EIF4A1"
)
degs_sig_excluded <- degs_sig[ !(rownames(degs_sig) %in% excluded_genes), ]
topN <- 50
top_degs <- head(degs_sig_excluded, topN)
candidate_genes_auto <- rownames(top_degs)
cat("Automatically selected top 50 DEGs (after excluding housekeeping genes):\n")
print(candidate_genes_auto)
cat("Log2 Fold Changes of selected top 50 DEGs:\n")
print(top_degs[, c("avg_log2FC", "p_val_adj")])

# Step 5: Pathway Enrichment Analysis Using clusterProfiler
gene_symbols <- candidate_genes_auto
entrez_ids <- mapIds(org.Hs.eg.db,
                     keys = gene_symbols,
                     column = "ENTREZID",
                     keytype = "SYMBOL",
                     multiVals = "first")
entrez_ids <- na.omit(entrez_ids)

# KEGG Enrichment Analysis
kegg_results <- enrichKEGG(gene         = entrez_ids,
                           organism     = 'hsa',
                           pAdjustMethod= "BH",
                           pvalueCutoff = 0.05)
cat("KEGG enrichment analysis results (first few rows):\n")
print(head(kegg_results))
# 解决 dotplot 报错：将 geneID 转换为字符型
if ("geneID" %in% colnames(kegg_results@result)) {
  kegg_results@result$geneID <- as.character(kegg_results@result$geneID)
}
tryCatch({
  p_dot_kegg <- dotplot(kegg_results, showCategory = 10) + 
    ggtitle("Top 10 KEGG Pathways Enriched")
  print(p_dot_kegg)
}, error = function(e){
  cat("Error in KEGG dotplot:", e$message, "\n")
})

# GO Enrichment Analysis (BP)
go_results <- enrichGO(gene         = entrez_ids,
                       OrgDb        = org.Hs.eg.db,
                       keyType      = "ENTREZID",
                       ont          = "BP",
                       pAdjustMethod= "BH",
                       pvalueCutoff = 0.05)
cat("GO BP enrichment analysis results (first few rows):\n")
print(head(go_results))
if ("geneID" %in% colnames(go_results@result)) {
  go_results@result$geneID <- as.character(go_results@result$geneID)
}
tryCatch({
  p_dot_go <- dotplot(go_results, showCategory = 10) + 
    ggtitle("Top 10 GO BP Terms Enriched")
  print(p_dot_go)
}, error = function(e){
  cat("Error in GO dotplot:", e$message, "\n")
})

# Step 6: Extract Expression Data for Candidate Genes
genes_found <- candidate_genes_auto[candidate_genes_auto %in% rownames(seurat_obj)]
cat("Candidate genes found in Seurat object after exclusion:\n")
print(genes_found)
gene_expr <- GetAssayData(seurat_obj, assay = "RNA", slot = "data")[genes_found, ]
expr_df <- as.data.frame(t(gene_expr))
expr_df <- setNames(expr_df, make.names(colnames(expr_df), unique = TRUE))
expr_df$Cell <- rownames(expr_df)
expr_df <- cbind(expr_df, seurat_obj@meta.data[, "PD_flag", drop = FALSE])
cat("Dimension of candidate gene expression data (cells x genes):", dim(expr_df), "\n")
head(expr_df)

# Step 7: Build a Random Forest Model to Predict PD Status
set.seed(1234)
train_index <- createDataPartition(expr_df$PD_flag, p = 0.8, list = FALSE)
train_data <- expr_df[train_index, ]
test_data  <- expr_df[-train_index, ]

rf_model <- randomForest(PD_flag ~ . - Cell, data = train_data, importance = TRUE, ntree = 500)
cat("Random Forest Model Summary:\n")
print(rf_model)

# Save the model to avoid retraining
saveRDS(rf_model, file = "rf_model_top50genes_ntree500.rds")
rf_model <- readRDS("rf_model_top50genes_ntree500.rds")

# Detailed Confusion Matrix Reporting:
predictions <- predict(rf_model, newdata = test_data)
conf_mat <- table(Predicted = predictions, Actual = test_data$PD_flag)
cat("Confusion Matrix:\n")
print(conf_mat)

control_total <- sum(test_data$PD_flag == "Control")
control_correct <- conf_mat["Control", "Control"]
control_wrong <- conf_mat["PD", "Control"]
control_accuracy <- control_correct / control_total
control_error <- control_wrong / control_total
cat("Control Group: Total =", control_total, 
    ", Correct =", control_correct, 
    ", Wrong =", control_wrong, 
    ", Accuracy =", round(control_accuracy, 4), 
    ", Error =", round(control_error, 4), "\n")

pd_total <- sum(test_data$PD_flag == "PD")
pd_correct <- conf_mat["PD", "PD"]
pd_wrong <- conf_mat["Control", "PD"]
pd_accuracy <- pd_correct / pd_total
pd_error <- pd_wrong / pd_total
cat("PD Group: Total =", pd_total, 
    ", Correct =", pd_correct, 
    ", Wrong =", pd_wrong, 
    ", Accuracy =", round(pd_accuracy, 4), 
    ", Error =", round(pd_error, 4), "\n")

# ROC Analysis (set PD = 1, Control = 0)
test_data$PD_numeric <- ifelse(test_data$PD_flag == "PD", 1, 0)
rf_probs <- predict(rf_model, newdata = test_data, type = "prob")[, "PD"]
roc_obj <- roc(response = test_data$PD_numeric, predictor = rf_probs)
cat("ROC AUC:", roc_obj$auc, "\n")

# Step 8: Output Variable Importance from Random Forest Model
importance_df <- as.data.frame(importance(rf_model))
importance_df$Variable <- rownames(importance_df)
importance_df <- importance_df[order(importance_df$MeanDecreaseGini, decreasing = TRUE), ]

deg_stats <- top_degs[, c("avg_log2FC", "p_val_adj")]
deg_stats$Variable <- rownames(deg_stats)
importance_df <- merge(importance_df, deg_stats, by = "Variable", all.x = TRUE)
importance_df <- importance_df[order(importance_df$MeanDecreaseGini, decreasing = TRUE), ]

cat("Variable Importance with Fold Change Information (sorted by MeanDecreaseGini):\n")
print(importance_df)

# Step pre-9: Clean up unnecessary variables
keep_vars <- c(
  "seurat_obj", "gsva_rds_path",
  "gene_expr", "expr_mat", 
  "pathway_list_all", "kegg_results", 
  "expr_df", "train_data", "test_data",
  "rf_model", "rf_probs", "predictions",
  "top_degs", "importance_df", "degs_sig"
)
rm(list = setdiff(ls(), keep_vars))
gc()

###############################################
# Step 9: Calculate Pathway Activity Scores using GSVA (compatible with Bioc 3.18+)
###############################################

gsva_rds_path <- "gsva_scores_topKEGG.rds"

if (!requireNamespace("GSVA", quietly = TRUE)) {
  BiocManager::install("GSVA")
}
library(GSVA)
library(SummarizedExperiment)

if (file.exists(gsva_rds_path)) {
  cat(">>> Loading previously saved GSVA scores from file...\n")
  gsva_scores <- readRDS(gsva_rds_path)
} else {
  if (nrow(kegg_results) > 0) {
    cat(">>> Computing GSVA scores from expression matrix using compatible GSVA syntax...\n")
    kegg_df <- as.data.frame(kegg_results)
    pathway_list <- lapply(kegg_df$geneID, function(x) unlist(strsplit(x, split = "/")))
    names(pathway_list) <- kegg_df$ID
    pathway_list <- pathway_list[sapply(pathway_list, length) >= 5]
    
    expr_mat <- as.matrix(GetAssayData(seurat_obj, assay = "RNA", slot = "data"))
    se <- SummarizedExperiment(assays = list(expr = expr_mat))
    
    gsva_scores_se <- gsva(se, pathway_list, method = "gsva", kcdf = "Gaussian", min.sz = 5, verbose = TRUE)
    gsva_scores <- assay(gsva_scores_se)
    
    saveRDS(gsva_scores, file = gsva_rds_path)
    cat(">>> GSVA scores saved to:", gsva_rds_path, "\n")
  } else {
    stop("No KEGG pathways available for GSVA computation.")
  }
}

gsva_scores <- readRDS("gsva_scores.rds")
cat("GSVA scores loaded from gsva_scores.rds\n")

# Step 10: Mediation Analysis for Causal Inference Example (Patient-Level)
if ("patientID" %in% colnames(seurat_obj@meta.data)) {
  library(dplyr)
  bulk_expr <- seurat_obj@meta.data %>%
    mutate(HSPA1B_expr = FetchData(seurat_obj, vars = "HSPA1B")[,1]) %>%
    group_by(patientID) %>%
    summarize(HSPA1B_avg = mean(HSPA1B_expr, na.rm = TRUE),
              PD_flag = first(PD_flag))
  
  nhanes_data <- read.csv("NHANES_PD_Analysis.csv", stringsAsFactors = FALSE)
  merged_bulk <- inner_join(nhanes_data, bulk_expr, by = "patientID")
  
  if ("DR1TKCAL" %in% colnames(merged_bulk) & "RIDAGEYR" %in% colnames(merged_bulk)) {
    med.fit <- lm(HSPA1B_avg ~ DR1TKCAL + RIDAGEYR, data = merged_bulk)
    out.fit <- glm(PD_flag ~ DR1TKCAL + HSPA1B_avg + RIDAGEYR, data = merged_bulk, family = binomial)
    med.out <- mediate(med.fit, out.fit, treat = "DR1TKCAL", mediator = "HSPA1B_avg", sims = 1000)
    cat("Mediation Analysis Summary (Patient-level):\n")
    print(summary(med.out))
  } else {
    cat("Merged bulk data does not contain necessary columns for mediation analysis.\n")
  }
} else {
  cat("No patientID found in Seurat meta.data. Mediation analysis skipped.\n")
}

############################################
# Step 11: Summary of Results and Implications
############################################
cat(">>> AI-based analysis completed.\n")
cat("DEG analysis identified", nrow(degs_sig), "significant genes, and after exclusion the top 50 are used for further analysis.\n")
cat("Pathway enrichment analysis (KEGG and GO) suggests that certain cellular processes are affected.\n")
cat("The Random Forest model shows high predictive performance with ROC AUC ~", roc_obj$auc, ".\n")
cat("Detailed confusion metrics:\n")
cat("  - Control group: Total =", control_total, ", Correct =", control_correct, 
    ", Wrong =", control_wrong, ", Accuracy =", round(control_accuracy, 4), 
    ", Error =", round(control_error, 4), "\n")
cat("  - PD group: Total =", pd_total, ", Correct =", pd_correct, 
    ", Wrong =", pd_wrong, ", Accuracy =", round(pd_accuracy, 4), 
    ", Error =", round(pd_error, 4), "\n")
cat("Variable importance (with fold change information):\n")
print(importance_df)
cat("GSVA pathway activity scores computed for", ncol(gsva_scores), "pathways across", nrow(gsva_scores), "cells.\n")
cat("Mediation analysis (if patient-level data available) tested whether a clinical parameter (e.g., DR1TKCAL) influences PD status via changes in key gene expression (e.g., HSPA1B).\n")
cat("Future directions include integrating these findings into a multi-scale model and experimentally validating the candidate biomarkers.\n")

# End of Script
