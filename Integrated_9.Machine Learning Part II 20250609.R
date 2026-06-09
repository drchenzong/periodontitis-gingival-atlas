############################################
# Full Continuous Code with Extended Reporting,
# Directional Information, Pathway Activity, and Causal Analysis
# (先排除 housekeeping 基因，再选择 top 50)
############################################

# Step 0: Clean Environment (optional)
# rm(list = ls()); gc()

# Step 1: Set Working Directory (adjust as needed)
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

# Step 2: Load Required Packages
if (!require(Seurat))       install.packages("Seurat");       library(Seurat)
if (!require(randomForest)) install.packages("randomForest"); library(randomForest)
if (!require(caret))        install.packages("caret");        library(caret)
if (!require(pROC))         install.packages("pROC");         library(pROC)
if (!require(dplyr))        install.packages("dplyr");        library(dplyr)
if (!require(clusterProfiler)) {
  if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
  BiocManager::install("clusterProfiler"); library(clusterProfiler)
}
if (!require(org.Hs.eg.db)) BiocManager::install("org.Hs.eg.db"); library(org.Hs.eg.db)
if (!require(enrichplot))   BiocManager::install("enrichplot");   library(enrichplot)
if (!require(GSVA)) {
  if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
  BiocManager::install("GSVA"); library(GSVA)
}
if (!require(mediation)) install.packages("mediation"); library(mediation)
library(SummarizedExperiment)
library(ggplot2); library(ggrepel)
library(ComplexHeatmap); library(circlize); library(RColorBrewer)

# Step 3: Load Integrated Seurat Object (contains both PD and Control cells)
seurat_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")

# ---- Step 3.1: Remove Mitochondrial Genes ----
mt_genes <- grep("^MT[-\\.]", rownames(seurat_obj), value=TRUE, ignore.case=TRUE)
if (length(mt_genes)>0) {
  seurat_obj <- subset(seurat_obj, features=setdiff(rownames(seurat_obj), mt_genes))
  message("Removed ", length(mt_genes), " mitochondrial genes.")
}

# Define PD_flag
seurat_obj@meta.data$PD_flag <- factor(seurat_obj@meta.data$group, levels=c("Control","PD"))

# Step 4: Differential Expression Analysis between PD and Control
degs <- FindMarkers(
  seurat_obj,
  ident.1="PD", ident.2="Control",
  group.by="PD_flag",
  test.use="wilcox",
  min.pct=0.1, logfc.threshold=0.25
)
degs_sig <- degs %>% filter(p_val_adj<0.05) %>% arrange(p_val_adj)
message("Significant DEGs: ", nrow(degs_sig))



############################################
# Step 4.1: 生物类型 & 家务基因 & 前缀 & lncRNA/SNHG 排除 & 去重，最终选 top50
############################################

# 4.1.1） 用 biomaRt 拉取 biotype，只保留 protein_coding
library(biomaRt)
mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
gene_info <- getBM(
  attributes = c("hgnc_symbol", "gene_biotype"),
  filters    = "hgnc_symbol",
  values     = rownames(degs_sig),
  mart       = mart
)
gene_info <- gene_info[!duplicated(gene_info$hgnc_symbol), ]
protein_genes <- gene_info$hgnc_symbol[gene_info$gene_biotype == "protein_coding"]
degs_sig <- degs_sig[rownames(degs_sig) %in% protein_genes, ]
message("After protein_coding filter: ", nrow(degs_sig), " genes remain.")

# 4.1.2） 手动排除 housekeeping & 常见伪基因 & lncRNA/SNHG
#    我们在原有列表基础上，额外排除所有以 SNHG、LINC 开头的基因，以及 GAS5、PTRF、H2AFX 等
base_exclude <- c(
  "EEF1G","RPL22L1","ATP5F1E","ATP5E","ATP5MG","ATP5MC2","ATP5L",
  "ATP5G2","ATP5I","ATP6V0C","ATP5F1D","ATP5PF","TUBB4B","RNASEK",
  "HSPA1A","HSPA1B","HSPA5","HSPH1","RACK1","GNB2L1",
  "NOP53","SLC38A2","TOMM6","TRIR","CIAO2B","HBB","SHFM1",
  "DNAJA1","DDX3X","RPL17","ATP5F1B","CSRNP1","EIF4A1"
)
# 自动捕获 SNHG*, LINC*, GAS5, PTRF, H2AFX
lnc_exclude <- grep("^(SNHG|LINC)", rownames(degs_sig), value = TRUE)
manual_extra <- c("GAS5","PTRF","H2AFX")
excluded_genes <- unique(c(base_exclude, lnc_exclude, manual_extra))
degs_sig_excl <- degs_sig[ !rownames(degs_sig) %in% excluded_genes, ]
message("After manual & lncRNA/SNHG exclusion: ", nrow(degs_sig_excl), " genes remain.")

# 4.1.3） 通过前缀再排除剩余的常见 housekeeping 基因
prefix_pattern <- "^(MT-|RPS|RPL|EEF|EIF|HSP|ATP5|TUBB|GNB)"
degs_sig_excl <- degs_sig_excl[ !grepl(prefix_pattern, rownames(degs_sig_excl), ignore.case = TRUE), ]
message("After prefix filtering: ", nrow(degs_sig_excl), " genes remain.")

# 4.1.4） EntrezID 去重（保留首个映射）
library(AnnotationDbi)
ent_map <- mapIds(org.Hs.eg.db,
                  keys    = rownames(degs_sig_excl),
                  column  = "ENTREZID",
                  keytype = "SYMBOL",
                  multiVals = "first")
df <- degs_sig_excl
df$Entrez <- ent_map[rownames(df)]
df <- df[ !is.na(df$Entrez), ]
df <- df[ !duplicated(df$Entrez), ]
rownames(df) <- rownames(df)  # 保持 SYMBOL 作为行名
message("After dedup by EntrezID: ", nrow(df), " genes remain.")

# 4.1.5） 取前 50
topN <- 50
top_degs <- head(df[order(df$p_val_adj), ], topN)
candidate_genes_auto <- rownames(top_degs)
message("最终 top ", length(candidate_genes_auto), " genes: ", paste(candidate_genes_auto, collapse=", "))




# Step 5: Pathway Enrichment Analysis (KEGG & GO BP)
entrez_ids <- mapIds(org.Hs.eg.db,
                     keys=candidate_genes_auto,
                     column="ENTREZID", keytype="SYMBOL",
                     multiVals="first") %>% na.omit()
kegg_results <- enrichKEGG(
  gene         = entrez_ids,
  organism     = 'hsa',
  pAdjustMethod= 'BH',
  pvalueCutoff = 0.1,    # 放宽阈值以确保有结果
  minGSSize    = 1
)
go_results   <- enrichGO(
  gene         = entrez_ids,
  OrgDb        = org.Hs.eg.db,
  keyType      = 'ENTREZID',
  ont          = 'BP',
  pAdjustMethod= 'BH',
  pvalueCutoff = 0.05
)

# Step 6: Extract Expression Data for Top Genes
gene_expr    <- GetAssayData(seurat_obj, assay="RNA", slot="data")[candidate_genes_auto, ]
expr_df_full <- as.data.frame(t(gene_expr))
expr_df_full$PD_flag <- seurat_obj@meta.data$PD_flag

# Step 7: Build a Random Forest Model to Predict PD Status (ntree = 1000)
set.seed(1234)
train_i     <- createDataPartition(expr_df_full$PD_flag, p=0.8, list=FALSE)
train_data  <- expr_df_full[train_i, ]
test_data   <- expr_df_full[-train_i, ]
rf_model     <- randomForest(
  PD_flag ~ .,
  data       = train_data,
  importance = TRUE,
  ntree      = 1000
)
saveRDS(rf_model, file = "rf_model_top50genes_ntree1000.rds")
message("RF model trained with ntree = 1000 and saved.")

##### 以上到 Step 7 完全不动！下面从 Step 8 开始做所有可视化 #####
rf_model <- readRDS("rf_model_top50genes_ntree1000.rds")

##### —— 更新 Step 8：Top20 Importance 渐变条形（按实际值映射渐变 & 增大左侧注释文字） —— #####

# 8.1) 计算 Top20 基因
imp_df <- as.data.frame(randomForest::importance(rf_model))
imp_df$Variable   <- rownames(imp_df)
imp_df$avg_log2FC <- top_degs[imp_df$Variable, "avg_log2FC"]
top20 <- imp_df %>%
  arrange(desc(MeanDecreaseGini)) %>%
  slice_head(n = 20)

# 8.2) 准备渐变色盘 & 全局最大值
n_seg       <- 200
grad_cols   <- colorRampPalette(c(
  "#6A3D9A","#CAB2D6","#A6CEE3","#1F78B4",
  "#33A02C","#B2DF8A","#FDBF6F","#FF7F00",
  "#FB9A99","#E31A1C"
))(n_seg)
max_gini    <- max(top20$MeanDecreaseGini)

# 8.3) 构造分段数据：每行分 200 段，只画 <= 实际值的部分
bar_df <- do.call(rbind, lapply(seq_len(nrow(top20)), function(i) {
  v   <- top20$MeanDecreaseGini[i]
  br  <- seq(0, max_gini, length.out = n_seg + 1)
  df  <- data.frame(
    Variable = top20$Variable[i],
    xmin     = head(br, -1),
    xmax     = tail(br, -1),
    ymid     = nrow(top20) - i + 1,
    idx      = seq_len(n_seg)
  )
  df <- df %>% 
    filter(xmax <= v) %>% 
    mutate(fill_color = grad_cols[idx])
  df
}))

# 8.4) 绘图：用 geom_rect，文字全黑，左侧标签文字放大到 14pt
p8 <- ggplot(bar_df, aes(xmin = xmin, xmax = xmax, 
                         ymin = ymid - 0.4, ymax = ymid + 0.4, 
                         fill = fill_color)) +
  geom_rect(color = NA) +
  scale_fill_identity() +
  scale_y_continuous(
    breaks = seq_len(nrow(top20)), 
    labels = rev(top20$Variable), 
    expand = expansion(add = 0.5)
  ) +
  labs(
    title = "Top 20 Genes: RF Importance (ntree=1000)",
    x     = "MeanDecreaseGini",
    y     = NULL
  ) +
  theme_minimal(base_size = 8) +
  theme(
    text               = element_text(color = "black", size = 22),
    axis.text.y        = element_text(color = "black", size = 22),
    axis.text.x        = element_text(color = "black", size = 22),
    axis.title.x       = element_text(color = "black", size = 22),
    plot.title         = element_text(color = "black", size = 35, hjust = 0.5),
    panel.grid.major.y = element_blank()
  )

ggsave("Step8_Importance_Gradient_Updated_ntree1000.png",
       p8, width = 12, height = 10, dpi = 300)
message("✔ Updated Step 8 complete with ntree=1000 importance gradient.")


############################################
# Step 9b: 导出全基因表 & 干净火山图（无标签，保留所有点）
############################################

# 1. 加载必要包
library(ggplot2)
library(dplyr)
library(pROC)

# 2. 读取差异表达结果
degs <- readRDS("degs_all.rds")

# 3. 构建 volcano_df 并排序
volcano_df <- data.frame(
  gene    = rownames(degs),
  log2FC  = degs$avg_log2FC,
  p_adj   = degs$p_val_adj,
  stringsAsFactors = FALSE
)
# 防止 p_adj==0 导致 -log10(0)
min_non0 <- min(volcano_df$p_adj[volcano_df$p_adj>0], na.rm=TRUE)
volcano_df$p_adj[volcano_df$p_adj==0] <- min_non0

# 计算 -log10(P)
volcano_df <- volcano_df %>%
  mutate(
    negLogP = -log10(p_adj),
    sign    = case_when(
      p_adj < 0.01 & log2FC >  1 ~ "Up",
      p_adj < 0.01 & log2FC < -1 ~ "Down",
      TRUE                        ~ "NS"
    ) %>% factor(levels=c("Up","Down","NS"))
  )

# 按 log2FC 从大到小排序后导出全列表
volcano_df <- volcano_df[order(-volcano_df$log2FC), ]
write.csv(
  volcano_df[, c("gene","log2FC","p_adj")],
  file      = "volcano_all_genes.csv",
  row.names = FALSE,
  quote     = FALSE
)
message("✔ 全基因列表已写入 volcano_all_genes.csv （按 log2FC 降序）")

# 4. 绘制干净火山图，保留所有点且不截断
maxY <- max(volcano_df$negLogP, na.rm=TRUE)
p_volcano_clean <- ggplot(volcano_df, aes(x=log2FC, y=negLogP, color=sign)) +
  geom_point(size=1.5, alpha=0.6) +
  scale_color_manual(values=c(Up="firebrick", Down="dodgerblue", NS="grey70")) +
  geom_vline(xintercept=c(-1,1), linetype="dashed") +
  geom_hline(yintercept=-log10(0.01), linetype="dashed") +
  scale_y_continuous(limits=c(0, maxY*1.05), expand=expansion(mult=c(0,0))) +
  theme_minimal(base_size=12) +
  labs(
    title="Volcano Plot: PD vs Control",
    x="Log2 Fold Change",
    y="-Log10(adj P-value)"
  ) +
  theme(legend.position="none")

ggsave(
  "Integrated_Step9_Volcano.png",
  p_volcano_clean,
  width=6, height=5, dpi=300, bg="white"
)
message("✔ 火山图已保存为 Integrated_Step9_Volcano.png")


##### —— Step 10: Top50 DEG Heatmap (双区分 Control vs PD + 彩虹渐变) —— #####
set.seed(42)
cells_sub <- sample(colnames(gene_expr), 500)
mat_sub   <- gene_expr[, cells_sub]
# Z-score
mat_z <- t(scale(t(mat_sub)))

# 彩虹 200 段
hm_cols <- colorRampPalette(c( "dodgerblue","#FDBF6F","firebrick"))(200)

# Annotation
ha <- HeatmapAnnotation(
  PD_flag = seurat_obj@meta.data$PD_flag[cells_sub],
  col = list(PD_flag = c(Control="dodgerblue", PD="firebrick"))
)

png("Integrated_Step10_Heatmap_Top50DEGs.png", width=800, height=1000, res=150, bg="white")
draw(
  Heatmap(
    mat_z,
    name            = "Z-score",
    col             = hm_cols,
    cluster_rows    = TRUE,
    cluster_columns = TRUE,
    column_split    = seurat_obj@meta.data$PD_flag[cells_sub],
    top_annotation  = ha,
    show_row_names     = TRUE,
    show_column_names  = FALSE,
    row_names_gp       = gpar(fontsize=6)
  ),
  heatmap_legend_side    = "right",
  annotation_legend_side = "right"
)
dev.off()
message("✔ Step 10 完成。")

##### —— Step 11: ROC 曲线（渐变线 + 透明背景） —— #####
# 如果还没有计算 roc_obj，就先计算
if (!exists("roc_obj")) {
  # 将 PD_flag 转为数值
  test_data$PD_numeric <- ifelse(test_data$PD_flag == "PD", 1, 0)
  # 预测概率
  rf_probs <- predict(rf_model, newdata = test_data, type = "prob")[, "PD"]
  # 生成 roc 对象
  roc_obj <- pROC::roc(response = test_data$PD_numeric, predictor = rf_probs)
}

# 构建 ROC 数据框
roc_df <- data.frame(
  fpr = 1 - roc_obj$specificities,
  tpr =     roc_obj$sensitivities
)

# 给每个点添加索引（用于渐变映射）
roc_df$idx <- seq_len(nrow(roc_df))

# 准备渐变色盘
pal <- colorRampPalette(c(
  "#6A3D9A","#CAB2D6","#A6CEE3","#1F78B4",
  "#33A02C","#B2DF8A","#FDBF6F","#FF7F00",
  "#FB9A99","#E31A1C"
))(nrow(roc_df))

# 绘制渐变 ROC 曲线（由紫→红）
p11 <- ggplot(roc_df, aes(x = fpr, y = tpr, color = idx)) +
  geom_path(size = 1) +
  scale_color_gradientn(colors = rev(pal), guide = "none") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  coord_fixed() +
  theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background  = element_rect(fill = "transparent", color = NA)
  ) +
  labs(
    title = sprintf("ROC Curve (AUC = %.3f)", roc_obj$auc),
    x     = "False Positive Rate",
    y     = "True Positive Rate"
  )

# 保存文件
ggsave("Integrated_Step11_ROC_Gradient.png",
       p11, width = 5, height = 5, dpi = 300, bg = "transparent")
message("✔ Step 11 已更新为从紫→红的渐变线并保存为 Integrated_Step11_ROC_Gradient.png")


##### —— Step 12: GSVA 通路活性热图 —— #####
if (exists("gsva_scores")) {
  set.seed(123)
  pw_sel   <- sample(rownames(gsva_scores), 20)
  cell_sel <- sample(colnames(gsva_scores), 100)
  p12 <- pheatmap(
    gsva_scores[pw_sel, cell_sel],
    scale       = "row",
    color       = colorRampPalette(c(  "#6A3D9A","#CAB2D6","#A6CEE3","#1F78B4",
                                       "#33A02C","#B2DF8A","#FDBF6F","#FF7F00",
                                       "#FB9A99","#E31A1C"))(200),
    show_colnames = FALSE,
    show_rownames = TRUE,
    fontsize_row  = 6,
    main         = "GSVA Pathway Activity"
  )
  # pheatmap 直接输出到文件
  png("Integrated_Step12_GSVA_Heatmap.png", width=800, height=800, res=150, bg="white")
  print(p12)
  dev.off()
  message("✔ Step 12 完成。")
} else {
  warning("未检测到 gsva_scores，已跳过 Step 12。")
}






# ====================================================================
# x.查看自噬相关基因
# ====================================================================
suppressPackageStartupMessages({
  library(KEGGREST)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(biomaRt)
  library(dplyr)
  library(Seurat)       # 用于表达矩阵
  library(STRINGdb)     # 若未安装，请先 BiocManager::install("STRINGdb")
})

# ====================================================================
# 1. SYMBOL → Entrez ID
# ====================================================================
candidate_genes <- c(
  "JUND","NME2","TNFAIP3","SEPTIN7","DNAJB1","BRD2","SELENOK","KRT14",
  "GABARAP","UBE2S","FOSB","NR4A1","MICOS10","CCNL1","GNAS","IER5",
  "NR4A2","MCL1","ELOB","SELENOM","PPP1R10","TLE5","IFRD1","DUSP5",
  "KDM6B","PPP1R15A","IER3","YPEL5","ADIRF","GADD45B","SELENOH","HERPUD1",
  "ELOC","RTRAF","SEPTIN2","RBIS","SEM1","GLS","SERTAD1","SLC3A2",
  "INTS6","MIDN","XBP1","RSRP1","TRAPPC5","MRPS24","SELENOF","KLF10",
  "SFPQ","NFKBIZ"
)
cand_entrez <- mapIds(
  org.Hs.eg.db,
  keys      = candidate_genes,
  column    = "ENTREZID",
  keytype   = "SYMBOL",
  multiVals = "first"
) %>% na.omit() %>% as.character()

# ====================================================================
# 2. 自噬 (GO:0006914) 通路基因 & 重叠
# ====================================================================
# 从 org.Hs.eg.db 抽取 GO:0006914（autophagy）所有 Entrez ID
go2eg <- as.list(org.Hs.egGO2ALLEGS)
aut_entrez_all <- go2eg[["GO:0006914"]]

# 计算交集
aut_overlap <- intersect(cand_entrez, aut_entrez_all)
aut_overlap_sym <- mapIds(
  org.Hs.eg.db,
  keys    = aut_overlap,
  column  = "SYMBOL",
  keytype = "ENTREZID",
  multiVals="first"
)

message("自噬通路中与候选基因重叠的 SYMBOL：")
print(aut_overlap_sym)

# ====================================================================
# 3. ZFP36 在 STRINGdb 中的一级互作 & 重叠
# ====================================================================
sdb <- STRINGdb$new(
  species      = 9606,
  score_threshold = 400,
  input_directory = ""
)

# 把 ZFP36 和候选基因都 map 到 STRING
to_map <- data.frame(gene = c("ZFP36", candidate_genes), stringsAsFactors = FALSE)
mapped <- sdb$map(to_map, "gene", removeUnmappedRows=TRUE)
# 找 ZFP36 在 STRING_id 列中的行
zid <- mapped$STRING_id[mapped$gene=="ZFP36"]

# 拿出它的一级互作 partner
ints <- sdb$get_interactions(zid)
partners <- unique(ints$to)  # STRING_id of partners

# 把 partners 转回 SYMBOL
partners_sym <- mapped$gene[match(partners, mapped$STRING_id)]

# 与候选基因集取交集
zfp36_overlap <- intersect(partners_sym, candidate_genes)
message("与 ZFP36 直接互作且在候选列表中的基因：")
print(zfp36_overlap)

# ====================================================================
# 4. Seurat 表达相关性（ZFP36 vs Top50）
# ====================================================================
# 假定你的 Seurat 对象叫 seurat_obj，数据在 DefaultAssay(seurat_obj) 下
expr_mat <- GetAssayData(seurat_obj, assay="RNA", slot="data")

# 确保 ZFP36 在里面
if (!"ZFP36" %in% rownames(expr_mat)) stop("seurat_obj 中无 ZFP36 表达")

# 取出 ZFP36 向量
zfp_vec <- as.numeric(expr_mat["ZFP36", ])

# 对每个候选基因算 Pearson 相关
cors <- sapply(candidate_genes, function(g){
  if (g %in% rownames(expr_mat)) {
    return(cor(zfp_vec, as.numeric(expr_mat[g, ]), method="pearson"))
  } else {
    return(NA_real_)
  }
})
cor_df <- data.frame(
  gene = candidate_genes,
  pearson_r = cors
) %>% arrange(desc(abs(pearson_r)))

message("ZFP36 与候选基因的表达 Pearson 相关系数（按绝对值排序）：")
print(cor_df)

# ====================================================================
# 5. 整合结果输出
# ====================================================================
list(
  autophagy_overlap = aut_overlap_sym,
  zfp36_overlap     = zfp36_overlap,
  cor_df            = cor_df
)


# ====================================================================
# y.基于 Top20 重做模型 & ROC
# ====================================================================

# ———— 基于 Top20 重做模型 & ROC ————

library(randomForest)
library(caret)
library(pROC)

# 1. 定义 Top20 基因向量（跟你之前从 importance 排序出来的完全一致）
top20_genes <- top20$Variable

# 2. 从 expr_df_full（cells × all50genes + PD_flag）抽出 Top20
expr_top20 <- expr_df_full[, c(top20_genes, "PD_flag")]

# 3. 划分训练集/测试集
set.seed(1234)
train_i20    <- createDataPartition(expr_top20$PD_flag, p = 0.8, list = FALSE)
train_data20 <- expr_top20[train_i20, ]
test_data20  <- expr_top20[-train_i20, ]

# 4. 用 Top20 基因训练随机森林
rf20 <- randomForest(
  PD_flag ~ ., 
  data       = train_data20, 
  importance = TRUE, 
  ntree      = 1000    # 或 500，都可以
)

# 5. 在测试集上预测概率并画 ROC
probs20 <- predict(rf20, newdata = test_data20, type = "prob")[, "PD"]
roc20   <- roc(response = ifelse(test_data20$PD_flag == "PD", 1, 0),
               predictor = probs20)

# 6. 输出 AUC
cat("Top20 基因模型 ROC AUC =", round(roc20$auc, 3), "\n")

# 7. 绘制 ROC 曲线
roc_df20 <- data.frame(
  fpr = 1 - roc20$specificities,
  tpr =     roc20$sensitivities
)
roc_df20$idx <- seq_len(nrow(roc_df20))
pal20 <- colorRampPalette(c("#6A3D9A","#CAB2D6","#A6CEE3","#1F78B4",
                            "#33A02C","#B2DF8A","#FDBF6F","#FF7F00",
                            "#FB9A99","#E31A1C"))(nrow(roc_df20))

p20 <- ggplot(roc_df20, aes(x = fpr, y = tpr, color = idx)) +
  geom_path(linewidth = 1) +
  scale_color_gradientn(colors = rev(pal20), guide = "none") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  coord_fixed() +
  theme_minimal(base_size = 14) +
  labs(title = sprintf("Top20 ROC Curve (AUC = %.3f)", roc20$auc),
       x = "False Positive Rate", y = "True Positive Rate")

# 8. 保存图
ggsave("ROC_Top20_Genes.png", p20, width = 5, height = 5, dpi = 300)
