###############################################################################
# 上皮细胞轨迹分析 —— 分为 4 部分：
# 1. 提取上皮细胞（Basal/Mucosal/Barrier），重新聚类（参数与 T 细胞一致）
# 2. 自动注释：根据预定义 marker 集合自动为各聚类分配注释
#    预定义：
#      "Basal_epithelial_cell"   = list(markers = toupper(c("KRT5", "TP63", "KRT14", "ITGA6", "COL17A1")), req = EPITHELIAL_THRESHOLD)
#      "Barrier_epithelial_cell" = list(markers = toupper(c("KRT1", "KRT10", "DSG1", "DSC1", "FLG")), req = DEFAULT_THRESHOLD)
#      "Mucosal_epithelial_cell" = list(markers = toupper(c("KRT4", "KRT13", "KRT19", "EPCAM", "CDH1")), req = EPITHELIAL_THRESHOLD)
#    其中：EPITHELIAL_THRESHOLD <- 3, DEFAULT_THRESHOLD <- 3 （这里采用与 T 细胞策略一致的阈值）
# 3. 细胞组成可视化与统计检验（仅保留目标上皮类型）
# 4. 伪时序分析（Monocle3），以 Basal_epithelial_cell 作为根
#
# 所有输出文件名均以 "Integrated_Epi_" 开头。
###############################################################################

# ============================
# PART 1: 读取整合对象并提取上皮细胞
# ============================
rm(list = ls())
gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)
library(tidyr)

combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
DefaultAssay(combined_obj) <- "RNA"
cat("[Info] 整合对象细胞数：", ncol(combined_obj), "\n")

# 筛选上皮细胞：包括 Basal_epithelial_cell, Mucosal_epithelial_cell, Barrier_epithelial_cell, Inflammatory_epithelial_cell
epi_types <- c("Basal_epithelial_cell", "Mucosal_epithelial_cell", "Barrier_epithelial_cell", "Inflammatory_epithelial_cell")
epi_obj <- subset(combined_obj, subset = celltype %in% epi_types)
cat("[Info] 提取上皮细胞数：", ncol(epi_obj), "\n")

# ============================
# PART 2: 上皮细胞重新聚类与自动注释
# ============================
# 2.1 重新聚类（使用 dims 1:20, resolution = 1）
epi_obj <- NormalizeData(epi_obj)
epi_obj <- FindVariableFeatures(epi_obj, selection.method = "vst", nfeatures = 2000)
epi_obj <- ScaleData(epi_obj)
epi_obj <- RunPCA(epi_obj, features = VariableFeatures(epi_obj))
ElbowPlot(epi_obj, ndims = 20)  # 检查主成分数量
dims_use <- 1:20

epi_obj <- FindNeighbors(epi_obj, dims = dims_use)
epi_obj <- FindClusters(epi_obj, resolution = 1)
epi_obj <- RunUMAP(epi_obj, dims = dims_use)
epi_obj$Epi_cluster <- Idents(epi_obj)
cat("[Info] 上皮细胞重新聚类完成，聚类数：\n")
print(table(epi_obj$Epi_cluster))

# 2.2 自动注释：计算每个聚类的 Marker 并自动匹配预定义 marker 集合
Idents(epi_obj) <- epi_obj$Epi_cluster
markers_epi <- FindAllMarkers(
  epi_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
write.csv(markers_epi, "Integrated_Epi_cluster_Marker_Genes.csv", row.names = FALSE)
cat("[Info] Marker 基因已保存为 Integrated_Epi_cluster_Marker_Genes.csv\n")

# 预定义 marker 集合（全部转换为大写）
DEFAULT_THRESHOLD <- 3
EPITHELIAL_THRESHOLD <- 3
marker_list <- list(
  "Adipocyte" = list(
    markers = toupper(c("PPARG", "ADIPOQ", "FABP4", "CEBPA", "PLIN1")),
    req = DEFAULT_THRESHOLD
  ),
  "Basal_epithelial_cell" = list(
    markers = toupper(c("KRT5", "TP63", "KRT14", "ITGA6", "COL17A1")),
    req = EPITHELIAL_THRESHOLD
  ),
  "Barrier_epithelial_cell" = list(
    markers = toupper(c("KRT1", "KRT10", "DSG1", "DSC1", "FLG")),
    req = DEFAULT_THRESHOLD
  ),
  "Mucosal_epithelial_cell" = list(
    markers = toupper(c("KRT4", "KRT13", "KRT19", "EPCAM", "CDH1")),
    req = EPITHELIAL_THRESHOLD
  ),
  "Cytotoxic_T_cell" = list(
    markers = toupper(c("CD8A", "CD8B", "GZMB", "PRF1", "IFNG")),
    req = DEFAULT_THRESHOLD
  ),
  "Helper_T_cell" = list(
    markers = toupper(c("CD4", "IL7R", "CCR7", "TCF7", "CD3D")),
    req = DEFAULT_THRESHOLD
  ),
  "Gamma_delta_T_cell" = list(
    markers = toupper(c("TRDV1", "TRGV9", "CD3G", "TRDC", "TRDV2")),
    req = DEFAULT_THRESHOLD
  ),
  "Natural_killer_cell" = list(
    markers = toupper(c("NKG7", "KLRD1", "GNLY", "NCAM1", "KIR2DL1", "KIR2DL3", "KIR3DL1", "FCGR3A")),
    req = 3
  ),
  "Dendritic_cell" = list(
    markers = toupper(c("ITGAX", "CD1C", "CLEC9A", "FCER1A", "CD86")),
    req = DEFAULT_THRESHOLD
  ),
  "Endothelial_progenitor_cell" = list(
    markers = toupper(c("CD34", "KDR", "PROM1", "VEGFR2", "TEK")),
    req = DEFAULT_THRESHOLD
  ),
  "Erythroid_cell" = list(
    markers = toupper(c("HBA1", "HBA2", "HBB", "GYPA", "ALAS2", "KLF1")),
    req = DEFAULT_THRESHOLD
  ),
  "Gingival_fibroblast" = list(
    markers = toupper(c("COL1A1", "DCN", "THY1", "PDGFRA", "VIM")),
    req = DEFAULT_THRESHOLD
  ),
  "Myofibroblast" = list(
    markers = toupper(c("ACTA2", "TAGLN", "MYH11", "MYLK", "MYL9")),
    req = DEFAULT_THRESHOLD
  ),
  "Inflammatory_fibroblast" = list(
    markers = toupper(c("IL6", "CCL2", "CXCL12", "PTGS2", "TNFAIP6", "IL1B", "MMP3")),
    req = DEFAULT_THRESHOLD
  ),
  "Proliferating_fibroblast" = list(
    markers = toupper(c("MKI67", "TOP2A", "CDC20", "CCNB2")),
    req = DEFAULT_THRESHOLD
  ),
  "Periosteal_fibroblast" = list(
    markers = toupper(c("RUNX2", "SPP1", "BGLAP", "ALPL", "COL1A1")),
    req = DEFAULT_THRESHOLD
  ),
  "Stem_like_fibroblast" = list(
    markers = toupper(c("NT5E", "ENG", "THY1", "PROM1", "VCAM1")),
    req = DEFAULT_THRESHOLD
  ),
  "Hematopoietic_stem_and_progenitor_cell" = list(
    markers = toupper(c("CD34", "KIT", "PROM1", "GATA2", "RUNX1")),
    req = DEFAULT_THRESHOLD
  ),
  "Inflammatory_epithelial_cell" = list(
    markers = toupper(c("IL1B", "TNF", "SAA1", "MMP9", "CXCL8")),
    req = DEFAULT_THRESHOLD
  ),
  "Langerhans_cell" = list(
    markers = toupper(c("CD1A", "LANGERIN", "HLA-DR", "CD207", "CD86")),
    req = DEFAULT_THRESHOLD
  ),
  "Lymphatic_endothelial_cell" = list(
    markers = toupper(c("PROX1", "PDPN", "LYVE1", "FOXC2", "VEGFR3")),
    req = DEFAULT_THRESHOLD
  ),
  "Macrophage" = list(
    markers = toupper(c("CD68", "CD163", "MRC1", "CSF1R", "ITGAM")),
    req = DEFAULT_THRESHOLD
  ),
  "Mast_cell" = list(
    markers = toupper(c("TPSAB1", "KIT", "CPA3", "MS4A2", "FCER1A")),
    req = DEFAULT_THRESHOLD
  ),
  "Melanocyte" = list(
    markers = toupper(c("MITF", "MLANA", "PMEL", "TYR", "DCT")),
    req = DEFAULT_THRESHOLD
  ),
  "Memory_B_cell" = list(
    markers = toupper(c("CD27","MS4A1","CD79A","IGHG1")),
    req = DEFAULT_THRESHOLD
  ),
  "Merkel_cell" = list(
    markers = toupper(c("POU4F3", "KRT20", "CHGA", "KCNQ4", "CALCA")),
    req = EPITHELIAL_THRESHOLD
  ),
  "Mesenchymal_stem_cell" = list(
    markers = toupper(c("NT5E", "ENG", "THY1", "CD105", "VIM")),
    req = DEFAULT_THRESHOLD
  ),
  "Monocyte" = list(
    markers = toupper(c("CD14", "LYZ", "FCGR3A", "CCR2", "CD16")),
    req = DEFAULT_THRESHOLD
  ),
  "Naive_B_cell" = list(
    markers = toupper(c("IGHD","TCL1A","CD79A")),
    req = DEFAULT_THRESHOLD
  ),
  "Neutrophil" = list(
    markers = toupper(c("S100A8", "S100A9", "FCGR3B", "CXCR1", "CXCR2")),
    req = DEFAULT_THRESHOLD
  ),
  "Osteoblast" = list(
    markers = toupper(c("ALPL", "BGLAP", "SPP1", "RUNX2", "COL1A1")),
    req = DEFAULT_THRESHOLD
  ),
  "Pericyte" = list(
    markers = toupper(c("RGS5", "CSPG4", "MCAM", "NOTCH3")),
    req = DEFAULT_THRESHOLD
  ),
  "Plasma_cell" = list(
    markers = toupper(c("MZB1", "XBP1", "SDC1", "PRDM1", "JCHAIN")),
    req = DEFAULT_THRESHOLD
  ),
  "Regulatory_T_cell" = list(
    markers = toupper(c("FOXP3", "IL2RA", "CTLA4", "IKZF2", "CCR4")),
    req = DEFAULT_THRESHOLD
  ),
  "Schwann_cell" = list(
    markers = toupper(c("MPZ", "PRX", "EGR2", "SOX10", "PLP1")),
    req = DEFAULT_THRESHOLD
  ),
  "Vascular_endothelial_cell" = list(
    markers = toupper(c("PECAM1", "VWF", "CDH5", "CLDN5", "FLT1")),
    req = DEFAULT_THRESHOLD
  ),
  "Vascular_smooth_muscle_cell" = list(
    markers = toupper(c("ACTA2", "MYH11", "CNN1", "TAGLN", "DES")),
    req = DEFAULT_THRESHOLD
  )
)

# 计算每个聚类的 marker 列表（全部转换为大写）
markers_by_cluster <- markers_epi %>% 
  group_by(cluster) %>% 
  summarise(genes = list(unique(toupper(gene)))) %>% 
  as.data.frame()

# 对每个聚类进行匹配（仅用于生成自动注释）
cluster_ids <- sort(unique(epi_obj$Epi_cluster))
cluster_match <- lapply(cluster_ids, function(cid) {
  cluster_markers <- markers_by_cluster$genes[markers_by_cluster$cluster == cid][[1]]
  scores <- sapply(names(marker_list), function(celltype) {
    sum(marker_list[[celltype]]$markers %in% cluster_markers)
  })
  max_count <- max(scores)
  matched_types <- names(scores)[scores == max_count]
  label <- paste(matched_types, collapse = "/")
  return(label)
})
names(cluster_match) <- cluster_ids
cat("[Info] 每个聚类的自动匹配结果：\n")
print(cluster_match)

# =============================================
# 新增代码块：生成每个聚类的详细 marker 匹配情况
# =============================================
# 这里直接使用 marker_list（与自动注释一致）进行计算

compute_scores_all <- function(genes) {
  genes <- toupper(genes)  # 统一大小写
  scores <- sapply(names(marker_list), function(ct) {
    sum(genes %in% marker_list[[ct]]$markers)
  })
  reqs <- sapply(marker_list, function(x) x$req)
  eligible <- scores >= reqs  # 判断是否达到阈值
  list(scores = scores, eligible = eligible)
}

epi_cluster_detail <- markers_by_cluster %>%
  rowwise() %>%
  mutate(
    scores_list = list(compute_scores_all(genes)$scores),
    eligible_list = list(compute_scores_all(genes)$eligible)
  ) %>%
  ungroup() %>%
  select(-genes)  # 移除 genes 列，避免 list 类型数据

# 展开列表为独立列
epi_cluster_detail <- epi_cluster_detail %>%
  unnest_wider(scores_list, names_sep = "_score_") %>%
  unnest_wider(eligible_list, names_sep = "_eligible_")

# 保存详细信息到 CSV 文件，供后续人工判断
write.csv(epi_cluster_detail, "Integrated_Epi_Cluster_Marker_Detail.csv", row.names = FALSE)
cat("[Info] 细胞聚类详细 marker 匹配情况已保存到 Integrated_Epi_Cluster_Marker_Detail.csv\n")

# 获取 Epi_cluster 的唯一值（字符串形式）
unique_clusters <- unique(as.character(epi_obj$Epi_cluster))

# 对每个细胞，根据其聚类赋值自动注释（若聚类未匹配则返回 "Unclassified"）
auto_anno <- sapply(as.character(epi_obj$Epi_cluster), function(x) {
  if (x %in% names(cluster_match)) {
    cluster_match[[x]]
  } else {
    "Unclassified"
  }
})
auto_anno_vector <- setNames(auto_anno, colnames(epi_obj))
epi_obj <- AddMetaData(epi_obj, metadata = auto_anno_vector, col.name = "auto_annotation")
cat("[Info] 自动注释结果统计：\n")
print(table(epi_obj$auto_annotation, useNA = "ifany"))

# 保存自动注释后的对象
saveRDS(epi_obj, "Integrated_Epi_auto_annotated.rds")
cat("[Info] 自动注释后的 Seurat 对象已保存为 Integrated_Epi_auto_annotated.rds\n")

# 2.3 手动注释示例（示例代码，仅供参考，不覆盖实战对象）
manual_annotation <- c(
  "0"  = "Mucosal_epithelial_cell",
  "1"  = "Basal_epithelial_cell",
  "2"  = "Basal_epithelial_cell",
  "3"  = "Basal_epithelial_cell",
  "4"  = "Basal_epithelial_cell",
  "5"  = "Basal_epithelial_cell",
  "6"  = "Mucosal_epithelial_cell",
  "7"  = "Barrier_epithelial_cell",
  "8"  = "Doublets", #
  "9"  = "Basal_epithelial_cell",
  "10" = "Basal_epithelial_cell",
  "11" = "Inflammatory_epithelial_cell",
  "12" = "Mucosal_epithelial_cell", #
  "13" = "Inflammatory_epithelial_cell", #
  "14" = "Mucosal_epithelial_cell",
  "15" = "Proliferating_fibroblast",
  "16" = "Barrier_epithelial_cell",
  "17" = "Helper_T_cell",
  "18" = "Erythroid_cell",
  "19" = "Vascular_endothelial_cell",
  "20" = "Melanocyte"
)
manual_anno_manual <- manual_annotation[ as.character(epi_obj$Epi_cluster) ]
names(manual_anno_manual) <- colnames(epi_obj)

epi_obj <- AddMetaData(epi_obj, metadata = manual_anno_manual, col.name = "manual_annotation_manual")
cat("[Info] 手动注释结果已保存到 'manual_annotation_manual'，请检查：\n")
print(table(epi_obj$manual_annotation_manual, useNA = "ifany"))

saveRDS(epi_obj, "Integrated_Epi_reclustered_manual_annotated.rds")
cat("[Info] 手动注释后的上皮细胞对象已保存为 Integrated_Epi_reclustered_manual_annotated.rds\n")

# ============================
# PART 3: 细胞组成可视化与统计检验
# ============================

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")
library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)

epi_obj <- readRDS("Integrated_Epi_reclustered_manual_annotated.rds")
cat("[Info] 对象细胞数：", ncol(epi_obj), "\n")
cat("[Info] 自动注释 'manual_annotation' 分布：\n")
print(table(epi_obj@meta.data$manual_annotation_manual, useNA = "ifany"))

target_epi <- c("Basal_epithelial_cell", "Mucosal_epithelial_cell", "Barrier_epithelial_cell", "Inflammatory_epithelial_cell")
epi_obj_sub <- subset(epi_obj, subset = manual_annotation_manual %in% target_epi)
cat("[Info] 筛选后细胞数：", ncol(epi_obj_sub), "\n")

df_sub <- epi_obj_sub@meta.data
if (!is.factor(df_sub$manual_annotation_manual)) {
  df_sub$manual_annotation_manual <- factor(df_sub$manual_annotation_manual, levels = target_epi)
}
# 去除没有手动注释（NA）的细胞
df_sub <- df_sub[!is.na(df_sub$manual_annotation_manual), ]

summary_by_group <- df_sub %>%
  group_by(group, manual_annotation_manual) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(Percentage = round(Count/sum(Count)*100, 1))

cat("\n[Info] 各组上皮细胞组成统计：\n")
print(summary_by_group, n = Inf)

my_colors <- c(
  "Basal_epithelial_cell" =  "#AECDE1",
  "Mucosal_epithelial_cell" = "#6B9CC5",
  "Barrier_epithelial_cell" = "#1F78B4",
  "Inflammatory_epithelial_cell" = "#556D7F"
)
p_bar <- ggplot(summary_by_group, aes(x = group, y = Count, fill = manual_annotation_manual)) +
  geom_bar(stat = "identity", position = "fill", width = 0.8) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = my_colors) +
  theme_minimal(base_size = 16) +
  labs(title = "Epithelial Cell Composition (Manual Annotation)",
       x = "Group", y = "Percentage", fill = "Epi Cell Type") +
  theme(plot.background = element_rect(fill = "transparent", color = NA))

ggsave("Integrated_Epi_Composition_StackedBar.png", p_bar, width = 6.5, height = 5, dpi = 300, bg = "transparent")
cat("[Info] 堆叠条形图已生成: Integrated_Epi_Composition_StackedBar.png\n")


tab <- table(df_sub$group, df_sub$manual_annotation_manual)
chisq_res <- chisq.test(tab)
cat("\n[整体卡方检验] p.value:", chisq_res$p.value, "\n")
sink("Integrated_Epi_ChiSquare_Test.txt")
print(chisq_res)
sink()

unique_types <- unique(df_sub$manual_annotation_manual)
fisher_results <- data.frame(Cell_Type = character(), p.value = numeric(), odds_ratio = numeric(), stringsAsFactors = FALSE)
group_vec <- as.character(df_sub$group)
ctrl_total <- sum(group_vec == "Control")
pd_total <- sum(group_vec == "PD")
for(tp in unique_types) {
  ctrl_count <- sum(group_vec == "Control" & df_sub$manual_annotation_manual == tp)
  pd_count <- sum(group_vec == "PD" & df_sub$manual_annotation_manual == tp)
  mat <- matrix(c(ctrl_count, ctrl_total - ctrl_count,
                  pd_count, pd_total - pd_count), nrow = 2, byrow = TRUE)
  ft <- fisher.test(mat)
  fisher_results <- rbind(fisher_results, data.frame(Cell_Type = tp, p.value = ft$p.value, odds_ratio = ft$estimate))
}
fisher_results$adj.p.value <- p.adjust(fisher_results$p.value, method = "fdr")
fisher_results <- fisher_results[order(fisher_results$p.value), ]
cat("\n[Fisher 检验结果]:\n")
print(fisher_results)
write.csv(fisher_results, "Integrated_Epi_FisherTest.csv", row.names = FALSE)
cat("[Info] Fisher 检验结果已保存: Integrated_Epi_FisherTest.csv\n")

# ============================
# PART 4: 伪时序分析（Monocle3）
# ============================

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")
options(expressions = 5e5)
suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(ggplot2)
  library(dplyr)
  library(ComplexHeatmap)
  library(circlize)
  library(ggsci)
  library(mgcv)
  library(magick)
})

cat("\n=== [Basal_epithelial_cell as Root] 上皮细胞伪时序分析开始 ===\n")

# A) 读取注释后的上皮细胞对象
epi_obj_all <- readRDS("Integrated_Epi_reclustered_manual_annotated.rds")
epi_obj_sub <- subset(epi_obj_all, subset = manual_annotation_manual %in% c("Basal_epithelial_cell", "Mucosal_epithelial_cell", "Barrier_epithelial_cell", "Inflammatory_epithelial_cell"))
cat("[Info] 只保留Basal/Mucosal/Barrier细胞后数量：", ncol(epi_obj_sub), "\n")

# B) 构建 Monocle3 CDS 对象
epi_obj_sub@meta.data$celltype <- epi_obj_sub@meta.data$manual_annotation_manual
DefaultAssay(epi_obj_sub) <- "RNA"
data_mat <- GetAssayData(epi_obj_sub, assay = "RNA", layer = "counts")
cell_metadata <- epi_obj_sub@meta.data
gene_annotation <- data.frame(
  gene_short_name = rownames(data_mat),
  row.names = rownames(data_mat)
)
cds_epi <- new_cell_data_set(
  expression_data = data_mat,
  cell_metadata = epi_obj_sub@meta.data,
  gene_metadata = gene_annotation
)

# C) 预处理、降维、聚类和 learn_graph
cds_epi <- preprocess_cds(cds_epi, num_dim = 20)
cds_epi <- reduce_dimension(cds_epi, reduction_method = "UMAP")
cds_epi <- cluster_cells(cds_epi)
cds_epi <- learn_graph(cds_epi)
cat("[Info] learn_graph 完成。\n")

# D) 指定 Root = Basal_epithelial_cell
basal_cells <- rownames(colData(cds_epi))[ colData(cds_epi)$celltype == "Basal_epithelial_cell" ]
if(length(basal_cells) > 0){
  cds_epi <- order_cells(cds_epi, root_cells = basal_cells)
  cat("[Info] Root 设为 Basal_epithelial_cell, 数量:", length(basal_cells), "\n")
} else {
  cat("[Warn] 未检测到 Basal_epithelial_cell, 自动指定 root.\n")
  cds_epi <- order_cells(cds_epi)
}

# E) 绘制伪时序轨迹图
p_traj_ct <- plot_cells(
  cds_epi,
  color_cells_by = "celltype",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Trajectory: Epithelial (Basal_epithelial_cell Root) - by celltype") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1) +
  scale_color_manual(values = c(
    "Barrier_epithelial_cell"       = "#F3BE76",
    "Basal_epithelial_cell"         = "#6B8E23",
    "Mucosal_epithelial_cell"       = "#1F78B4",
    "Inflammatory_epithelial_cell"  = "#FB9A99"
  ))
ggsave("Integrated_Epi_Traj_Celltype.png", p_traj_ct, width = 9, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_Epi_Traj_Celltype.png\n")

p_traj_pt <- plot_cells(
  cds_epi,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Pseudotime: Epithelial (Basal_epithelial_cell Root)") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
ggsave("Integrated_Epi_Traj_Pseudotime.png", p_traj_pt, width = 8, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_Epi_Traj_Pseudotime.png\n")

p_traj_gp <- plot_cells(
  cds_epi,
  color_cells_by = "group",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Trajectory: Epithelial (Basal_epithelial_cell Root) - by group") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
ggsave("Integrated_Epi_Traj_Group.png", p_traj_gp, width = 7, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_Epi_Traj_Group.png\n")

# F) 分支差异基因分析及 fold_change 计算
if(!file.exists("Integrated_Epi_diff_test_res.rds")){
  diff_test_res <- graph_test(cds_epi, neighbor_graph = "principal_graph", cores = 4)
  saveRDS(diff_test_res, "Integrated_Epi_diff_test_res.rds")
  cat("[保存] Integrated_Epi_diff_test_res.rds\n")
} else {
  diff_test_res <- readRDS("Integrated_Epi_diff_test_res.rds")
  cat("[加载] Integrated_Epi_diff_test_res.rds\n")
}
cat("[Info] diff_test_res 维度:", dim(diff_test_res), "\n")
basal_cells <- rownames(colData(cds_epi))[ colData(cds_epi)$celltype == "Basal_epithelial_cell" ]
bg_cells <- rownames(colData(cds_epi))[ colData(cds_epi)$celltype %in% c("Mucosal_epithelial_cell", "Barrier_epithelial_cell", "Inflammatory_epithelial_cell") ]
cat("[Info] Basal细胞数:", length(basal_cells), ", 背景细胞数:", length(bg_cells), "\n")
basal_means <- rowMeans(assay(cds_epi, "counts")[, basal_cells, drop = FALSE] + 1)
bg_means <- rowMeans(assay(cds_epi, "counts")[, bg_cells, drop = FALSE] + 1)
fc_df <- data.frame(
  gene_short_name = rownames(assay(cds_epi, "counts")),
  mean_expr_basal = basal_means,
  mean_expr_bg = bg_means,
  fold_change = bg_means / basal_means,
  log2_fc = log2(bg_means / basal_means)
)
merged_table <- diff_test_res %>% dplyr::left_join(fc_df, by = "gene_short_name")
res_fc_sorted <- subset(merged_table, p_value < 1e-3)
res_fc_sorted <- res_fc_sorted[order(res_fc_sorted$fold_change, decreasing = TRUE), ]
cat("[Info] p<1e-3 =>", nrow(res_fc_sorted), "genes.\n")
topN <- min(50, nrow(res_fc_sorted))
strict_genes <- res_fc_sorted$gene_short_name[1:topN]
cat("[Info] 选取 top", topN, "基因 (背景 vs Basal) 用于可视化.\n")
write.csv(res_fc_sorted, "Integrated_Epi_TopGenes_Strict.csv", row.names = FALSE)
writeLines(strict_genes, "Integrated_Epi_TopGenes_Strict.txt")

# G) 伪时序热图：分bin + 均值平滑 + GAM 拟合
ptime_vec <- pseudotime(cds_epi)
finite_ptime <- ptime_vec[is.finite(ptime_vec)]
ptime_vec[!is.finite(ptime_vec)] <- max(finite_ptime, na.rm = TRUE)
df_cells <- data.frame(
  cell = colnames(cds_epi),
  group = colData(cds_epi)$group,
  ptime = ptime_vec,
  celltype = colData(cds_epi)$celltype,
  stringsAsFactors = FALSE
)
df_ctrl <- df_cells %>% filter(group == "Control") %>% arrange(ptime)
df_pd <- df_cells %>% filter(group == "PD") %>% arrange(ptime)
cat("Control组细胞数:", nrow(df_ctrl), "\n")
cat("PD组细胞数:", nrow(df_pd), "\n")
top_genes <- strict_genes[1:topN]
expr_mat <- assay(cds_epi, "counts")
expr_mat <- as.matrix(expr_mat)
expr_mat <- log2(expr_mat + 1)
valid_genes <- intersect(top_genes, rownames(expr_mat))
cat("[Info] 最终有效基因数量:", length(valid_genes), "\n")
expr_mat <- expr_mat[valid_genes, , drop = FALSE]

bin_avg_expr <- function(df_sub, expr_mat_sub, bin_num = 200, prefix = "C") {
  df_sub$ptime_bin <- ntile(df_sub$ptime, bin_num)
  tmp_df <- as.data.frame(t(expr_mat_sub))
  tmp_df$cell <- rownames(tmp_df)
  tmp_df <- tmp_df %>% inner_join(df_sub[, c("cell", "ptime_bin", "ptime", "celltype")], by = "cell")
  bin_avg <- tmp_df %>%
    group_by(ptime_bin) %>%
    summarise(across(all_of(valid_genes), mean), .groups = "drop") %>%
    tidyr::complete(ptime_bin = 1:bin_num,
                    fill = setNames(as.list(rep(NA_real_, length(valid_genes))), valid_genes)) %>%
    arrange(ptime_bin)
  bin_avg_mat <- as.data.frame(bin_avg)
  rownames(bin_avg_mat) <- bin_avg_mat$ptime_bin
  bin_avg_mat$ptime_bin <- NULL
  bin_avg_mat <- t(bin_avg_mat)
  colnames(bin_avg_mat) <- paste0(prefix, seq_len(ncol(bin_avg_mat)))
  
  bin_anno <- tmp_df %>%
    group_by(ptime_bin) %>%
    summarise(
      avg_ptime = mean(ptime),
      majority_ct = {
        ct_tab <- table(celltype)
        if(length(ct_tab)==0) "NoCell" else names(ct_tab)[which.max(ct_tab)]
      },
      .groups = "drop"
    ) %>%
    tidyr::complete(ptime_bin = 1:bin_num,
                    fill = list(avg_ptime = NA_real_, majority_ct = "NoCell")) %>%
    arrange(ptime_bin)
  
  return(list(
    mat = bin_avg_mat,
    anno = bin_anno
  ))
}

expr_mat_ctrl <- expr_mat[, df_ctrl$cell, drop = FALSE]
res_ctrl <- bin_avg_expr(df_ctrl, expr_mat_ctrl, bin_num = 200, prefix = "C")
expr_mat_pd <- expr_mat[, df_pd$cell, drop = FALSE]
res_pd <- bin_avg_expr(df_pd, expr_mat_pd, bin_num = 200, prefix = "P")
bin_avg_mat <- cbind(res_ctrl$mat, res_pd$mat)
anno_ctrl <- as.data.frame(res_ctrl$anno)
anno_pd <- as.data.frame(res_pd$anno)
rownames(anno_ctrl) <- paste0("C", anno_ctrl$ptime_bin)
rownames(anno_pd) <- paste0("P", anno_pd$ptime_bin)
anno_ctrl$ptime_bin <- NULL
anno_pd$ptime_bin <- NULL
anno_combined <- rbind(anno_ctrl, anno_pd)
anno_combined <- anno_combined[colnames(bin_avg_mat), ]
stopifnot(all(colnames(bin_avg_mat) == rownames(anno_combined)))

mat_scaled <- t(scale(t(bin_avg_mat)))
mat_scaled[is.na(mat_scaled)] <- 0
clip_val <- 3
mat_scaled[mat_scaled > clip_val] <- clip_val
mat_scaled[mat_scaled < -clip_val] <- -clip_val

ptime_colfun <- colorRamp2(
  c(min(anno_combined$avg_ptime, na.rm = TRUE), max(anno_combined$avg_ptime, na.rm = TRUE)),
  c("dodgerblue", "firebrick")
)
library(ggsci)
all_ctypes <- unique(anno_combined$majority_ct)
ctype_colors <- c(
  "Barrier_epithelial_cell" = "#F3BE76",
  "Basal_epithelial_cell"   = "#6B8E23",
  "Mucosal_epithelial_cell" = "#1F78B4",
  "Inflammatory_epithelial_cell" =  "#FB9A99"
)
names(ctype_colors) <- all_ctypes

top_anno <- HeatmapAnnotation(
  celltype = anno_combined$majority_ct,
  ptime = anno_combined$avg_ptime,
  col = list(celltype = ctype_colors, ptime = ptime_colfun),
  annotation_name_side = "left",
  annotation_name_rot = 0
)
col_fun_expr <- colorRamp2(
  c(-1.5, -1, -0.5, 0, 0.5, 1, 1.5),
  c("blue", "deepskyblue", "cyan", "green", "yellow", "orange", "red")
)
group_split <- c(rep("Control", ncol(res_ctrl$mat)), rep("PD", ncol(res_pd$mat)))
ht <- Heatmap(
  mat_scaled,
  name = "expr_z",
  col = col_fun_expr,
  top_annotation = top_anno,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  column_split = group_split,
  show_row_names = TRUE,
  show_column_names = FALSE,
  border = TRUE,
  column_title = "Integrated_Epi_ Control vs PD (each 200 bins)"
)
png("Integrated_Epi_Heatmap_Bin_ControlPD_withAnnotation.png", 
    width = 7, height = 6, units = "in", res = 300, bg = "transparent")
draw(ht)
dev.off()
cat("\n[完成] Integrated_Epi_Heatmap_Bin_ControlPD_withAnnotation.png\n")

# H) 对每个分组的 bin 表达做平滑拟合（GAM 拟合）
library(mgcv)
mat_ctrl <- bin_avg_mat[, 1:200, drop = FALSE]
mat_pd <- bin_avg_mat[, 201:400, drop = FALSE]
x_seq <- 1:200
fit_gene_expr <- function(expr_vec, x = x_seq, k = 10) {
  if(any(!is.finite(expr_vec))) {
    expr_vec[!is.finite(expr_vec)] <- mean(expr_vec[is.finite(expr_vec)], na.rm = TRUE)
  }
  df <- data.frame(y = expr_vec, x = x)
  fit <- tryCatch({
    mgcv::gam(y ~ s(x, k = k), data = df, method = "REML", na.action = na.exclude)
  }, error = function(e) {
    return(expr_vec)
  })
  if(is.numeric(fit)) {
    return(fit)
  } else {
    return(fit$fitted.values)
  }
}
mat_ctrl_fitted <- matrix(NA, nrow = nrow(mat_ctrl), ncol = ncol(mat_ctrl),
                          dimnames = dimnames(mat_ctrl))
mat_pd_fitted <- matrix(NA, nrow = nrow(mat_pd), ncol = ncol(mat_pd),
                        dimnames = dimnames(mat_pd))
for(i in seq_len(nrow(mat_ctrl))) {
  mat_ctrl_fitted[i, ] <- fit_gene_expr(as.numeric(mat_ctrl[i, ]), x_seq)
  mat_pd_fitted[i, ] <- fit_gene_expr(as.numeric(mat_pd[i, ]), x_seq)
}
mat_diff <- mat_pd_fitted - mat_ctrl_fitted
colnames(mat_diff) <- paste0("Diff", seq_len(ncol(mat_diff)))
mat_fitted_combined <- cbind(mat_ctrl_fitted, mat_pd_fitted, mat_diff)
anno_fitted <- data.frame(
  bin_type = rep(c("Ctrl_fitted", "PD_fitted", "Diff"), each = 200),
  stringsAsFactors = FALSE
)
rownames(anno_fitted) <- colnames(mat_fitted_combined)
mat_scaled2 <- t(scale(t(mat_fitted_combined)))
mat_scaled2[is.na(mat_scaled2)] <- 0
clip_val2 <- 3
mat_scaled2[mat_scaled2 > clip_val2] <- clip_val2
mat_scaled2[mat_scaled2 < -clip_val2] <- -clip_val2
top_anno2 <- HeatmapAnnotation(
  bin_type = anno_fitted$bin_type,
  col = list(bin_type = c("Ctrl_fitted" = "dodgerblue",
                          "PD_fitted" = "firebrick",
                          "Diff" = "darkgreen"))
)
split_factor <- rep(c("Control", "PD", "Diff"), each = 200)
col_fun2 <- colorRamp2(
  c(-1.5, -1, -0.5, 0, 0.5, 1, 1.5),
  c("blue", "deepskyblue", "cyan", "green", "yellow", "orange", "red")
)
ht2 <- Heatmap(
  mat_scaled2,
  name = "expr_z_fitted",
  col = col_fun2,
  top_annotation = top_anno2,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  column_split = split_factor,
  show_row_names = TRUE,
  show_column_names = FALSE,
  border = TRUE,
  column_title = "Integrated_Epi_Model-fitted (Control / PD / Diff)",
  row_names_gp = gpar(fontsize = 8)
)
png("Integrated_Epi_Heatmap_Bin_ControlPD_modelFitted.png",
    width = 6, height = 6, units = "in", res = 300, bg = "transparent")
draw(ht2)
dev.off()
cat("\n[完成] Integrated_Epi_Heatmap_Bin_ControlPD_modelFitted.png\n")

# I) 绘制 Top8 基因在伪时序中的表达趋势图（示例）
n_pick <- min(8, length(strict_genes))
some_genes <- strict_genes[1:n_pick]
cat("[Info] Top8 基因:\n")
print(some_genes)
if (length(some_genes) > 0) {
  p_epi <- plot_genes_in_pseudotime(
    cds_epi[some_genes, ],
    color_cells_by = "celltype",
    min_expr = 0.1,
    ncol = 4
  ) +
    scale_color_manual(values = c(
      "Basal_epithelial_cell"    = "#AECDE1",
      "Mucosal_epithelial_cell"  = "#6B9CC5",
      "Barrier_epithelial_cell"  = "#1F78B4",
      "Inflammatory_epithelial_cell" = "#556D7F"
    )) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16),
      strip.text.x = element_text(size = 14),
      axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
      axis.text.y = element_text(size = 12),
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14),
      plot.margin = margin(1, 1, 1, 1, "cm"),
      aspect.ratio = 2  # <-- 这里设置每个子图的长宽比 = 2:1
    )
    ggtitle("Integrated_Epi_Top8 Genes in Pseudotime (by celltype)") +
    theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 2)
  
  ggsave("Integrated_Epi_Top8Genes_in_Pseudotime_byCelltype.png",
         plot = p_epi,
         width = 12,
         height = 8,
         dpi = 300,
         bg = "transparent")
  cat("[保存] Integrated_Epi_Top8Genes_in_Pseudotime_byCelltype.png\n")
  
  p_epi2 <- plot_genes_in_pseudotime(
    cds_epi[some_genes, ],
    color_cells_by = "group",
    min_expr = 0.1,
    ncol = 4
  ) +
    scale_color_manual(values = c("Control" = "dodgerblue", "PD" = "firebrick")) +
    theme_bw(base_size = 14) +
    ggtitle("Integrated_Epi_Top8 Genes in Pseudotime (by group)") +
    theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 2)
  ggsave("Integrated_Epi_Top8Genes_in_Pseudotime_byGroup.png", p_epi2,
         width = 10, height = 8, dpi = 300, bg = "transparent")
  cat("[保存] Integrated_Epi_Top8Genes_in_Pseudotime_byGroup.png\n")
} else {
  cat("[Info] 无基因可绘制 (some_genes 为空)\n")
}

# 最后：移除所有生成 PNG 文件的白色背景（可选）
library(magick)
png_files <- c(
  "Integrated_Epi_Traj_Celltype.png",
  "Integrated_Epi_Traj_Pseudotime.png",
  "Integrated_Epi_Traj_Group.png",
  "Integrated_Epi_Heatmap_Bin_ControlPD_withAnnotation.png",
  "Integrated_Epi_Heatmap_Bin_ControlPD_modelFitted.png",
  "Integrated_Epi_Top8Genes_in_Pseudotime_byCelltype.png",
  "Integrated_Epi_Top8Genes_in_Pseudotime_byGroup.png"
)
for(file in png_files) {
  if(file.exists(file) && grepl("\\.png$", file, ignore.case = TRUE)){
    img <- image_read(file)
    img_trans <- image_transparent(img, "white")
    new_file <- sub("\\.png$", "_transparent.png", file)
    image_write(img_trans, new_file)
    cat("[去白背景] =>", new_file, "\n")
  } else {
    cat("[警告] 文件不存在，跳过:", file, "\n")
  }
}

cat("\n=== [完成] 上皮细胞轨迹分析各部分已生成，自动注释存于 'manual_annotation_manual'，手动注释示例代码已给出 ===\n")
