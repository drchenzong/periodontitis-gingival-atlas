
rm(list = ls())
gc()

# 工作目录
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

# 加载常用包
library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)
library(SingleR)
library(celldex)
library(monocle3)
library(ComplexHeatmap)
library(circlize)
library(ggsci)
library(magick)
library(mgcv)

########################################
# PART1: 读取整合对象并提取 B 细胞
########################################
combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
DefaultAssay(combined_obj) <- "RNA"
cat("[Info] 整合对象细胞数：", ncol(combined_obj), "\n")


# 统计初始细胞类型数量
cat("\n[Info] 原始数据中各细胞类型的数量：\n")
print(table(combined_obj$celltype))


# 假设在 meta.data$celltype 中已有 B 细胞相关标签
b_types <- c("Memory_B_cell", "Plasma_cell") 
b_obj <- subset(combined_obj, subset = celltype %in% b_types)
cat("[Info] 提取B细胞数：", ncol(b_obj), "\n")


# 统计 B 细胞筛选后的数量
cat("\n[Info] 仅 B 细胞的数量分布：\n")
print(table(b_obj$celltype))


########################################
# PART2: B 细胞重新聚类
########################################
b_obj <- NormalizeData(b_obj)
b_obj <- FindVariableFeatures(b_obj, selection.method = "vst", nfeatures = 2000)
b_obj <- ScaleData(b_obj)
b_obj <- RunPCA(b_obj, features = VariableFeatures(b_obj))
ElbowPlot(b_obj, ndims = 20)
dims_use <- 1:20  # 可根据实际情况微调

b_obj <- FindNeighbors(b_obj, dims = dims_use)
b_obj <- FindClusters(b_obj, resolution = 1)
b_obj <- RunUMAP(b_obj, dims = dims_use)
b_obj$B_cluster <- Idents(b_obj)
cat("[Info] B 细胞重新聚类完成，聚类数：\n")
print(table(b_obj$B_cluster))


########################################
# PART3: (可选) SingleR自动注释 + Marker自动匹配
########################################
# --- 3.1 SingleR自动注释 ---
expr_mat <- as.matrix(GetAssayData(b_obj, slot = "data"))

ref_atlas <- HumanPrimaryCellAtlasData()
res_atlas <- SingleR(
  test = expr_mat,
  ref = ref_atlas,
  clusters = b_obj$B_cluster,
  labels = ref_atlas$label.fine
)
atlas_anno <- res_atlas$labels
names(atlas_anno) <- levels(b_obj$B_cluster)
anno_atlas <- atlas_anno[as.character(b_obj$B_cluster)]
names(anno_atlas) <- colnames(b_obj)
b_obj <- AddMetaData(b_obj, metadata = anno_atlas, col.name = "atlas_anno")

annotation_summary <- b_obj@meta.data %>%
  group_by(B_cluster) %>%
  summarise(
    Atlas = paste(unique(atlas_anno), collapse = ", ")
  )
print(annotation_summary, n = Inf)
write.csv(annotation_summary, "Integrated_B_Cluster_Annotation_Summary.csv", row.names = FALSE)
cat("[Info] SingleR自动注释汇总已保存: Integrated_B_Cluster_Annotation_Summary.csv\n")


# --- 3.2 基于预定义 marker 自动注释 ---
markers_B <- FindAllMarkers(b_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers_B, "Integrated_B_Cluster_Marker_Genes.csv", row.names = FALSE)
cat("[Info] B 细胞每个聚类的 Marker 基因已保存: Integrated_B_Cluster_Marker_Genes.csv\n")

# 定义示例 marker 列表
DEFAULT_THRESHOLD <- 3
EPITHELIAL_THRESHOLD <- 5
b_marker_list <- list(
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


markers_by_cluster <- markers_B %>%
  group_by(cluster) %>%
  summarise(genes = list(unique(toupper(gene)))) %>%
  as.data.frame()

cluster_ids <- sort(unique(b_obj$B_cluster))
cluster_match <- lapply(cluster_ids, function(cid) {
  cluster_markers <- markers_by_cluster$genes[markers_by_cluster$cluster == cid][[1]]
  scores <- sapply(names(b_marker_list), function(subtype) {
    sum(b_marker_list[[subtype]]$markers %in% cluster_markers)
  })
  max_score <- max(scores)
  matched_subtypes <- names(scores)[ scores == max_score & max_score >= 1 ]
  if(length(matched_subtypes) == 0){
    label <- "Unclassified"
  } else {
    label <- paste(matched_subtypes, collapse = "/")
  }
  label
})
names(cluster_match) <- cluster_ids

cat("[Info] 每个聚类的自动匹配结果：\n")
print(cluster_match)

auto_anno_vector <- sapply(as.character(b_obj$B_cluster), function(x) {
  if (x %in% names(cluster_match)) {
    cluster_match[[x]]
  } else {
    "Unclassified"
  }
})
names(auto_anno_vector) <- colnames(b_obj)
b_obj <- AddMetaData(b_obj, metadata = auto_anno_vector, col.name = "auto_annotation_B")
cat("[Info] 自动注释结果统计:\n")
print(table(b_obj$auto_annotation_B, useNA = "ifany"))

saveRDS(b_obj, "Integrated_B_reclustered_auto_annotated.rds")
cat("[Info] B 细胞自动注释对象已保存: Integrated_B_reclustered_auto_annotated.rds\n")


########################################
# PART4: 手动注释 (示例)
########################################
manual_annotation <- c(
  "0" = "Memory_B_cell",
  "1" = "Plasma_cell",
  "2" = "Plasma_cell",
  "3" = "Plasma_cell",
  "4" = "Memory_B_cell",
  "5" = "Doublets",
  "6" = "Plasma_cell",
  "7" = "Plasma_cell",
  "8" = "Plasma_cell",
  "9" = "Plasma_cell",
  "10" = "Plasma_cell",
  "11" = "Plasma_cell",
  "12" = "Plasma_cell",
  "13" = "Doublets",
  "14" = "Plasma_cell",
  "15" = "Memory_B_cell",
  "16" = "Doublets",
  "17" = "Plasma_cell",
  "18" = "Doublets",
  "19" = "Memory_B_cell",
  "20" = "Plasma_cell",
  "21" = "Helper_T_cell",
  "22" = "Stressed_cell"
)
manual_anno_vec <- manual_annotation[as.character(b_obj$B_cluster)]
names(manual_anno_vec) <- colnames(b_obj)
b_obj <- AddMetaData(b_obj, metadata = manual_anno_vec, col.name = "manual_annotation_B")
cat("[Info] 手动注释结果统计：\n")
print(table(b_obj$manual_annotation_B, useNA = "ifany"))

saveRDS(b_obj, "Integrated_B_reclustered_manual_annotated.rds")
cat("[Info] 手动注释后的 B 细胞对象已保存: Integrated_B_reclustered_manual_annotated.rds\n")


########################################
# PART5: 细胞组成可视化与统计检验
########################################

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)

b_obj <- readRDS("Integrated_B_reclustered_manual_annotated.rds")
cat("[Info] B 细胞对象细胞数:", ncol(b_obj), "\n")
cat("[Info] 手动注释 'manual_annotation_B' 分布:\n")
print(table(b_obj$manual_annotation_B, useNA = "ifany"))

# 仅保留真正的 B 亚型，排除 Doublets / Unclassified
target_b <- c("Naive_B_cell", "Memory_B_cell", "Plasma_cell", "GerminalCenter_B_cell")
b_obj_sub <- subset(b_obj, subset = manual_annotation_B %in% target_b)
cat("[Info] 筛选后细胞数：", ncol(b_obj_sub), "\n")

df_sub <- b_obj_sub@meta.data

# 为了在堆叠条形图中从上到下实现“暗血红 → 粉色”渐变，需要让
# factor levels 的**最后一个**是最上层(暗血红)，第一个是最底层(粉色)。
# 因此，这里定义为: Naive_B_cell(粉) → Memory_B_cell → Plasma_cell → GerminalCenter_B_cell(暗血红)
df_sub$manual_annotation_B <- factor(
  df_sub$manual_annotation_B,
  levels = c("Naive_B_cell", "Memory_B_cell", "Plasma_cell", "GerminalCenter_B_cell")
)

summary_by_group <- df_sub %>%
  group_by(group, manual_annotation_B) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(Percentage = round(Count/sum(Count)*100, 1))
cat("\n[Info] 各组 B 细胞子类组成：\n")
print(summary_by_group, n = Inf)

# 从上到下：暗血红(#800000) → 粉色(#F59CB6)
# 但是在 ggplot2 的 position="fill" 堆叠条形图中，
# factor levels 列表中**最先**出现的水平会在最底部，最后出现的水平会在最顶部。
# 因此我们将 "Naive_B_cell" 设为最先(levels里排第一)，并给它粉色(#F59CB6)；
# "GerminalCenter_B_cell" 设为最后一个水平，给它暗血红(#800000)。
my_colors <- c(
  "Memory_B_cell"         = "#F59CB6",
  "Plasma_cell"         = "#A4303F"
)

p_bar <- ggplot(summary_by_group, aes(x = group, y = Count, fill = manual_annotation_B)) +
  geom_bar(stat = "identity", position = "fill", width = 0.8) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = my_colors) +
  theme_minimal(base_size = 16) +
  labs(title = "B Cell Subtype Composition (Control vs PD)",
       x = "Group", y = "Percentage", fill = "B Subtype") +
  theme(plot.background = element_rect(fill = "transparent", color = NA))
ggsave("Integrated_B_Composition_StackedBar.png", p_bar, width = 5.52, height = 5, dpi = 300, bg = "transparent")
cat("[Info] 堆叠条形图已生成: Integrated_B_Composition_StackedBar.png\n")

# 统计学检验：卡方 & Fisher
tab <- table(df_sub$group, df_sub$manual_annotation_B)
chisq_res <- chisq.test(tab)
cat("\n[整体卡方检验] p.value:", chisq_res$p.value, "\n")
sink("Integrated_B_ChiSquare_Test.txt")
print(chisq_res)
sink()

unique_subtypes <- unique(df_sub$manual_annotation_B)
fisher_results <- data.frame(B_Subtype = character(), p.value = numeric(), odds_ratio = numeric(), stringsAsFactors = FALSE)
group_vec <- as.character(df_sub$group)
ctrl_total <- sum(group_vec == "Control")
pd_total   <- sum(group_vec == "PD")
for(tp in unique_subtypes) {
  ctrl_count <- sum(group_vec == "Control" & df_sub$manual_annotation_B == tp)
  pd_count   <- sum(group_vec == "PD" & df_sub$manual_annotation_B == tp)
  mat <- matrix(c(ctrl_count, ctrl_total - ctrl_count,
                  pd_count, pd_total - pd_count), nrow = 2, byrow = TRUE)
  ft <- fisher.test(mat)
  fisher_results <- rbind(fisher_results, data.frame(
    B_Subtype = tp, p.value = ft$p.value, odds_ratio = ft$estimate
  ))
}
fisher_results$adj.p.value <- p.adjust(fisher_results$p.value, method = "fdr")
fisher_results <- fisher_results[order(fisher_results$p.value), ]
cat("\n[Fisher 检验结果]:\n")
print(fisher_results)
write.csv(fisher_results, "Integrated_B_FisherTest.csv", row.names = FALSE)
cat("[Info] Fisher 检验结果已保存: Integrated_B_FisherTest.csv\n")

########################################
# PART6: 伪时序分析 (Monocle3)
########################################

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")
options(expressions = 5e5)

# 读取手动注释后的 B 细胞对象
b_obj_all <- readRDS("Integrated_B_reclustered_manual_annotated.rds")
cat("[Info] 原始 B 细胞对象细胞数:", ncol(b_obj_all), "\n")

# 仅保留目标 B 细胞亚型
target_b <- c("Naive_B_cell", "Memory_B_cell", "Plasma_cell", "GerminalCenter_B_cell")
b_obj_sub <- subset(b_obj_all, subset = manual_annotation_B %in% target_b)
cat("[Info] 只保留目标 B 细胞后，细胞数:", ncol(b_obj_sub), "\n")

DefaultAssay(b_obj_sub) <- "RNA"
data_mat <- GetAssayData(b_obj_sub, assay = "RNA", slot = "counts")
cell_metadata <- b_obj_sub@meta.data
gene_annotation <- data.frame(
  gene_short_name = rownames(data_mat),
  row.names = rownames(data_mat)
)

# 构建 Monocle3 的 cell_data_set 对象
cds_b <- new_cell_data_set(
  expression_data = data_mat,
  cell_metadata = cell_metadata,
  gene_metadata = gene_annotation
)

# 预处理、降维、聚类及构建轨迹
cds_b <- preprocess_cds(cds_b, num_dim = 20)
cds_b <- reduce_dimension(cds_b, reduction_method = "UMAP")
cds_b <- cluster_cells(cds_b)
cds_b <- learn_graph(cds_b)
cat("[Info] learn_graph 完成。\n")

# 修改：以 Memory_B_cell 作为 root
memory_cells <- rownames(colData(cds_b))[ colData(cds_b)$manual_annotation_B == "Memory_B_cell" ]
if(length(memory_cells) > 0){
  cds_b <- order_cells(cds_b, root_cells = memory_cells)
  cat("[Info] Root 设为 Memory_B_cell, 数量:", length(memory_cells), "\n")
} else {
  cat("[Warn] 未检测到 Memory_B_cell, 自动指定 root.\n")
  cds_b <- order_cells(cds_b)
}

# (E1) 绘制伪时序图——按 B 子类着色（背景：Plasma_cell）
p_traj_subtype <- plot_cells(
  cds_b,
  color_cells_by = "manual_annotation_B",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Trajectory: B cells (Memory_B_cell Root, 背景：Plasma_cell)") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
ggsave("Integrated_B_Traj_Subtype.png", p_traj_subtype, width = 9, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_B_Traj_Subtype.png\n")

# (E2) 绘制伪时序图——按 pseudotime 着色
p_traj_pt <- plot_cells(
  cds_b,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Pseudotime: B cells (Memory_B_cell Root)") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
ggsave("Integrated_B_Traj_Pseudotime.png", p_traj_pt, width = 8, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_B_Traj_Pseudotime.png\n")

# (E3) 绘制伪时序图——按 group 着色 (Control vs PD)
p_traj_gp <- plot_cells(
  cds_b,
  color_cells_by = "group",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Trajectory: B cells (Memory_B_cell Root) - by group") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
ggsave("Integrated_B_Traj_Group.png", p_traj_gp, width = 7, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_B_Traj_Group.png\n")

# 分支差异基因分析 + fold_change 计算（以 Memory_B_cell vs 其他 B 作为示例）
if(!file.exists("Integrated_B_diff_test_res.rds")){
  diff_test_res <- graph_test(cds_b, neighbor_graph = "principal_graph", cores = 4)
  saveRDS(diff_test_res, "Integrated_B_diff_test_res.rds")
  cat("[保存] Integrated_B_diff_test_res.rds\n")
} else {
  diff_test_res <- readRDS("Integrated_B_diff_test_res.rds")
  cat("[加载] Integrated_B_diff_test_res.rds\n")
}
cat("[Info] diff_test_res 维度:", dim(diff_test_res), "\n")

memory_cells_ids <- rownames(colData(cds_b))[ colData(cds_b)$manual_annotation_B == "Memory_B_cell" ]
other_cells_ids <- rownames(colData(cds_b))[ colData(cds_b)$manual_annotation_B != "Memory_B_cell" ]
cat("[Info] Memory B 数:", length(memory_cells_ids), ", 其他 B 数:", length(other_cells_ids), "\n")

memory_means <- rowMeans(assay(cds_b, "counts")[, memory_cells_ids, drop = FALSE] + 1)
other_means <- rowMeans(assay(cds_b, "counts")[, other_cells_ids, drop = FALSE] + 1)
fc_df <- data.frame(
  gene_short_name = rownames(assay(cds_b, "counts")),
  mean_expr_memory = memory_means,
  mean_expr_other = other_means,
  fold_change = other_means / memory_means,
  log2_fc = log2(other_means / memory_means),
  stringsAsFactors = FALSE
)

# 检查 p_value 分布
cat("[Info] p_value 分布摘要:\n")
print(summary(diff_test_res$p_value))
min_p <- min(diff_test_res$p_value, na.rm = TRUE)
cat("最小 p_value:", min_p, "\n")

# 将 p_value 列转换为数值型
diff_test_res$p_value <- as.numeric(as.character(diff_test_res$p_value))

# 根据分布，采用 p_value < 0.1 进行初步筛选（较宽松条件）
res_fc_sorted <- subset(diff_test_res, !is.na(p_value) & p_value < 0.1)
cat("[Info] 筛选后满足 p_value < 0.1 的基因数量:", nrow(res_fc_sorted), "\n")

# 合并 fold_change 信息（fc_df 中包含 fold_change 列）
merged_table <- merge(res_fc_sorted, fc_df, by = "gene_short_name")
# 转换 merged_table 中的 fold_change 列为数值型
merged_table$fold_change <- as.numeric(as.character(merged_table$fold_change))
# 对结果按照 fold_change 降序排序
merged_table <- merged_table[order(merged_table$fold_change, decreasing = TRUE), ]

# 根据 fold_change 进一步筛选，例如 fold_change > 1.5
res_fc_strict <- subset(merged_table, fold_change > 1.5)
if(nrow(res_fc_strict) == 0) {
  cat("[Warn] 没有基因满足 fold_change > 1.5 条件\n")
} else {
  cat("[Info] 筛选后符合条件的基因数量:", nrow(res_fc_strict), "\n")
}
topN <- min(50, nrow(res_fc_strict))
strict_genes <- res_fc_strict$gene_short_name[1:topN]
cat("[Info] 选取 top", topN, "基因 (Other vs Memory) 用于可视化.\n")
write.csv(res_fc_strict, "Integrated_B_TopGenes_Strict.csv", row.names = FALSE)
writeLines(strict_genes, "Integrated_B_TopGenes_Strict.txt")


# 伪时序热图: 分bin + 均值平滑 + GAM 拟合，bin数减少到x
bin_num_value <- 200  # 设置 bin 数为x

ptime_vec <- pseudotime(cds_b)
finite_ptime <- ptime_vec[is.finite(ptime_vec)]
ptime_vec[!is.finite(ptime_vec)] <- max(finite_ptime, na.rm = TRUE)
df_cells <- data.frame(
  cell = colnames(cds_b),
  group = colData(cds_b)$group,
  ptime = ptime_vec,
  b_subtype = colData(cds_b)$manual_annotation_B,
  stringsAsFactors = FALSE
)
df_ctrl <- df_cells %>% filter(group == "Control") %>% arrange(ptime)
df_pd   <- df_cells %>% filter(group == "PD") %>% arrange(ptime)
cat("Control组细胞数:", nrow(df_ctrl), "\n")
cat("PD组细胞数:", nrow(df_pd), "\n")

expr_mat <- as.matrix(assay(cds_b, "counts"))
expr_mat <- log2(expr_mat + 1)
valid_genes <- intersect(strict_genes, rownames(expr_mat))
cat("[Info] 最终有效基因数量:", length(valid_genes), "\n")
expr_mat <- expr_mat[valid_genes, , drop = FALSE]

bin_avg_expr <- function(df_sub, expr_mat_sub, bin_num = bin_num_value, prefix = "C") {
  df_sub$ptime_bin <- ntile(df_sub$ptime, bin_num)
  tmp_df <- as.data.frame(t(expr_mat_sub))
  tmp_df$cell <- rownames(tmp_df)
  tmp_df <- tmp_df %>% inner_join(df_sub[, c("cell","ptime_bin","ptime","b_subtype")], by = "cell")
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
      majority_subtype = {
        ct_tab <- table(b_subtype)
        if(length(ct_tab)==0) "NoCell" else names(ct_tab)[which.max(ct_tab)]
      },
      .groups = "drop"
    ) %>%
    tidyr::complete(ptime_bin = 1:bin_num,
                    fill = list(avg_ptime = NA_real_, majority_subtype = "NoCell")) %>%
    arrange(ptime_bin)
  
  return(list(mat = bin_avg_mat, anno = bin_anno))
}

expr_mat_ctrl <- expr_mat[, df_ctrl$cell, drop = FALSE]
res_ctrl <- bin_avg_expr(df_ctrl, expr_mat_ctrl, bin_num = bin_num_value, prefix = "C")
expr_mat_pd <- expr_mat[, df_pd$cell, drop = FALSE]
res_pd <- bin_avg_expr(df_pd, expr_mat_pd, bin_num = bin_num_value, prefix = "P")
bin_avg_mat <- cbind(res_ctrl$mat, res_pd$mat)

anno_ctrl <- as.data.frame(res_ctrl$anno)
anno_pd   <- as.data.frame(res_pd$anno)
rownames(anno_ctrl) <- paste0("C", anno_ctrl$ptime_bin)
rownames(anno_pd)   <- paste0("P", anno_pd$ptime_bin)
anno_ctrl$ptime_bin <- NULL
anno_pd$ptime_bin   <- NULL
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
all_subtypes <- unique(anno_combined$majority_subtype)
subtype_colors <- pal_igv()(length(all_subtypes))
names(subtype_colors) <- all_subtypes
top_anno <- HeatmapAnnotation(
  b_subtype = anno_combined$majority_subtype,
  ptime     = anno_combined$avg_ptime,
  col = list(b_subtype = subtype_colors, ptime = ptime_colfun),
  annotation_name_side = "left",
  annotation_name_rot = 0
)
col_fun_expr <- colorRamp2(
  c(-1.5, -1, -0.5, 0, 0.5, 1, 1.5),
  c("blue","deepskyblue","cyan","green","yellow","orange","red")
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
  column_title = "Integrated_B Control vs PD (each 100 bins)"
)
png("Integrated_B_Heatmap_Bin_ControlPD_withAnnotation.png", 
    width = 7, height = 6, units = "in", res = 300, bg = "transparent")
draw(ht)
dev.off()
cat("\n[完成] Integrated_B_Heatmap_Bin_ControlPD_withAnnotation.png\n")

# GAM 平滑拟合 + 差异热图
mat_ctrl <- bin_avg_mat[, 1:bin_num_value, drop = FALSE]
mat_pd   <- bin_avg_mat[, (bin_num_value+1):(2*bin_num_value), drop = FALSE]
x_seq <- 1:bin_num_value
# 调整 k 参数为 5 以获得更平滑的曲线
fit_gene_expr <- function(expr_vec, x = x_seq, k = 5) {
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
mat_ctrl_fitted <- matrix(NA, nrow = nrow(mat_ctrl), ncol = ncol(mat_ctrl), dimnames = dimnames(mat_ctrl))
mat_pd_fitted   <- matrix(NA, nrow = nrow(mat_pd),   ncol = ncol(mat_pd),   dimnames = dimnames(mat_pd))
for(i in seq_len(nrow(mat_ctrl))) {
  mat_ctrl_fitted[i, ] <- fit_gene_expr(as.numeric(mat_ctrl[i, ]), x_seq)
  mat_pd_fitted[i, ]   <- fit_gene_expr(as.numeric(mat_pd[i, ]), x_seq)
}
mat_diff <- mat_pd_fitted - mat_ctrl_fitted
colnames(mat_diff) <- paste0("Diff", seq_len(ncol(mat_diff)))
mat_fitted_combined <- cbind(mat_ctrl_fitted, mat_pd_fitted, mat_diff)
anno_fitted <- data.frame(
  bin_type = rep(c("Ctrl_fitted", "PD_fitted", "Diff"), each = bin_num_value),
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
  col = list(bin_type = c("Ctrl_fitted"="dodgerblue","PD_fitted"="firebrick","Diff"="darkgreen"))
)
split_factor <- rep(c("Control","PD","Diff"), each = bin_num_value)
col_fun2 <- colorRamp2(
  c(-1.5, -1, -0.5, 0, 0.5, 1, 1.5),
  c("blue","deepskyblue","cyan","green","yellow","orange","red")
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
  column_title = "Integrated_B Model-fitted (Control / PD / Diff)",
  row_names_gp = gpar(fontsize = 8)
)
png("Integrated_B_Heatmap_Bin_ControlPD_modelFitted.png",
    width = 6, height = 6, units = "in", res = 300, bg = "transparent")
draw(ht2)
dev.off()
cat("\n[完成] Integrated_B_Heatmap_Bin_ControlPD_modelFitted.png\n")

# Top8基因在伪时序中的表达趋势图
n_pick <- min(8, length(strict_genes))
some_genes <- strict_genes[1:n_pick]
cat("[Info] Top8 基因:\n")
print(some_genes)
if (length(some_genes) > 0) {
  p_b <- plot_genes_in_pseudotime(
    cds_b[some_genes, ],
    color_cells_by = "manual_annotation_B",
    min_expr = 0.1,
    ncol = 4
  ) +
    scale_color_manual(values = c(
      "Memory_B_cell"         = "#F59CB6",
      "Plasma_cell"           = "#A4303F"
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
    ggtitle("Integrated_B_Top8 Genes in Pseudotime (by B Subtype)") +
    theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 2)
  ggsave("Integrated_B_Top8Genes_in_Pseudotime_bySubtype.png",
         plot = p_b,
         width = 12,
         height = 8,
         dpi = 300,
         bg = "transparent")
  cat("[保存] Integrated_B_Top8Genes_in_Pseudotime_bySubtype.png\n")
  
  p_b2 <- plot_genes_in_pseudotime(
    cds_b[some_genes, ],
    color_cells_by = "group",
    min_expr = 0.1,
    ncol = 4
  ) +
    scale_color_manual(values = c("Control"="dodgerblue","PD"="firebrick")) +
    theme_bw(base_size = 14) +
    ggtitle("Integrated_B_Top8 Genes in Pseudotime (by group)") +
    theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 2)
  ggsave("Integrated_B_Top8Genes_in_Pseudotime_byGroup.png",
         p_b2,
         width = 10,
         height = 8,
         dpi = 300,
         bg = "transparent")
  cat("[保存] Integrated_B_Top8Genes_in_Pseudotime_byGroup.png\n")
} else {
  cat("[Info] 无基因可绘制 (some_genes 为空)\n")
}

# 可选：移除生成的PNG文件白色背景
png_files <- c(
  "Integrated_B_Composition_StackedBar.png",
  "Integrated_B_Traj_Subtype.png",
  "Integrated_B_Traj_Pseudotime.png",
  "Integrated_B_Traj_Group.png",
  "Integrated_B_Heatmap_Bin_ControlPD_withAnnotation.png",
  "Integrated_B_Heatmap_Bin_ControlPD_modelFitted.png",
  "Integrated_B_Top8Genes_in_Pseudotime_bySubtype.png",
  "Integrated_B_Top8Genes_in_Pseudotime_byGroup.png"
)
for(file in png_files) {
  if(file.exists(file) && grepl("\\.png$", file, ignore.case = TRUE)) {
    img <- image_read(file)
    img_trans <- image_transparent(img, "white")
    new_file <- sub("\\.png$", "_transparent.png", file)
    image_write(img_trans, new_file)
    cat("[去白背景] =>", new_file, "\n")
  } else {
    cat("[警告] 文件不存在，跳过:", file, "\n")
  }
}

cat("\n=== [完成] B 细胞拟时序分析（Memory_B_cell 为 root, 背景：Plasma_cell），所有输出文件已加前缀'Integrated_'，堆叠条形图颜色从暗血红到粉色 ===\n")

