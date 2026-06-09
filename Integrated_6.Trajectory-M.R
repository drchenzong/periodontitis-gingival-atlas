###############################################################################
# Monocyte/Macrophage/DC 伪时序分析
# 
# 1) 从整合对象中筛选 Monocyte, Macrophage, Dendritic_cell (DC) 细胞
# 2) 重新聚类，并自动注释 + 手动注释
#    - Macrophage 内部分为 M1 和 M2
# 3) 细胞组成可视化与统计学检验 (Control vs PD)
# 4) 伪时序分析 (Monocle3)，以 Monocyte 作为 root
#
# 与之前 T 细胞、B 细胞、上皮细胞、成纤维细胞的分析流程保持一致：
#   - dims=1:20, resolution=1
#   - SingleR + Marker 自动注释 + 手动修正
#   - 细胞比例统计 + 卡方/Fisher
#   - Monocle3 拟时序（Bin + GAM 平滑）
#
# 注意：
#   - M1、M2 Macrophage 的 Marker 列表仅作示例，可根据文献/实验进一步完善。
#   - 其余 DC Marker、Monocyte Marker 同理，仅作示例。
#   - 如果 PD 组缺失某些亚型，则需在文档中注明。
###############################################################################

rm(list = ls())
gc() 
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
# PART1: 读取整合对象并提取 Monocyte / Macrophage / DC
########################################
combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
DefaultAssay(combined_obj) <- "RNA"
cat("[Info] 整合对象细胞数：", ncol(combined_obj), "\n")

# 假设在 meta.data$celltype 中，已有 "Monocyte", "Macrophage", "Dendritic_cell" 等标签
mono_types <- c("Monocyte", "Macrophage", "Dendritic_cell")
mono_obj <- subset(combined_obj, subset = celltype %in% mono_types)
cat("[Info] 提取 Monocyte/Macrophage/DC 细胞数：", ncol(mono_obj), "\n")

########################################
# PART2: 重新聚类
########################################
mono_obj <- NormalizeData(mono_obj)
mono_obj <- FindVariableFeatures(mono_obj, selection.method = "vst", nfeatures = 2000)
mono_obj <- ScaleData(mono_obj)
mono_obj <- RunPCA(mono_obj, features = VariableFeatures(mono_obj))
ElbowPlot(mono_obj, ndims = 20)
dims_use <- 1:20

mono_obj <- FindNeighbors(mono_obj, dims = dims_use)
mono_obj <- FindClusters(mono_obj, resolution = 0.5)  # 与之前流程一致
mono_obj <- RunUMAP(mono_obj, dims = dims_use)
mono_obj$Mono_cluster <- Idents(mono_obj)
cat("[Info] Monocyte/Macrophage/DC 重新聚类完成，聚类数：\n")
print(table(mono_obj$Mono_cluster))

########################################
# PART3: (可选) SingleR自动注释 + Marker自动匹配
########################################

# --- 3.1 SingleR自动注释 ---
expr_mat <- as.matrix(GetAssayData(mono_obj, slot = "data"))

ref_atlas <- HumanPrimaryCellAtlasData()
res_atlas <- SingleR(
  test = expr_mat,
  ref = ref_atlas,
  clusters = mono_obj$Mono_cluster,
  labels = ref_atlas$label.fine
)
atlas_anno <- res_atlas$labels
names(atlas_anno) <- levels(mono_obj$Mono_cluster)
anno_atlas <- atlas_anno[as.character(mono_obj$Mono_cluster)]
names(anno_atlas) <- colnames(mono_obj)
mono_obj <- AddMetaData(mono_obj, metadata = anno_atlas, col.name = "atlas_anno")

annotation_summary <- mono_obj@meta.data %>%
  group_by(Mono_cluster) %>%
  summarise(
    Atlas = paste(unique(atlas_anno), collapse = ", ")
  )
print(annotation_summary, n = Inf)
write.csv(annotation_summary, "Integrated_Mono_Cluster_Annotation_Summary.csv", row.names = FALSE)
cat("[Info] SingleR自动注释汇总已保存: Integrated_Mono_Cluster_Annotation_Summary.csv\n")

# --- 3.2 基于 Marker 自动注释 ---
# 计算各个聚类的 Marker
markers_mono <- FindAllMarkers(mono_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers_mono, "Integrated_Mono_Cluster_Marker_Genes.csv", row.names = FALSE)
cat("[Info] 每个聚类的 Marker 基因已保存: Integrated_Mono_Cluster_Marker_Genes.csv\n")

# 定义阈值与 Marker 列表（示例）
DEFAULT_THRESHOLD <- 3
EPITHELIAL_THRESHOLD <- 5
mono_marker_list <- list(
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
  "M1_macrophage" = list(
    markers = toupper(c("TNF", "IL1B", "NOS2", "CCL5", "CD80", "CD86", "CCR7")),
    req = DEFAULT_THRESHOLD
  ),
  "M2_macrophage" = list(
    markers = toupper(c("MRC1", "CD163", "IL10", "TGFB", "ARG1", "MSR1", "CHI3L1")),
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


# 汇总每个聚类的 marker 基因
markers_by_cluster <- markers_mono %>%
  group_by(cluster) %>%
  summarise(genes = list(unique(toupper(gene)))) %>%
  as.data.frame()

cluster_ids <- sort(unique(mono_obj$Mono_cluster))
cluster_match <- lapply(cluster_ids, function(cid) {
  cluster_markers <- markers_by_cluster$genes[markers_by_cluster$cluster == cid][[1]]
  scores <- sapply(names(mono_marker_list), function(subtype) {
    sum(mono_marker_list[[subtype]]$markers %in% cluster_markers)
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

# 给每个细胞赋值自动注释
auto_anno_vector <- sapply(as.character(mono_obj$Mono_cluster), function(x) {
  if (x %in% names(cluster_match)) {
    cluster_match[[x]]
  } else {
    "Unclassified"
  }
})
names(auto_anno_vector) <- colnames(mono_obj)
mono_obj <- AddMetaData(mono_obj, metadata = auto_anno_vector, col.name = "auto_annotation_mono")
cat("[Info] 自动注释结果统计:\n")
print(table(mono_obj$auto_annotation_mono, useNA = "ifany"))

# 保存对象
saveRDS(mono_obj, "Integrated_Mono_reclustered_auto_annotated.rds")
cat("[Info] 基于 marker 自动注释的 Monocyte/Macrophage/DC 对象已保存: Integrated_Mono_reclustered_auto_annotated.rds\n")

########################################
# PART4: 手动注释 (示例)
########################################
# 若对自动注释不满意，可以结合 SingleR + Marker 表达进行手动修正
manual_annotation <- c(
  "0" = "Monocyte",
  "1" = "M1_macrophage",
  "2" = "M2_macrophage",
  "3" = "Dendritic_cell",
  "4" = "M1_macrophage",
  "5" = "Dendritic_cell",
  "6" = "Doublets",
  "7" = "Monocyte",
  "8" = "Doublets",
  "9" = "Dendritic_cell",
  "10" = "Dendritic_cell",
  "11" = "Dendritic_cell",
  "12" = "Dendritic_cell",
  "13" = "Dendritic_cell",
  "14" = "Vascular_endothelial_cells",
  "15" = "Proliferating_fibroblast",
  "16" = "T_cell",
  "17" = "Doublets"
)
manual_anno_vec <- manual_annotation[as.character(mono_obj$Mono_cluster)]
names(manual_anno_vec) <- colnames(mono_obj)
mono_obj <- AddMetaData(mono_obj, metadata = manual_anno_vec, col.name = "manual_annotation_mono")
cat("[Info] 手动注释结果统计：\n")
print(table(mono_obj$manual_annotation_mono, useNA = "ifany"))

saveRDS(mono_obj, "Integrated_Mono_reclustered_manual_annotated.rds")
cat("[Info] 手动注释后的 Monocyte/Macrophage/DC 对象已保存: Integrated_Mono_reclustered_manual_annotated.rds\n")

########################################
# PART5: 细胞组成可视化与统计检验
########################################
rm(list = ls())
gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)

mono_obj <- readRDS("Integrated_Mono_reclustered_manual_annotated.rds")
cat("[Info] 加载对象细胞数:", ncol(mono_obj), "\n")
cat("[Info] 手动注释 'manual_annotation_mono' 分布:\n")
print(table(mono_obj$manual_annotation_mono, useNA = "ifany"))

# 仅保留真正的单核/巨噬/DC 亚型，排除 Doublet / Unclassified / NA 等
target_mono <- c("Monocyte", "M1_macrophage", "M2_macrophage")
mono_obj_sub <- subset(mono_obj, subset = manual_annotation_mono %in% target_mono)
cat("[Info] 筛选后细胞数：", ncol(mono_obj_sub), "\n")
print(table(mono_obj_sub$manual_annotation_mono, useNA = "ifany"))

# 绘制分组堆叠条形图 (Control vs PD)
df_sub <- mono_obj_sub@meta.data
df_sub$manual_annotation_mono <- factor(df_sub$manual_annotation_mono, levels = target_mono)

summary_by_group <- df_sub %>%
  group_by(group, manual_annotation_mono) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(Percentage = round(Count/sum(Count)*100, 1))
cat("\n[Info] 各组 Monocyte/Macrophage/DC 子类组成：\n")
print(summary_by_group, n = Inf)

# 定义颜色（从上到下暗血红到粉色，仅作示例；可根据喜好改）
# 这里给每个亚型一个颜色，也可使用渐变
my_colors <- c(
  "Monocyte"        = "#F3BE76",
  "M1_macrophage"   = "#F09D47",
  "M2_macrophage"   = "#E07450",
  "Dendritic_cell"  = "#D1A497"
)
p_bar <- ggplot(summary_by_group, aes(x = group, y = Count, fill = manual_annotation_mono)) +
  geom_bar(stat = "identity", position = "fill", width = 0.8) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = my_colors) +
  theme_minimal(base_size = 16) +
  labs(title = "Monocyte/Macrophage/DC Subtype Composition (Control vs PD)",
       x = "Group", y = "Percentage", fill = "Mono/Macro/DC") +
  theme(plot.background = element_rect(fill = "transparent", color = NA))
ggsave("Integrated_Mono_Composition_StackedBar.png", p_bar, width = 5.7, height = 5, dpi = 300, bg = "transparent")
cat("[Info] 堆叠条形图已生成: Integrated_Mono_Composition_StackedBar.png\n")

# 统计学检验：卡方 & Fisher
tab <- table(df_sub$group, df_sub$manual_annotation_mono)
chisq_res <- chisq.test(tab)
cat("\n[整体卡方检验] p.value:", chisq_res$p.value, "\n")
sink("Integrated_Mono_ChiSquare_Test.txt")
print(chisq_res)
sink()

unique_subtypes <- unique(df_sub$manual_annotation_mono)
fisher_results <- data.frame(Mono_Subtype = character(), p.value = numeric(), odds_ratio = numeric(), stringsAsFactors = FALSE)
group_vec <- as.character(df_sub$group)
ctrl_total <- sum(group_vec == "Control")
pd_total   <- sum(group_vec == "PD")
for(tp in unique_subtypes) {
  ctrl_count <- sum(group_vec == "Control" & df_sub$manual_annotation_mono == tp)
  pd_count   <- sum(group_vec == "PD" & df_sub$manual_annotation_mono == tp)
  mat <- matrix(c(ctrl_count, ctrl_total - ctrl_count,
                  pd_count, pd_total - pd_count), nrow = 2, byrow = TRUE)
  ft <- fisher.test(mat)
  fisher_results <- rbind(fisher_results, data.frame(
    Mono_Subtype = tp, p.value = ft$p.value, odds_ratio = ft$estimate
  ))
}
fisher_results$adj.p.value <- p.adjust(fisher_results$p.value, method = "fdr")
fisher_results <- fisher_results[order(fisher_results$p.value), ]
cat("\n[Fisher 检验结果]:\n")
print(fisher_results)
write.csv(fisher_results, "Integrated_Mono_FisherTest.csv", row.names = FALSE)
cat("[Info] Fisher 检验结果已保存: Integrated_Mono_FisherTest.csv\n")


########################################
# PART6: 伪时序分析 (Monocle3)
########################################
rm(list = ls())
gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")
options(expressions = 5e5)

mono_obj_all <- readRDS("Integrated_Mono_reclustered_manual_annotated.rds")
cat("[Info] 原始 Monocyte/Macrophage/DC 对象细胞数:", ncol(mono_obj_all), "\n")

target_mono <- c("Monocyte", "M1_macrophage", "M2_macrophage")
mono_obj_sub <- subset(mono_obj_all, subset = manual_annotation_mono %in% target_mono)
cat("[Info] 只保留目标亚型后，细胞数:", ncol(mono_obj_sub), "\n")

DefaultAssay(mono_obj_sub) <- "RNA"
data_mat <- GetAssayData(mono_obj_sub, assay = "RNA", slot = "counts")
cell_metadata <- mono_obj_sub@meta.data
gene_annotation <- data.frame(
  gene_short_name = rownames(data_mat),
  row.names = rownames(data_mat)
)

cds_mono <- new_cell_data_set(
  expression_data = data_mat,
  cell_metadata = cell_metadata,
  gene_metadata = gene_annotation
)

cds_mono <- preprocess_cds(cds_mono, num_dim = 20)
cds_mono <- reduce_dimension(cds_mono, reduction_method = "UMAP")
cds_mono <- cluster_cells(cds_mono)
cds_mono <- learn_graph(cds_mono)
cat("[Info] learn_graph 完成。\n")

# 以 Monocyte 作为 root
mono_cells <- rownames(colData(cds_mono))[ colData(cds_mono)$manual_annotation_mono == "Monocyte" ]
if(length(mono_cells) > 0){
  cds_mono <- order_cells(cds_mono, root_cells = mono_cells)
  cat("[Info] Root 设为 Monocyte, 数量:", length(mono_cells), "\n")
} else {
  cat("[Warn] 未检测到 Monocyte, 自动指定root.\n")
  cds_mono <- order_cells(cds_mono)
}

# (E1) 按子类着色
p_traj_subtype <- plot_cells(
  cds_mono,
  color_cells_by = "manual_annotation_mono",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Trajectory: Monocyte/Macrophage/DC (Monocyte Root) - by Subtype") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
ggsave("Integrated_Mono_Traj_Subtype.png", p_traj_subtype, width = 9, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_Mono_Traj_Subtype.png\n")

# (E2) 按 pseudotime 着色
p_traj_pt <- plot_cells(
  cds_mono,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Pseudotime: Monocyte/Macrophage/DC (Monocyte Root)") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
ggsave("Integrated_Mono_Traj_Pseudotime.png", p_traj_pt, width = 8, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_Mono_Traj_Pseudotime.png\n")

# (E3) 按 group 着色
p_traj_gp <- plot_cells(
  cds_mono,
  color_cells_by = "group",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Trajectory: Monocyte/Macrophage/DC (Monocyte Root) - by group") +
  theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
ggsave("Integrated_Mono_Traj_Group.png", p_traj_gp, width = 7, height = 6, dpi = 300, bg = "transparent")
cat("[保存] Integrated_Mono_Traj_Group.png\n")

# 分支差异基因分析 + fold_change
if(!file.exists("Integrated_Mono_diff_test_res.rds")){
  diff_test_res <- graph_test(cds_mono, neighbor_graph = "principal_graph", cores = 4)
  saveRDS(diff_test_res, "Integrated_Mono_diff_test_res.rds")
  cat("[保存] Integrated_Mono_diff_test_res.rds\n")
} else {
  diff_test_res <- readRDS("Integrated_Mono_diff_test_res.rds")
  cat("[加载] Integrated_Mono_diff_test_res.rds\n")
}
cat("[Info] diff_test_res 维度:", dim(diff_test_res), "\n")

mono_cells <- rownames(colData(cds_mono))[ colData(cds_mono)$manual_annotation_mono == "Monocyte" ]
other_cells <- rownames(colData(cds_mono))[ colData(cds_mono)$manual_annotation_mono != "Monocyte" ]
cat("[Info] Monocyte 数:", length(mono_cells), ", 其他数:", length(other_cells), "\n")

mono_means <- rowMeans(assay(cds_mono, "counts")[, mono_cells, drop = FALSE] + 1)
other_means <- rowMeans(assay(cds_mono, "counts")[, other_cells, drop = FALSE] + 1)
fc_df <- data.frame(
  gene_short_name      = rownames(assay(cds_mono, "counts")),
  mean_expr_mono       = mono_means,
  mean_expr_other      = other_means,
  fold_change          = other_means / mono_means,
  log2_fc              = log2(other_means / mono_means)
)
merged_table <- diff_test_res %>% left_join(fc_df, by = "gene_short_name")
res_fc_sorted <- subset(merged_table, p_value < 1e-3)
res_fc_sorted <- res_fc_sorted[order(res_fc_sorted$fold_change, decreasing = TRUE), ]
cat("[Info] p<1e-3 =>", nrow(res_fc_sorted), "genes.\n")
topN <- min(50, nrow(res_fc_sorted))
strict_genes <- res_fc_sorted$gene_short_name[1:topN]
cat("[Info] 选取 top", topN, "基因 (Others vs Monocyte) 用于可视化.\n")
write.csv(res_fc_sorted, "Integrated_Mono_TopGenes_Strict.csv", row.names = FALSE)
writeLines(strict_genes, "Integrated_Mono_TopGenes_Strict.txt")

# 伪时序热图: 分bin + 均值平滑 + GAM 拟合
ptime_vec <- pseudotime(cds_mono)
finite_ptime <- ptime_vec[is.finite(ptime_vec)]
ptime_vec[!is.finite(ptime_vec)] <- max(finite_ptime, na.rm = TRUE)
df_cells <- data.frame(
  cell = colnames(cds_mono),
  group = colData(cds_mono)$group,
  ptime = ptime_vec,
  mono_subtype = colData(cds_mono)$manual_annotation_mono,
  stringsAsFactors = FALSE
)
df_ctrl <- df_cells %>% filter(group == "Control") %>% arrange(ptime)
df_pd   <- df_cells %>% filter(group == "PD") %>% arrange(ptime)
cat("Control组细胞数:", nrow(df_ctrl), "\n")
cat("PD组细胞数:", nrow(df_pd), "\n")

expr_mat <- as.matrix(assay(cds_mono, "counts"))
expr_mat <- log2(expr_mat + 1)
valid_genes <- intersect(strict_genes, rownames(expr_mat))
cat("[Info] 最终有效基因数量:", length(valid_genes), "\n")
expr_mat <- expr_mat[valid_genes, , drop = FALSE]

bin_avg_expr <- function(df_sub, expr_mat_sub, bin_num = 200, prefix = "C") {
  df_sub$ptime_bin <- ntile(df_sub$ptime, bin_num)
  tmp_df <- as.data.frame(t(expr_mat_sub))
  tmp_df$cell <- rownames(tmp_df)
  tmp_df <- tmp_df %>% inner_join(df_sub[, c("cell","ptime_bin","ptime","mono_subtype")], by = "cell")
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
        ct_tab <- table(mono_subtype)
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
res_ctrl <- bin_avg_expr(df_ctrl, expr_mat_ctrl, bin_num = 200, prefix = "C")
expr_mat_pd <- expr_mat[, df_pd$cell, drop = FALSE]
res_pd <- bin_avg_expr(df_pd, expr_mat_pd, bin_num = 200, prefix = "P")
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
  column_title = "Integrated_Mono Control vs PD (each 200 bins)"
)
png("Integrated_Mono_Heatmap_Bin_ControlPD_withAnnotation.png", 
    width = 7, height = 6, units = "in", res = 300, bg = "transparent")
draw(ht)
dev.off()
cat("\n[完成] Integrated_Mono_Heatmap_Bin_ControlPD_withAnnotation.png\n")

# GAM 平滑拟合 + 差异热图
mat_ctrl <- bin_avg_mat[, 1:200, drop = FALSE]
mat_pd   <- bin_avg_mat[, 201:400, drop = FALSE]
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
  col = list(bin_type = c("Ctrl_fitted"="dodgerblue","PD_fitted"="firebrick","Diff"="darkgreen"))
)
split_factor <- rep(c("Control","PD","Diff"), each = 200)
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
  column_title = "Integrated_Mono Model-fitted (Control / PD / Diff)",
  row_names_gp = gpar(fontsize = 8)
)
png("Integrated_Mono_Heatmap_Bin_ControlPD_modelFitted.png",
    width = 6, height = 6, units = "in", res = 300, bg = "transparent")
draw(ht2)
dev.off()
cat("\n[完成] Integrated_Mono_Heatmap_Bin_ControlPD_modelFitted.png\n")

# Top8基因在伪时序中的表达趋势图
n_pick <- min(8, length(strict_genes))
some_genes <- strict_genes[1:n_pick]
cat("[Info] Top8 基因:\n")
print(some_genes)
if (length(some_genes) > 0) {
  p_mono <- plot_genes_in_pseudotime(
    cds_mono[some_genes, ],
    color_cells_by = "manual_annotation_mono",
    min_expr = 0.1,
    ncol = 4
  ) +
  scale_color_manual(values = c(
    "Monocyte"        = "#F3BE76",
    "M1_macrophage"   = "#F09D47",
    "M2_macrophage"   = "#E07450",
    "Dendritic_cell"  = "#D1A497"
  )) +
    theme_bw(base_size = 14) +
    ggtitle("Integrated_Mono_Top8 Genes in Pseudotime (by Subtype)") +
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
  ggsave("Integrated_Mono_Top8Genes_in_Pseudotime_bySubtype.png",
         plot = p_mono,
         width = 12,
         height = 8,
         dpi = 300,
         bg = "transparent")
  cat("[保存] Integrated_Mono_Top8Genes_in_Pseudotime_bySubtype.png\n")
  
  p_mono2 <- plot_genes_in_pseudotime(
    cds_mono[some_genes, ],
    color_cells_by = "group",
    min_expr = 0.1,
    ncol = 4
  ) +
    scale_color_manual(values = c("Control"="dodgerblue","PD"="firebrick")) +
    theme_bw(base_size = 14) +
    ggtitle("Integrated_Mono_Top8 Genes in Pseudotime (by group)") +
    theme(plot.title = element_text(hjust = 0.5), aspect.ratio = 2)
  ggsave("Integrated_Mono_Top8Genes_in_Pseudotime_byGroup.png",
         p_mono2,
         width = 10,
         height = 8,
         dpi = 300,
         bg = "transparent")
  cat("[保存] Integrated_Mono_Top8Genes_in_Pseudotime_byGroup.png\n")
} else {
  cat("[Info] 无基因可绘制 (some_genes 为空)\n")
}

# 可选：移除生成的PNG文件白色背景
library(magick)

png_files <- c(
  "Integrated_Mono_Composition_StackedBar.png",
  "Integrated_Mono_Traj_Subtype.png",
  "Integrated_Mono_Traj_Pseudotime.png",
  "Integrated_Mono_Traj_Group.png",
  "Integrated_Mono_Heatmap_Bin_ControlPD_withAnnotation.png",
  "Integrated_Mono_Heatmap_Bin_ControlPD_modelFitted.png",
  "Integrated_Mono_Top8Genes_in_Pseudotime_bySubtype.png",
  "Integrated_Mono_Top8Genes_in_Pseudotime_byGroup.png"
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
cat("\n=== [完成] Monocyte/Macrophage/DC 伪时序分析（Monocyte 为 root），M1/M2 区分已示例，流程与之前一致 ===\n")
