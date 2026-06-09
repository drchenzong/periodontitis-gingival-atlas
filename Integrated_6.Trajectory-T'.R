############################################
# 完整代码：提取 T 细胞、重新聚类、自动注释、计算 Marker 并保存
#         + 分析手动注释 + 绘制分组堆叠条形图 + 统计检验 + 伪时序分析（含热图、平滑拟合及Top8基因）
#         所有输出文件名均以 "Integrated_T_" 开头，且不包含 Plasma_cell/Memory_T_cell
############################################

rm(list = ls())
gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

##############################
# STEP1: 读取整合对象并提取 T 细胞子集
##############################
library(Seurat)
library(dplyr)
library(SingleR)
library(celldex)
library(ggplot2)
library(stringr)

combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
DefaultAssay(combined_obj) <- "RNA"
cat("[Info] 整合对象细胞数：", ncol(combined_obj), "\n")

# 根据全局 celltype 筛选 T 细胞（名称可根据实际数据调整）
tcell_types <- c("Cytotoxic_T_cell", "Helper_T_cell", "Regulatory_T_cell")
tcell_obj <- subset(combined_obj, subset = celltype %in% tcell_types)
cat("[Info] 提取 T 细胞数：", ncol(tcell_obj), "\n")

##############################
# STEP2: 对 T 细胞重新聚类（统一聚类）
##############################
tcell_obj <- NormalizeData(tcell_obj)
tcell_obj <- FindVariableFeatures(tcell_obj, selection.method = "vst", nfeatures = 2000)
tcell_obj <- ScaleData(tcell_obj)
tcell_obj <- RunPCA(tcell_obj, features = VariableFeatures(tcell_obj))
# 可通过 ElbowPlot 检查PC数量
ElbowPlot(tcell_obj, ndims = 20)
dims_use <- 1:20

tcell_obj <- FindNeighbors(tcell_obj, dims = dims_use)
tcell_obj <- FindClusters(tcell_obj, resolution = 1)
tcell_obj <- RunUMAP(tcell_obj, dims = dims_use)
tcell_obj$Tcell_cluster <- Idents(tcell_obj)
cat("[Info] T细胞重新聚类完成，聚类数：\n")
print(table(tcell_obj$Tcell_cluster))

##############################
# STEP3: 自动注释 T 细胞聚类（SingleR）
##############################
expr_mat <- as.matrix(GetAssayData(tcell_obj, slot = "data"))

# 3.1 HumanPrimaryCellAtlasData 注释
ref_atlas <- HumanPrimaryCellAtlasData()
res_atlas <- SingleR(
  test = expr_mat,
  ref = ref_atlas,
  clusters = tcell_obj$Tcell_cluster,
  labels = ref_atlas$label.fine
)
res_atlas$labels <- gsub("cells$", "cell", res_atlas$labels)
atlas_anno <- res_atlas$labels
names(atlas_anno) <- levels(tcell_obj$Tcell_cluster)
anno_atlas <- atlas_anno[as.character(tcell_obj$Tcell_cluster)]
names(anno_atlas) <- colnames(tcell_obj)
tcell_obj <- AddMetaData(tcell_obj, metadata = anno_atlas, col.name = "atlas_anno")

# 3.2 BlueprintEncodeData 注释
ref_blueprint <- BlueprintEncodeData()
res_blueprint <- SingleR(
  test = expr_mat,
  ref = ref_blueprint,
  clusters = tcell_obj$Tcell_cluster,
  labels = ref_blueprint$label.fine
)
res_blueprint$labels <- gsub("cells$", "cell", res_blueprint$labels)
blueprint_anno <- res_blueprint$labels
names(blueprint_anno) <- levels(tcell_obj$Tcell_cluster)
anno_blueprint <- blueprint_anno[as.character(tcell_obj$Tcell_cluster)]
names(anno_blueprint) <- colnames(tcell_obj)
tcell_obj <- AddMetaData(tcell_obj, metadata = anno_blueprint, col.name = "blueprint_anno")

# 3.3 MonacoImmuneData 注释
ref_monaco <- MonacoImmuneData()
res_monaco <- SingleR(
  test = expr_mat,
  ref = ref_monaco,
  clusters = tcell_obj$Tcell_cluster,
  labels = ref_monaco$label.fine
)
res_monaco$labels <- gsub("cells$", "cell", res_monaco$labels)
monaco_anno <- res_monaco$labels
names(monaco_anno) <- levels(tcell_obj$Tcell_cluster)
anno_monaco <- monaco_anno[as.character(tcell_obj$Tcell_cluster)]
names(anno_monaco) <- colnames(tcell_obj)
tcell_obj <- AddMetaData(tcell_obj, metadata = anno_monaco, col.name = "monaco_anno")

# 3.4 NovershternHematopoieticData 注释
ref_novershtern <- NovershternHematopoieticData()
res_novershtern <- SingleR(
  test = expr_mat,
  ref = ref_novershtern,
  clusters = tcell_obj$Tcell_cluster,
  labels = ref_novershtern$label.fine
)
res_novershtern$labels <- gsub("cells$", "cell", res_novershtern$labels)
novershtern_anno <- res_novershtern$labels
names(novershtern_anno) <- levels(tcell_obj$Tcell_cluster)
anno_novershtern <- novershtern_anno[as.character(tcell_obj$Tcell_cluster)]
names(anno_novershtern) <- colnames(tcell_obj)
tcell_obj <- AddMetaData(tcell_obj, metadata = anno_novershtern, col.name = "novershtern_anno")

##############################
# STEP4: 汇总自动注释结果
##############################
annotation_summary <- tcell_obj@meta.data %>%
  group_by(Tcell_cluster) %>%
  summarise(
    Atlas       = paste(unique(atlas_anno), collapse = ", "),
    Blueprint   = paste(unique(blueprint_anno), collapse = ", "),
    Monaco      = paste(unique(monaco_anno), collapse = ", "),
    Novershtern = paste(unique(novershtern_anno), collapse = ", ")
  )
print(annotation_summary, n = Inf)
write.csv(annotation_summary, "Integrated_Tcell_cluster_annotation_summary.csv", row.names = FALSE)
cat("[Info] 自动注释汇总已保存为 Integrated_Tcell_cluster_annotation_summary.csv\n")

##############################
# STEP5: 计算每个 T 细胞聚类的 Marker 基因
##############################
Idents(tcell_obj) <- tcell_obj$Tcell_cluster
markers_T <- FindAllMarkers(
  tcell_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
write.csv(markers_T, "Integrated_Tcell_cluster_Marker_Genes.csv", row.names = FALSE)
cat("[Info] T细胞每个聚类的 Marker 基因已保存为 Integrated_Tcell_cluster_Marker_Genes.csv\n")

##############################
# STEP6: 保存重新聚类及自动注释后的 T 细胞对象
##############################
saveRDS(tcell_obj, "Integrated_Tcell_reclustered_auto_annotated.rds")
cat("[Info] T细胞重新聚类和自动注释对象已保存为 Integrated_Tcell_reclustered_auto_annotated.rds\n")

############################################
# 第二部分：基于 Marker 结果对 T细胞聚类进行分化时序手动注释
############################################

rm(list = ls())
gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(dplyr)
library(stringr)

tcell_obj <- readRDS("Integrated_Tcell_reclustered_auto_annotated.rds")
cat("[Info] T细胞对象细胞数：", ncol(tcell_obj), "\n")
cat("[Info] T细胞聚类结果分布：\n")
print(table(tcell_obj$Tcell_cluster))

markers_df <- read.csv("Integrated_Tcell_cluster_Marker_Genes.csv", stringsAsFactors = FALSE)
cat("[Info] Marker 文件中前几行：\n")
print(head(markers_df))


library(dplyr)

# 定义各状态的 marker 集合
naive_markers <- c("CCR7", "TCF7", "SELL")
early_activation_markers <- c("CD69", "IL2RA")
effector_markers <- c("GZMB", "PRF1", "IFNG", "NKG7")
memory_markers <- c("IL7R", "CD45RO")
proliferation_markers <- c("MKI67", "TOP2A")
exhaustion_markers <- c("PDCD1", "LAG3", "TIM3", "HAVCR2")

# 根据 markers_df 中每个簇中出现的 marker 基因数量统计各状态的计数
cluster_summary <- markers_df %>%
  group_by(cluster) %>%
  summarise(
    naive_count = sum(gene %in% naive_markers),
    early_act_count = sum(gene %in% early_activation_markers),
    effector_count = sum(gene %in% effector_markers),
    memory_count = sum(gene %in% memory_markers),
    proliferative_count = sum(gene %in% proliferation_markers),
    exhaustion_count = sum(gene %in% exhaustion_markers)
  )

cat("[Info] 各聚类 marker 计数汇总：\n")
print(cluster_summary, n = Inf)

# 对每个聚类构造一个包含所有状态计数的列表，并自动生成注释标签
manual_map_df <- cluster_summary %>%
  rowwise() %>%
  mutate(
    counts = list(c(
      Naive_T_cell = naive_count,
      Early_activated_T_cell = early_act_count,
      Effector_T_cell = effector_count,
      Memory_T_cell = memory_count,
      Proliferating_T_cell = proliferative_count,
      Exhausted_T_cell = exhaustion_count
    )),
    max_count = max(unlist(counts)),
    matched_types = list(names(which(unlist(counts) == max_count))),
    manual_label = paste(unlist(matched_types), collapse = "/")
  ) %>%
  ungroup()

cat("[Info] 每个聚类的自动判断结果：\n")
print(manual_map_df, n = Inf, width = Inf)

# 为了保存 CSV 文件，需要将 list 类型的列转换为字符型
manual_map_df2 <- manual_map_df %>%
  mutate(
    counts = sapply(counts, toString),
    matched_types = sapply(matched_types, toString)
  )

write.csv(manual_map_df2, file = "manual_map_df.csv", row.names = FALSE)



# 手动唯一注释：这里我们，只保留6种
manual_annotation <- c(
  "0" = "Early_activated_T_cell",
  "1" = "Naive_T_cell",
  "2" = "Effector_T_cell",
  "3" = "Effector_T_cell",
  "4" = "Early_activated_T_cell",
  "5" = "Early_activated_T_cell",
  "6" = "Plasma_cell",  
  "7" = "Memory_T_cell",
  "8" = "Effector_T_cell",
  "9" = "Early_activated_T_cell",
  "10" = "Effector_T_cell",
  "11" = "Memory_T_cell",
  "12" = "Erythrocyte",
  "13" = "Naive_T_cell",
  "14" = "Memory_T_cell",
  "15" = "Effector_T_cell",
  "16" = "Erythrocyte",
  "17" = "Effector_T_cell",
  "18" = "Proliferating_T_cell",
  "19" = "Early_activated_T_cell",
  "20" = "Dendritic_cell",
  "21" = "Mast_cell"
)
manual_anno_manual <- manual_annotation[ as.character(tcell_obj$Tcell_cluster) ]
names(manual_anno_manual) <- colnames(tcell_obj)
tcell_obj <- AddMetaData(tcell_obj, metadata = manual_anno_manual, col.name = "manual_annotation_manual")
cat("[Info] 手动注释结果已保存到 'manual_annotation_manual'，请检查：\n")
print(table(tcell_obj$manual_annotation_manual, useNA = "ifany"))

saveRDS(tcell_obj, "Integrated_Tcell_reclustered_manual_annotated.rds")
cat("[Info] 手动注释后的 T细胞对象已保存为 Integrated_Tcell_reclustered_manual_annotated.rds\n")

############################################
# 第三部分：可视化 Control vs PD 两组 T 细胞构成 + 统计学比较
#         （只保留 6 种，彻底排除 NA 和其他多余类型）
############################################

rm(list = ls())
gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(dplyr)
library(ggplot2)
library(stringr)

# 读入带手动注释的对象
tcell_obj <- readRDS("Integrated_Tcell_reclustered_manual_annotated.rds")
cat("[Info] 加载对象后细胞数:", ncol(tcell_obj), "\n")
cat("[Info] 手动注释 'manual_annotation_manual' 的分布:\n")
print(table(tcell_obj$manual_annotation_manual, useNA = "ifany"))

# 构建只包含6种有效细胞的子集（排除 NA 和其他非目标细胞）
target_6 <- c(
  "Early_activated_T_cell",
  "Effector_T_cell",
  "Exhausted_T_cell",
  "Memory_T_cell",
  "Naive_T_cell",
  "Proliferating_T_cell"
)
tcell_obj_sub <- subset(x = tcell_obj, subset = manual_annotation_manual %in% target_6)
cat("[Info] 新子集 tcell_obj_sub 细胞数:", ncol(tcell_obj_sub), "\n")
cat("[Info] 手动注释类型分布(无NA):\n")
print(table(tcell_obj_sub@meta.data$manual_annotation_manual, useNA = "ifany"))

# 绘制堆叠条形图
df_sub <- tcell_obj_sub@meta.data
if (!is.factor(df_sub$manual_annotation_manual)) {
  df_sub$manual_annotation_manual <- factor(df_sub$manual_annotation_manual)
}
manual_summary_by_group <- df_sub %>%
  group_by(group, manual_annotation_manual) %>%
  summarise(Count = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(Percentage = round(Count / sum(Count) * 100, 1))
cat("\n[Info] 6种 T 细胞在 Control vs PD 的数量和比例:\n")
print(manual_summary_by_group, n = Inf)

my_colors <- c(
  "Early_activated_T_cell" = "#4B0082",
  "Effector_T_cell"        = "#5A4FCF",
  "Exhausted_T_cell"       = "#6F5FD1",
  "Memory_T_cell"          = "#877FD4",
  "Naive_T_cell"           = "#9C9ED6",
  "Proliferating_T_cell"   = "#B3BED8"
)

p_bar <- ggplot(manual_summary_by_group, aes(x = group, y = Count, fill = manual_annotation_manual)) +
  geom_bar(stat = "identity", position = "fill", width = 0.8) +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(breaks = names(my_colors), values = my_colors) +
  theme_minimal(base_size = 16) +
  labs(title = "T cell Composition in Control vs PD (6 types only)",
       x = "Group", y = "Percentage", fill = "T cell State") +
  theme(plot.background = element_rect(fill = "transparent", color = NA))
ggsave("Integrated_T_6Types_StackedBar.png",
       p_bar, width = 6.1, height = 5, dpi = 300, bg = "transparent")
cat("[Info] 条形图已生成: Integrated_T_6Types_StackedBar.png\n")


# 统计学比较：卡方 & Fisher
my_table <- table(df_sub$group, df_sub$manual_annotation_manual)
chisq_res <- chisq.test(my_table)
cat("\n[整体卡方检验] p.value:", chisq_res$p.value, "\n")
sink("Integrated_T_6Types_ChiSquare_Test.txt")
print(chisq_res)
sink()
unique_states <- unique(df_sub$manual_annotation_manual)
fisher_list <- data.frame(Tcell_State = character(), p.value = numeric(), odds_ratio = numeric(), stringsAsFactors = FALSE)
group_vec <- as.character(df_sub$group)
ctrl_total <- sum(group_vec == "Control")
pd_total   <- sum(group_vec == "PD")
for(st in unique_states) {
  ctrl_count <- sum(group_vec == "Control" & df_sub$manual_annotation_manual == st)
  pd_count   <- sum(group_vec == "PD" & df_sub$manual_annotation_manual == st)
  mat <- matrix(c(ctrl_count, ctrl_total - ctrl_count,
                  pd_count, pd_total - pd_count),
                nrow = 2, byrow = TRUE)
  ft <- fisher.test(mat)
  fisher_list <- rbind(fisher_list, data.frame(
    Tcell_State = st, p.value = ft$p.value, odds_ratio = ft$estimate
  ))
}
fisher_list$adj.p.value <- p.adjust(fisher_list$p.value, method = "fdr")
fisher_list <- fisher_list[order(fisher_list$p.value), ]
cat("\n[分组逐对 Fisher 检验结果]:\n")
print(fisher_list)
write.csv(fisher_list, "Integrated_T_6Types_FisherTest.csv", row.names = FALSE)
cat("[Info] Fisher 检验结果已保存: Integrated_T_6Types_FisherTest.csv\n")
cat("\n=== [完成: 不含NA的6种T细胞分析] ===\n")

############################################
# 第四部分：伪时序分析（仅保留 6 种细胞、Naive_T_cell 为 root）
############################################

rm(list = ls())
gc()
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
  library(magick)
  library(mgcv)
})

cat("\n=== [Naive_T_cell as Root] Pseudotime Analysis 开始 ===\n")

# A) 读取手动注释后的 T 细胞对象，并过滤掉 NA（仅保留6种细胞）
tcell_obj <- readRDS("Integrated_Tcell_reclustered_manual_annotated.rds")
cat("[Info] 原始 T细胞对象细胞数:", ncol(tcell_obj), "\n")
valid_cells <- rownames(tcell_obj@meta.data)[!is.na(tcell_obj@meta.data$manual_annotation_manual)]
tcell_obj_sub <- subset(x = tcell_obj, cells = valid_cells)
cat("[Info] 过滤后 T细胞对象细胞数:", ncol(tcell_obj_sub), "\n")
print(table(tcell_obj_sub@meta.data$manual_annotation_manual, useNA = "ifany"))

# B) 选取用于伪时序分析的目标细胞（仅保留6种，不含 Plasma_cell/Memory_T_cell）
target_states <- c("Naive_T_cell", "Early_activated_T_cell", "Memory_T_cell",
                   "Effector_T_cell", "Proliferating_T_cell", "Exhausted_T_cell")
t_sub_obj <- subset(tcell_obj_sub, subset = manual_annotation_manual %in% target_states)
cat("[Info] 仅保留目标细胞后，细胞数:", ncol(t_sub_obj), "\n")
print(table(t_sub_obj@meta.data$manual_annotation_manual))

# C) 构建 Monocle3 CDS 对象
DefaultAssay(t_sub_obj) <- "RNA"
data_mat <- GetAssayData(t_sub_obj, assay = "RNA", slot = "counts")
cell_metadata <- t_sub_obj@meta.data
gene_annotation <- data.frame(
  gene_short_name = rownames(data_mat),
  row.names = rownames(data_mat)
)
cds_t <- new_cell_data_set(
  expression_data = data_mat,
  cell_metadata = cell_metadata,
  gene_metadata = gene_annotation
)

# D) 预处理、降维、聚类和 learn_graph
cds_t <- preprocess_cds(cds_t, num_dim = 20)
cds_t <- reduce_dimension(cds_t, reduction_method = "UMAP")
cds_t <- cluster_cells(cds_t)
cds_t <- learn_graph(cds_t)
cat("[Info] learn_graph 完成。\n")

# E) 指定 Root = "Naive_T_cell"
naive_cells <- rownames(colData(cds_t))[ colData(cds_t)$manual_annotation_manual == "Naive_T_cell" ]
if(length(naive_cells) > 0){
  cds_t <- order_cells(cds_t, root_cells = naive_cells)
  cat("[Info] Root => Naive_T_cell, 细胞数:", length(naive_cells), "\n")
} else {
  cat("[Warn] 未检测到 Naive_T_cell, 将自动指定 root.\n")
  cds_t <- order_cells(cds_t)
}

# F) 轨迹图可视化（去除图中点的文字注释）
cat("\n--- (F) 伪时序轨迹图 ---\n")
# (F1) 按手动注释着色
p_traj_anno <- plot_cells(
  cds_t,
  color_cells_by = "manual_annotation_manual",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Trajectory: T cells (6 types) - by manual_annotation_manual") +
  theme(plot.title = element_text(hjust = 0.5))
p_traj_anno <- p_traj_anno + theme(aspect.ratio = 1)
ggsave("Integrated_T_6Types_Traj_ManualAnno.png",
       p_traj_anno, width = 9, height = 6, dpi = 300, bg = "transparent")

# (F2) 按 pseudotime 着色
p_traj_pt <- plot_cells(
  cds_t,
  color_cells_by = "pseudotime",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Pseudotime: T cells (6 types)") +
  theme(plot.title = element_text(hjust = 0.5))
p_traj_pt <- p_traj_pt + theme(aspect.ratio = 1)
ggsave("Integrated_T_6Types_Traj_Pseudotime.png", 
       p_traj_pt, width = 8, height = 6, dpi = 300, bg = "transparent")

# (F3) 按 group 着色
p_traj_gp <- plot_cells(
  cds_t,
  color_cells_by = "group",
  show_trajectory_graph = TRUE,
  cell_size = 1.2,
  trajectory_graph_segment_size = 1.0,
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE
) + theme_bw(base_size = 12) +
  ggtitle("Trajectory: T cells (6 types) - by group") +
  theme(plot.title = element_text(hjust = 0.5))
p_traj_gp <- p_traj_gp + theme(aspect.ratio = 1)
ggsave("Integrated_T_6Types_Traj_Group.png", 
       p_traj_gp, width = 7, height = 6, dpi = 300, bg = "transparent")


# G) 分支差异基因分析 + fold_change
cat("\n--- (G) 分支差异基因分析 ---\n")
if(!file.exists("Integrated_T_6Types_diff_test_res.rds")){
  diff_test_res <- graph_test(cds_t, neighbor_graph = "principal_graph", cores = 4)
  saveRDS(diff_test_res, "Integrated_T_6Types_diff_test_res.rds")
  cat("[保存] Integrated_T_6Types_diff_test_res.rds\n")
} else {
  diff_test_res <- readRDS("Integrated_T_6Types_diff_test_res.rds")
  cat("[加载] Integrated_T_6Types_diff_test_res.rds\n")
}
cat("[Info] diff_test_res 维度:", dim(diff_test_res), "\n")


# 修改后：比较 Naive_T_cell (作为 root) 与其他 T 细胞
root_cells <- rownames(colData(cds_t))[ colData(cds_t)$manual_annotation_manual == "Naive_T_cell" ]
other_cells <- rownames(colData(cds_t))[ colData(cds_t)$manual_annotation_manual != "Naive_T_cell" ]
cat("[Info] #Naive_T_cell:", length(root_cells), ", #Other_T_cells:", length(other_cells), "\n")

mat_counts <- assay(cds_t, "counts")
root_means <- rowMeans(mat_counts[, root_cells, drop = FALSE] + 1)
other_means <- rowMeans(mat_counts[, other_cells, drop = FALSE] + 1)

fc_df <- data.frame(
  gene_short_name = rownames(mat_counts),
  mean_expr_root = root_means,
  mean_expr_other = other_means,
  fold_change = other_means / root_means,
  log2_fc = log2(other_means / root_means)
)

merged_table <- diff_test_res %>% left_join(fc_df, by = "gene_short_name")
res_fc_sorted <- subset(merged_table, p_value < 1e-3)
res_fc_sorted <- res_fc_sorted[order(res_fc_sorted$fold_change, decreasing = TRUE), ]
cat("[Info] p<1e-3 =>", nrow(res_fc_sorted), "genes.\n")
topN <- min(50, nrow(res_fc_sorted))
strict_genes <- res_fc_sorted$gene_short_name[1:topN]
cat("[Info] 选取 top", topN, "基因 (Eff vs Naive) 供可视化.\n")
write.csv(res_fc_sorted, "Integrated_T_TopGenes_Strict.csv", row.names = FALSE)
writeLines(strict_genes, "Integrated_T_NaiveRoot_StrictGenes.txt")

# H) 伪时序热图 / 分bin + 模型拟合
cat("\n=== (H) 伪时序热图生成 ===\n")
ptime_vec <- pseudotime(cds_t)
finite_ptime <- ptime_vec[is.finite(ptime_vec)]
ptime_vec[!is.finite(ptime_vec)] <- max(finite_ptime, na.rm = TRUE)
df_cells <- data.frame(
  cell = colnames(cds_t),
  group = colData(cds_t)$group,
  ptime = ptime_vec,
  Tstate = colData(cds_t)$manual_annotation_manual,
  stringsAsFactors = FALSE
)
df_ctrl <- df_cells %>% filter(group == "Control") %>% arrange(ptime)
df_pd   <- df_cells %>% filter(group == "PD") %>% arrange(ptime)
cat("Control组细胞数:", nrow(df_ctrl), "\n")
cat("PD组细胞数:", nrow(df_pd), "\n")
topN <- 50
top_genes <- strict_genes[1:topN]
expr_mat <- assay(cds_t, "counts")
expr_mat <- as.matrix(expr_mat)
expr_mat <- log2(expr_mat + 1)
valid_genes <- intersect(top_genes, rownames(expr_mat))
cat("[Info] 最终有效基因数量:", length(valid_genes), "\n")
expr_mat <- expr_mat[valid_genes, , drop = FALSE]

# 定义分bin及均值计算函数
bin_avg_expr <- function(df_sub, expr_mat_sub, bin_num = 200, prefix = "C") {
  df_sub$ptime_bin <- ntile(df_sub$ptime, bin_num)
  tmp_df <- as.data.frame(t(expr_mat_sub))
  tmp_df$cell <- rownames(tmp_df)
  tmp_df <- tmp_df %>% inner_join(df_sub[, c("cell", "ptime_bin", "ptime", "Tstate")], by = "cell")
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
      majority_Tstate = {
        ct_tab <- table(Tstate)
        if(length(ct_tab) == 0) "NoCell" else names(ct_tab)[which.max(ct_tab)]
      },
      .groups = "drop"
    ) %>%
    tidyr::complete(ptime_bin = 1:bin_num,
                    fill = list(avg_ptime = NA_real_, majority_Tstate = "NoCell")) %>%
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
library(ggsci)
all_tstates <- unique(anno_combined$majority_Tstate)
tstate_colors <- pal_igv()(length(all_tstates))
names(tstate_colors) <- all_tstates
top_anno <- HeatmapAnnotation(
  Tstate = anno_combined$majority_Tstate,
  ptime  = anno_combined$avg_ptime,
  col = list(
    Tstate = tstate_colors,
    ptime = ptime_colfun
  ),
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
  column_title = "Integrated_T_ Control vs PD (each 200 bins)"
)
png("Integrated_T_Heatmap_Bin_ControlPD_withAnnotation.png", 
    width = 7, height = 6, units = "in", res = 300, bg = "transparent")
draw(ht)
dev.off()
cat("\n[完成] Integrated_T_Heatmap_Bin_ControlPD_withAnnotation.png\n")

# (H10) 对每个分组的 bin 表达做平滑拟合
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
  column_title = "Integrated_T_Model-fitted (Control / PD / Diff)",
  row_names_gp = gpar(fontsize = 8)
)
png("Integrated_T_Heatmap_Bin_ControlPD_modelFitted.png",
    width = 6, height = 6, units = "in", res = 300, bg = "transparent")
draw(ht2)
dev.off()
cat("\n[完成] Integrated_T_Heatmap_Bin_ControlPD_modelFitted.png\n")

# I) 绘制 Top8 基因在伪时序中的表达趋势图
my_colors <- c(
  "Early_activated_T_cell" = "#4B0082",
  "Effector_T_cell"        = "#5A4FCF",
  "Exhausted_T_cell"       = "#6F5FD1",
  "Memory_T_cell"          = "#877FD4",
  "Naive_T_cell"           = "#9C9ED6",
  "Proliferating_T_cell"   = "#B3BED8"
)


n_pick <- min(8, length(strict_genes))
some_genes <- strict_genes[1:n_pick]
cat("[Info] Top8 基因:\n")
print(some_genes)
if (length(some_genes) > 0) {
  p_tc <- plot_genes_in_pseudotime(
    cds_t[some_genes, ],
    color_cells_by = "manual_annotation_manual",
    min_expr = 0.1,
    ncol = 4
  ) +
    ################################################################################
  # 开始插入（覆盖原本的 scale_color_manual）
  scale_color_manual(values = my_colors) +
    ################################################################################
  theme_bw(base_size = 14) +
    ggtitle("Integrated_T_Top8 Genes in Pseudotime (by manual_annotation_manual)") +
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
  ggsave("Integrated_T_Top8Genes_in_Pseudotime_byManualAnno_8K_step26.png",
         p_tc, width = 12, height = 8, dpi = 300, bg = "transparent")
  cat("[保存] Integrated_T_Top8Genes_in_Pseudotime_byManualAnno_8K_step26.png\n")
  
  p_tc2 <- plot_genes_in_pseudotime(
    cds_t[some_genes, ],
    color_cells_by = "group",
    min_expr = 0.1,
    ncol = 4
  ) +
    scale_color_manual(values = c("Control" = "dodgerblue",
                                  "PD" = "firebrick")) +
    theme_bw(base_size = 14) +
    ggtitle("Integrated_T_Top8 Genes in Pseudotime (by group)") +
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
  ggsave("Integrated_T_Top8Genes_in_Pseudotime_byGroup_8K_step26.png",
         p_tc2, width = 10, height = 8, dpi = 300, bg = "transparent")
} else {
  cat("[Info] 无基因可绘制 (some_genes 为空)\n")
}
cat("[保存] Integrated_T_Top8Genes_in_Pseudotime_byGroup_8K_step26.png\n")

# J) 绘制 Top8 基因在伪时序中的表达趋势图 (与 model-fitted 的 Top50 一致)
top50_genes <- strict_genes
top50_in_mat <- intersect(rownames(mat_fitted_combined), top50_genes)
if(length(top50_in_mat) == 0){
  cat("Warning: 没有匹配到 top50 基因在 mat_fitted_combined 中，可能存在命名不一致！\n")
  top50_in_mat <- rownames(mat_fitted_combined)
}
mat_fitted_50 <- mat_fitted_combined[top50_in_mat, , drop = FALSE]
cat("[Info] mat_fitted_50 维度:", dim(mat_fitted_50), "\n")
mat_fitted_50_scaled <- t(scale(t(mat_fitted_50)))
mat_fitted_50_scaled[is.na(mat_fitted_50_scaled)] <- 0
diff_mat_50 <- mat_fitted_50_scaled[, 401:600, drop = FALSE]
early_avg <- rowMeans(diff_mat_50[, 1:50, drop = FALSE])
mid_avg <- rowMeans(diff_mat_50[, 51:100, drop = FALSE])
late_avg <- rowMeans(diff_mat_50[, 101:200, drop = FALSE])
df_diff <- data.frame(
  gene = rownames(diff_mat_50),
  early = early_avg,
  mid = mid_avg,
  late = late_avg,
  stringsAsFactors = FALSE
)
df_diff$maxAbs <- apply(df_diff[, c("early", "mid", "late")], 1, function(x) max(abs(x)))
df_diff <- df_diff[order(df_diff$maxAbs, decreasing = TRUE), ]
selected_8 <- head(df_diff$gene, 8)
cat("选出的8个基因:\n")
print(selected_8)
if(length(selected_8) == 0){
  stop("未选出任何基因，请检查筛选标准和数据！")
}
some_genes <- selected_8
p_tc2 <- plot_genes_in_pseudotime(
  cds_t[some_genes, ],
  color_cells_by = "group",
  min_expr = 0.1,
  ncol = 4
) +
  scale_color_manual(values = c("Control" = "dodgerblue", "PD" = "firebrick")) +
  theme_bw(base_size = 14) +
  ggtitle("Integrated_T_Final_Top8 Genes in Pseudotime (Eff vs Naive)") +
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
ggsave("Integrated_T_Final_Selected8_in_Pseudotime.png", p_tc2,
       width = 10, height = 8, dpi = 300, bg = "transparent")
cat("[完成] Integrated_T_Final_Selected8_in_Pseudotime.png\n")

# 最后：移除生成 PNG 文件的白色背景
library(magick)
png_files <- c(
  "Integrated_T_6Types_StackedBar.png",
  "Integrated_T_6Types_Traj_ManualAnno.png",
  "Integrated_T_6Types_Traj_Pseudotime.png",
  "Integrated_T_6Types_Traj_Group.png",
  "Integrated_T_Heatmap_Bin_ControlPD_withAnnotation.png",
  "Integrated_T_Heatmap_Bin_ControlPD_modelFitted.png",
  "Integrated_T_Top8Genes_in_Pseudotime_byManualAnno_8K_step26.png",
  "Integrated_T_Top8Genes_in_Pseudotime_byGroup_8K_step26.png",
  "Integrated_T_Final_Selected8_in_Pseudotime.png"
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

cat("\n=== [完成: 所有分析部分均已生成，且不含 Plasma_cell/Memory_T_cell] ===\n")
