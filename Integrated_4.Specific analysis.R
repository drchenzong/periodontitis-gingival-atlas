############################################
# 完整代码：整合免疫、TF、代谢、细胞死亡、ECM 分析及带细胞名称注释的 UMAP 图
############################################

rm(list=ls()); gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

# 加载所需包
library(Seurat)
library(ggplot2)
library(dplyr)
library(ggsci)
library(patchwork)
library(RColorBrewer)
library(viridis)
library(viridisLite)
library(ComplexHeatmap)
library(circlize)
library(dorothea)
library(viper)
library(igraph)
library(ggrepel)  # 用于 UMAP 注释文本

# 读取合并对象（包含 group 和 celltype 信息）
combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")

############################################
# STEP20: 免疫微环境分析
############################################

## (A) 免疫细胞构成堆叠条形图
cell_comp <- as.data.frame(table(combined_obj$group, combined_obj$celltype))
colnames(cell_comp) <- c("Group", "CellType", "Count")
cell_comp <- cell_comp %>% 
  group_by(Group) %>% 
  mutate(Percentage = Count/sum(Count)*100)

bar_plot <- ggplot(cell_comp, aes(x = Group, y = Percentage, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_viridis_d(option = "magma", direction = 1) +
  theme_minimal(base_size = 16) +
  labs(title = "Immune Cell Composition in Control vs PD",
       y = "% of Total Cells", x = "Group") +
  theme(
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.grid = element_line(color = "grey90"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
ggsave("Integrated_Immune_Cell_Composition.png", bar_plot,
       width = 10, height = 6, dpi = 300, bg = "transparent")


## (B) 免疫激活基因小提琴图（使用自定义 ggplot2 绘图）
# 常用免疫激活/炎症 marker（文献中常见）：IFNG, TNF, IL6, PDCD1
immune_genes <- c("IFNG", "TNF", "IL6", "PDCD1")
group_colors <- c("dodgerblue", "firebrick")  # Control: dodgerblue; PD: firebrick

for (gene in immune_genes) {
  plot_data <- FetchData(combined_obj, vars = c(gene, "group"))
  colnames(plot_data) <- c("Expression", "Group")  # 规范列名
  
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_vln <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = group_colors) +
    theme_minimal(base_size = 16) +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(title = paste("Expression of", gene),
         x = "Group", y = "Expression Level")
  outfile <- paste0("Integrated_Immune_Vln_", gene, ".png")
  ggsave(outfile, p_vln, width = 5, height = 5, dpi = 300, bg = "transparent")
}


## (C) 免疫检查点基因的 UMAP FeaturePlot
# 常用免疫检查点 marker：PDCD1, CTLA4, LAG3
checkpoint_genes <- c("PDCD1", "CTLA4", "LAG3")

# 如果 Seurat 对象中没有 "umap" 降维结果，则先运行 UMAP
if (!"umap" %in% names(combined_obj@reductions)) {
  message("UMAP 降维结果未找到，开始计算 UMAP ...")
  if (!"pca" %in% names(combined_obj@reductions)) {
    combined_obj <- RunPCA(combined_obj, npcs = 30)
  }
  combined_obj <- RunUMAP(combined_obj, dims = 1:20)
}

for (gene in checkpoint_genes) {
  p_feat <- FeaturePlot(
    combined_obj, 
    features = gene, 
    reduction = "umap", 
    cols = c("grey90", "#F806CC"),
    pt.size = 0.01,   # 点较小
    raster = FALSE    # 矢量输出
  ) + 
    theme_minimal(base_size = 16) +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(title = paste("UMAP of", gene))
  
  outfile <- paste0("Integrated_Immune_Checkpoint_", gene, ".png")
  ggsave(outfile, p_feat, width = 6, height = 5, dpi = 300, bg = "transparent")
}


############################################
# STEP21: 转录因子调控分析 (DoRothEA + VIPER)
############################################

gc()
data(dorothea_hs, package = "dorothea")
regulon_df <- dorothea_hs %>% filter(confidence %in% c("A", "B"))
target_genes <- unique(unlist(regulon_df$target))
sparse_expr <- GetAssayData(combined_obj, assay = "RNA", layer = "data")
common_genes <- intersect(rownames(sparse_expr), target_genes)
expr_mat_subset <- as.matrix(sparse_expr[common_genes, ])
regulon_list <- df2regulon(regulon_df)
tf_activity <- viper(expr_mat_subset, regulon_list, verbose = FALSE)
tf_activity_mat <- as.matrix(tf_activity)

# 按 group 求平均
cell_names <- colnames(tf_activity_mat)
group_info <- combined_obj@meta.data$group[match(cell_names, rownames(combined_obj@meta.data))]
unique_groups <- unique(group_info)
tf_activity_avg <- sapply(unique_groups, function(g) {
  rowMeans(tf_activity_mat[, group_info == g, drop = FALSE])
})
tf_activity_avg <- as.matrix(tf_activity_avg)
colnames(tf_activity_avg) <- unique_groups

# 选取 top 20 TF
tf_var <- apply(tf_activity_mat, 1, var)
top_tf <- names(sort(tf_var, decreasing = TRUE))[1:20]

# 绘制 TF 活性热图
div_cols <- colorRamp2(
  breaks = c(-1.7, 0, 2, 4, 5.6),
  colors = c("#313695", "dodgerblue", "#F5F5C3", "firebrick", "#67000D")
)

png("Integrated_TF_Activity_Heatmap_divergent.png",
    width  = 1200, height = 2000, res = 300, bg = "transparent")
Heatmap(
  tf_activity_avg[top_tf, ],
  name = "TF Activity (avg)",
  col  = div_cols,               # ← 用新的发散色带
  show_row_names       = TRUE,
  show_column_names    = TRUE,
  cluster_rows         = TRUE,
  cluster_columns      = FALSE,
  heatmap_legend_param = list(
    title  = "Activity (Z score)",
    at     = c(-2, 0, 2, 4, 6),
    labels = c("-2", "0", "2", "4", "6")
  ),
  use_raster = FALSE
)
dev.off()

# 绘制 TF 相关性网络图
library(igraph)
cor_mat <- cor(t(tf_activity_mat[top_tf, ]))
diag(cor_mat) <- 0
g <- graph_from_adjacency_matrix(cor_mat, mode = "undirected", weighted = TRUE, diag = FALSE)
g <- delete_edges(g, E(g)[weight < 0.5])

if (!all(c("Control", "PD") %in% colnames(tf_activity_avg))) {
  cat("警告：未检测到 'Control' 或 'PD' 列，节点颜色设为 skyblue。\n")
  node_colors <- rep("skyblue", length(top_tf))
} else {
  pd_vals <- tf_activity_avg[top_tf, "PD"]
  ctrl_vals <- tf_activity_avg[top_tf, "Control"]
  diff_vals <- pd_vals - ctrl_vals
  col_fun <- colorRamp2(c(min(diff_vals), 0, max(diff_vals)),
                        c("dodgerblue", "white", "firebrick"))
  node_colors <- col_fun(diff_vals)
}

png("Integrated_TF_Correlation_Network.png", width = 1200, height = 2000, res = 300, bg = "transparent")
plot(
  g,
  vertex.label.cex = 0.7,
  vertex.label.color = "black",
  vertex.size = 25,
  vertex.label = top_tf,
  vertex.color = node_colors,
  edge.width = E(g)$weight * 2,
  main = "TF Correlation Network\n(Node color: PD - Control difference)"
)
legend("topright",
       legend = c("Lower in PD", "No difference", "Higher in PD"),
       pch = 19,
       col = c("dodgerblue", "white", "firebrick"),
       pt.cex = 1.2, cex = 0.9, bty = "n")
dev.off()

# 额外：为 TF 活性选取 top_tf 中前 5 个绘制小提琴图（风格同免疫那样）
tf_violin_genes <- top_tf[1:5]
for (gene in tf_violin_genes) {
  tf_data <- data.frame(
    Activity = tf_activity_mat[gene, ],
    Group = combined_obj@meta.data$group
  )
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_tf_vln <- ggplot(tf_data, aes(x = Group, y = Activity, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = group_colors) +
    theme_minimal(base_size = 16) +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(title = paste("TF Activity of", gene),
         x = "Group", y = "Activity")
  outfile <- paste0("Integrated_TF_Vln_", gene, ".png")
  ggsave(outfile, p_tf_vln, width = 5, height = 5, dpi = 300, bg = "transparent")
}


############################################
# STEP22: 代谢分析
############################################

# 糖酵解 marker：HK1, HK2, PFKL, ALDOA, GAPDH, PGK1, ENO1, PKM
glycolysis_genes <- c("HK1", "HK2", "PFKL", "ALDOA", "GAPDH", "PGK1", "ENO1", "PKM")
# TCA 循环 marker：CS, ACLY, IDH3A, OGDH, SUCLG1, SDHA
tca_genes <- c("CS", "ACLY", "IDH3A", "OGDH", "SUCLG1", "SDHA")
# 线粒体 marker：以"MT-"开头的基因（自动搜索）
mito_genes <- grep("^MT-", rownames(combined_obj), value = TRUE)

## 1) 分别对每个代谢基因绘制小提琴图
##    以便查看各基因在不同分组（Control vs PD）之间的表达差异

# 糖酵解基因逐个绘制
for (gene in glycolysis_genes) {
  plot_data <- FetchData(combined_obj, vars = c(gene, "group"))
  colnames(plot_data) <- c("Expression", "Group")
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_vln_gly <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = c("dodgerblue", "firebrick")) +
    theme_minimal(base_size = 16) +
    labs(title = paste("Expression of", gene, "(Glycolysis)"),
         x = "Group", y = "Expression Level") +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  outfile <- paste0("Integrated_Metabolic_Glycolysis_", gene, ".png")
  ggsave(outfile, p_vln_gly, width = 5, height = 5, dpi = 300, bg = "transparent")
}

# TCA 循环基因逐个绘制
for (gene in tca_genes) {
  plot_data <- FetchData(combined_obj, vars = c(gene, "group"))
  colnames(plot_data) <- c("Expression", "Group")
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_vln_tca <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = c("dodgerblue", "firebrick")) +
    theme_minimal(base_size = 16) +
    labs(title = paste("Expression of", gene, "(TCA)"),
         x = "Group", y = "Expression Level") +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  outfile <- paste0("Integrated_Metabolic_TCA_", gene, ".png")
  ggsave(outfile, p_vln_tca, width = 5, height = 5, dpi = 300, bg = "transparent")
}

# 线粒体基因（以 "MT-" 开头）示例：由于基因数较多，可自行取 top N
# 若全部绘制，请谨慎，因为图可能过多
mt_genes_top10 <- head(mito_genes, 10)  # 这里仅示例绘制前 10 个
for (gene in mt_genes_top10) {
  plot_data <- FetchData(combined_obj, vars = c(gene, "group"))
  colnames(plot_data) <- c("Expression", "Group")
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_vln_mt <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = c("dodgerblue", "firebrick")) +
    theme_minimal(base_size = 16) +
    labs(title = paste("Expression of", gene, "(Mitochondria)"),
         x = "Group", y = "Expression Level") +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  outfile <- paste0("Integrated_Metabolic_Mito_", gene, ".png")
  ggsave(outfile, p_vln_mt, width = 5, height = 5, dpi = 300, bg = "transparent")
}

## 2) 同时计算并可视化各代谢通路的 ModuleScore（可保留概览）
combined_obj <- AddModuleScore(combined_obj, features = list(Glycolysis = glycolysis_genes), name = "Glycolysis")
combined_obj <- AddModuleScore(combined_obj, features = list(TCA = tca_genes), name = "TCA")
combined_obj <- AddModuleScore(combined_obj, features = list(Mito = mito_genes), name = "Mitochondria")

metabolic_feats <- c("Glycolysis1", "TCA1", "Mitochondria1")
metabolic_names <- c("Glycolysis Score", "TCA Score", "Mitochondrial Score")

# (A) 模块评分小提琴图
group_colors <- c("dodgerblue", "firebrick")  # Control: dodgerblue; PD: firebrick
for (i in seq_along(metabolic_feats)) {
  plot_data <- FetchData(combined_obj, vars = c(metabolic_feats[i], "group"))
  colnames(plot_data) <- c("Score", "Group")
  p_met_vln <- ggplot(plot_data, aes(x = Group, y = Score, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = group_colors) +
    theme_minimal(base_size = 16) +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(title = metabolic_names[i], x = "Group", y = "Score")
  outfile <- paste0("Integrated_Metabolic_Vln_", metabolic_feats[i], ".png")
  ggsave(outfile, p_met_vln, width = 5, height = 5, dpi = 300, bg = "transparent")
}

# (B) 模块评分 FeaturePlot
for (i in seq_along(metabolic_feats)) {
  feat <- metabolic_feats[i]
  p_feat <- FeaturePlot(
    combined_obj, features = feat, reduction = "umap",
    cols = c("grey90", "#FA5A5A"), pt.size = 0.01, raster = FALSE
  ) +
    theme_minimal(base_size = 16) +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA)
    ) +
    labs(title = metabolic_names[i])
  outfile <- paste0("Integrated_Metabolic_", feat, ".png")
  ggsave(outfile, p_feat, width = 6, height = 5, dpi = 300, bg = "transparent")
}

# (C) 模块评分热图（分组平均）
metabolism_scores <- FetchData(combined_obj, vars = c("Glycolysis1", "TCA1", "Mitochondria1", "group"))
metabolism_scores <- metabolism_scores %>% group_by(group) %>% summarise_all(mean)
met_matrix <- as.matrix(metabolism_scores[,-1])
rownames(met_matrix) <- metabolism_scores$group

# 定义明确断点和颜色
div_cols_met <- colorRamp2(
  breaks = c(0, 0.3, 1, 2, 2.5),
  colors = c("#313695", "dodgerblue", "#F5F5C3", "firebrick", "#67000D")
)

png("Integrated_Metabolic_ModuleScores_Heatmap.png", width = 1000, height = 600, res = 300, bg = "transparent")
Heatmap(
  met_matrix,
  name = "Score",
  col  = div_cols_met,
  cluster_rows    = FALSE,
  cluster_columns = FALSE,
  heatmap_legend_param = list(
    title  = "Module Score",
    at     = c(0, 0.5, 1, 1.5, 2),
    labels = c("0", "0.5", "1", "1.5", "2")
  ),
  use_raster = FALSE
)
dev.off()

############################################
# STEP23: 细胞死亡分析（凋亡、焦亡、铁死亡）
############################################

# 常用细胞凋亡 marker：CASP3, CASP8, BAX, BCL2
apoptosis_genes <- c("CASP3", "CASP8", "BAX", "BCL2")
# 常用焦亡 marker：GSDMD, CASP1, IL1B
pyroptosis_genes <- c("GSDMD", "CASP1", "IL1B")
# 常用铁死亡 marker：GPX4, ACSL4, SLC7A11
ferroptosis_genes <- c("GPX4", "ACSL4", "SLC7A11")

# 分开绘制细胞凋亡（Apoptosis）的漏斗散点图
for (gene in apoptosis_genes) {
  plot_data <- FetchData(combined_obj, vars = c(gene, "group"))
  colnames(plot_data) <- c("Expression", "Group")
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_apop_vln <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = c("dodgerblue", "firebrick")) +
    theme_minimal(base_size = 14) +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(title = paste("Expression of", gene),
         x = "Group", y = "Expression Level")
  outfile <- paste0("Integrated_CellDeath_Apoptosis_", gene, ".png")
  ggsave(outfile, p_apop_vln, width = 5, height = 5, dpi = 300, bg = "transparent")
}

# 分开绘制焦亡（Pyroptosis）的漏斗散点图
for (gene in pyroptosis_genes) {
  plot_data <- FetchData(combined_obj, vars = c(gene, "group"))
  colnames(plot_data) <- c("Expression", "Group")
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_pyr_vln <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = c("dodgerblue", "firebrick")) +
    theme_minimal(base_size = 14) +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(title = paste("Expression of", gene),
         x = "Group", y = "Expression Level")
  outfile <- paste0("Integrated_CellDeath_Pyroptosis_", gene, ".png")
  ggsave(outfile, p_pyr_vln, width = 5, height = 5, dpi = 300, bg = "transparent")
}

# 分开绘制铁死亡（Ferroptosis）的漏斗散点图
for (gene in ferroptosis_genes) {
  plot_data <- FetchData(combined_obj, vars = c(gene, "group"))
  colnames(plot_data) <- c("Expression", "Group")
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_ferro_vln <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = c("dodgerblue", "firebrick")) +
    theme_minimal(base_size = 14) +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    labs(title = paste("Expression of", gene),
         x = "Group", y = "Expression Level")
  outfile <- paste0("Integrated_CellDeath_Ferroptosis_", gene, ".png")
  ggsave(outfile, p_ferro_vln, width = 5, height = 5, dpi = 300, bg = "transparent")
}

# 平均表达热图（细胞死亡相关基因汇总，仅作参考）
death_genes_all <- c(apoptosis_genes, pyroptosis_genes, ferroptosis_genes)
death_scores <- AverageExpression(
  combined_obj, assays = "RNA", 
  features = death_genes_all,
  group.by = "group"
)$RNA
if (!is.matrix(death_scores)) {
  death_scores <- as.matrix(death_scores)
}


# 定义明确断点和配色
col_fun_death <- colorRamp2(
  breaks = c(0, 0.3, 1, 2, 4),
  colors = c("#313695", "dodgerblue", "#F5F5C3", "firebrick", "#67000D")
)

# 绘图输出
png("Integrated_CellDeath_Genes_Heatmap.png",
    width  = 800, height = 1200, res = 300, bg = "transparent")
Heatmap(
  death_scores,
  name  = "Expr",
  col   = col_fun_death,      # ← 指定新的发散配色
  cluster_rows    = TRUE,
  cluster_columns = FALSE,
  heatmap_legend_param = list(
    title  = "Expr",
    at     = c(0, 1, 2, 3, 4),
    labels = c("0", "1", "2", "3", "4")
  ),
  column_title = "Average Expression of Cell Death Genes",
  use_raster   = FALSE
)
dev.off()



############################################
# STEP24: ECM 变化分析
############################################

# 常用 ECM 重塑 marker：MMP2, MMP9, COL1A1, FN1, ITGB1
ecm_genes <- c("MMP2", "MMP9", "COL1A1", "FN1", "ITGB1")

## 1) 分别对每个 ECM 基因绘制小提琴图
for (gene in ecm_genes) {
  plot_data <- FetchData(combined_obj, vars = c(gene, "group"))
  colnames(plot_data) <- c("Expression", "Group")
  # === 新增：统计学检验（Wilcoxon rank-sum test）===
  wilcox_res <- wilcox.test(Expression ~ Group, data = plot_data)
  p_val <- wilcox_res$p.value
  
  # 将 p 值显示在图标题中
  new_title <- paste("Expression of", gene, 
                     "\nWilcoxon p =", signif(p_val, 3))
  
  # 原绘图
  p_ecm_vln_each <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
    geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
    scale_fill_manual(values = c("dodgerblue", "firebrick")) +
    theme_minimal(base_size = 16) +
    labs(title = paste("Expression of", gene, "(ECM)"),
         x = "Group", y = "Expression Level") +
    theme(
      plot.background = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  outfile <- paste0("Integrated_ECM_", gene, ".png")
  ggsave(outfile, p_ecm_vln_each, width = 5, height = 5, dpi = 300, bg = "transparent")
}

## 2) 计算 ECM 模块评分（可保留概览）
combined_obj <- AddModuleScore(combined_obj, features = list(ECM = ecm_genes), name = "ECMScore")

p_ecm <- FeaturePlot(
  combined_obj, features = "ECMScore1", reduction = "umap",
  cols = c("grey90", "#FF0080"), pt.size = 0.01, raster = FALSE
) +
  theme_minimal(base_size = 16) +
  theme(
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA)
  ) +
  labs(title = "ECM Remodeling Score")
ggsave("Integrated_ECM_Remodeling_UMAP.png", p_ecm, width = 6, height = 5, dpi = 300, bg = "transparent")

ecm_scores <- FetchData(combined_obj, vars = c("ECMScore1", "group"))
ecm_scores_avg <- ecm_scores %>% group_by(group) %>% summarise(ECMScore = mean(ECMScore1))
ecm_matrix <- as.matrix(ecm_scores_avg$ECMScore)
rownames(ecm_matrix) <- ecm_scores_avg$group

png("Integrated_ECM_Remodeling_Heatmap.png", width = 800, height = 500, res = 300, bg = "transparent")
Heatmap(
  ecm_matrix,
  name = "ECM Score",
  col = colorRamp2(
    c(min(ecm_matrix), mean(ecm_matrix), max(ecm_matrix)),
    c("dodgerblue", "white", "firebrick")
  ),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  heatmap_legend_param = list(title = "ECM Score"),
  use_raster = FALSE
)
dev.off()

# 同时为 ECM 模块评分生成小提琴图（概览）
plot_data <- FetchData(combined_obj, vars = c("ECMScore1", "group"))
colnames(plot_data) <- c("Score", "Group")
p_ecm_vln <- ggplot(plot_data, aes(x = Group, y = Score, fill = Group)) +
  geom_violin(alpha = 0.5, color = NA, width = 0.9, adjust = 1) +
  geom_jitter(shape = 16, size = 0.3, width = 0.2, alpha = 0.6) +
  scale_fill_manual(values = c("dodgerblue", "firebrick")) +
  theme_minimal(base_size = 16) +
  theme(
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "transparent", color = NA),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(title = "ECM Remodeling Score", x = "Group", y = "Score")
ggsave("Integrated_ECM_Vln.png", p_ecm_vln, width = 5, height = 5, dpi = 300, bg = "transparent")


#############################################
# 新增：生成带有细胞简称注释和一致配色的 UMAP 图
############################################
library(ggplot2)
library(dplyr)

# 定义细胞名称缩写映射（示例）
cell_abbrev <- list(
  "Barrier_epithelial_cell"      = "BarEpi",
  "Basal_epithelial_cell"        = "BasEpi",
  "Cytotoxic_T_cell"             = "CTL",
  "Dendritic_cell"               = "DC",
  "Gingival_fibroblast"          = "GingFib",
  "Helper_T_cell"                = "Th",
  "Inflammatory_fibroblast"      = "InfFib",
  "Lymphatic_endothelial_cell"   = "LEC",
  "Macrophage"                   = "Macro",
  "Mast_cell"                    = "MC",
  "Melanocytes"                  = "MelC",
  "Memory_B_cell"                = "MemB",
  "Merkel_cell"                  = "MerC",
  "Monocyte"                     = "Mono",
  "Mucosal_epithelial_cell"      = "MucEpi",
  "Myofibroblast"                = "MyoFib",
  "Natural_killer_cell"          = "NK",
  "Neutrophil"                   = "Neut",
  "Pericyte"                     = "Peri",
  "Plasma_cell"                  = "PC",
  "Regulatory_T_cell"            = "Treg",
  "Vascular_endothelial_cell"    = "VEC"
)

# 定义函数将全称转换为简称
map_cell_name <- function(x) {
  if (is.na(x)) return(NA)
  if (x %in% names(cell_abbrev)) return(cell_abbrev[[x]])
  return(x)
}



############################################
# + 统一 STEP19 生成的 `custom_colors` 变量
############################################

## 1. 清空环境并加载必要包
# rm(list = ls())
# gc()

library(Seurat)
library(ggplot2)
library(dplyr)
library(ComplexHeatmap)
library(viridis)
library(RColorBrewer)
library(circlize)
library(tidyr)
library(ggrepel)

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

## 2. 读取合并后的 Seurat 对象
combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
# 读取 custom_colors
custom_colors <- readRDS("custom_colors.rds")
cat("\n✅ `custom_colors` 变量已成功加载！\n")

## 3. 直接调用 STEP19 生成的 `custom_colors` 配色方案
# 确保 `custom_colors` 变量已经在环境中
if (!exists("custom_colors")) {
  stop("错误：custom_colors 变量不存在，请先运行 STEP19！")
}

# 确保所有细胞类型一致
combined_obj$celltype <- factor(combined_obj$celltype, levels = names(custom_colors))


#############################################
# 绘制 UMAP & tSNE
############################################

# 为确保配色正确，设置活跃身份为 celltype
Idents(combined_obj) <- combined_obj$celltype

# 读取 Seurat 对象（如果需要重新加载，可重复此步骤）
combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
combined_obj$celltype <- factor(combined_obj$celltype, levels = names(custom_colors))

# 检查是否已经计算 UMAP 和 tSNE
reductions_available <- Reductions(combined_obj)
if (!"umap" %in% reductions_available) {
  message("UMAP reduction not found, running UMAP...")
  
  # 归一化 & PCA
  DefaultAssay(combined_obj) <- "RNA"
  combined_obj <- NormalizeData(combined_obj)
  combined_obj <- FindVariableFeatures(combined_obj, selection.method = "vst", nfeatures = 2000)
  combined_obj <- ScaleData(combined_obj)
  combined_obj <- RunPCA(combined_obj)
  
  # 运行 UMAP
  combined_obj <- RunUMAP(combined_obj, dims = 1:30)
  saveRDS(combined_obj, "Integrated_Combined_Control_PD_Final.rds")
  message("✅ UMAP 计算完成，已保存 Seurat 对象！")
}

if (!"tsne" %in% reductions_available) {
  message("tSNE reduction not found, running tSNE...")
  
  # 运行 tSNE
  combined_obj <- RunTSNE(combined_obj, dims = 1:30)
  saveRDS(combined_obj, "Integrated_Combined_Control_PD_Final.rds")
  message("✅ tSNE 计算完成，已保存 Seurat 对象！")
}

# 绘制 UMAP —— 注意增加 group.by 参数以确保使用 celltype 进行配色
umap_combined <- DimPlot(combined_obj, reduction = "umap", group.by = "celltype", label = FALSE, pt.size = 0.5) +
  scale_color_manual(values = custom_colors) +
  theme_minimal()
ggsave("Integrated_Combined_UMAP.png", umap_combined, width = 12, height = 8, dpi = 300, bg = "white")

# 绘制 tSNE —— 同样增加 group.by 参数
tsne_combined <- DimPlot(combined_obj, reduction = "tsne", group.by = "celltype", label = FALSE, pt.size = 0.5) +
  scale_color_manual(values = custom_colors) +
  theme_minimal()
ggsave("Integrated_Combined_tSNE.png", tsne_combined, width = 12, height = 8, dpi = 300, bg = "white")

message("\n✅ UMAP & tSNE 绘制完成！")

############################################
# 提示完成信息
############################################

cat("\n=== All Steps Completed ===\n",
    "1) 免疫细胞组成：Integrated_Immune_Cell_Composition.png\n",
    "2) 免疫基因小提琴图（逐基因）：Integrated_Immune_Vln_XXX.png\n",
    "3) 免疫检查点 UMAP（逐基因）：Integrated_Immune_Checkpoint_XXX.png\n",
    "4) TF 调控分析：Integrated_TF_Activity_Heatmap.png, Integrated_TF_Correlation_Network.png, Integrated_TF_Vln_XXX.png\n",
    "5) 代谢分析：\n   - 单基因表达图：Integrated_Metabolic_Glycolysis_XXX.png, Integrated_Metabolic_TCA_XXX.png, Integrated_Metabolic_Mito_XXX.png\n   - 模块评分：Integrated_Metabolic_XXX.png, Integrated_Metabolic_ModuleScores_Heatmap.png, Integrated_Metabolic_Vln_XXX.png\n",
    "6) 细胞死亡分析：Integrated_CellDeath_Apoptosis_XXX.png, Integrated_CellDeath_Pyroptosis_XXX.png, Integrated_CellDeath_Ferroptosis_XXX.png, Integrated_CellDeath_Genes_Heatmap.png\n",
    "7) ECM 分析：\n   - 单基因表达图：Integrated_ECM_XXX.png\n   - 模块评分：Integrated_ECM_Remodeling_UMAP.png, Integrated_ECM_Remodeling_Heatmap.png, Integrated_ECM_Vln.png\n",
    "8) 带有细胞名称的 UMAP：Integrated_CellType_UMAP.png\n",
    sep = ""
)

library(magick)

# 处理 Integrated_Combined_UMAP.png
img_umap_combined <- image_read("Integrated_Combined_UMAP.png")
img_umap_combined_trans <- image_transparent(img_umap_combined, "white")
image_write(img_umap_combined_trans, "Integrated_Combined_UMAP_transparent.png")

# 处理 Integrated_Combined_tSNE.png
img_tsne_combined <- image_read("Integrated_Combined_tSNE.png")
img_tsne_combined_trans <- image_transparent(img_tsne_combined, "white")
image_write(img_tsne_combined_trans, "Integrated_Combined_tSNE_transparent.png")

cat("透明背景图片已生成：Integrated_Combined_UMAP_transparent.png 和 Integrated_Combined_tSNE_transparent.png\n")


# 定义细胞名称缩写映射
cell_abbrev <- list(
  "Barrier_epithelial_cell"      = "BarEpi",
  "Basal_epithelial_cell"        = "BasEpi",
  "Cytotoxic_T_cell"             = "CTL",
  "Dendritic_cell"               = "DC",
  "Gingival_fibroblast"          = "GingFib",
  "Helper_T_cell"                = "Th",
  "Inflammatory_fibroblast"      = "InfFib",
  "Lymphatic_endothelial_cell"   = "LEC",
  "Macrophage"                   = "Macro",
  "Mast_cell"                    = "MC",
  "Melanocyte"                   = "MelC",
  "Memory_B_cell"                = "MemB",
  "Merkel_cell"                  = "MerC",
  "Monocyte"                     = "Mono",
  "Mucosal_epithelial_cell"      = "MucEpi",
  "Myofibroblast"                = "MyoFib",
  "Natural_killer_cell"          = "NK",
  "Neutrophil"                   = "Neut",
  "Pericyte"                     = "Peri",
  "Plasma_cell"                  = "PC",
  "Regulatory_T_cell"            = "Treg",
  "Vascular_endothelial_cell"    = "VEC"
)

# 定义转换函数
map_cell_name <- function(x) {
  if (is.na(x)) return(NA)
  if (x %in% names(cell_abbrev)) return(cell_abbrev[[x]])
  return(x)
}


# 处理 Integrated_CellDeath_Genes_Heatmap 图片
img_heatmap <- image_read("Integrated_CellDeath_Genes_Heatmap.png")
img_heatmap_trans <- image_transparent(img_heatmap, "white")
image_write(img_heatmap_trans, "Integrated_CellDeath_Genes_Heatmap_transparent.png")

unique_types_in_obj <- unique(combined_obj$celltype)
unique_types_in_obj

# 【修正】定义 umap_df 并生成细胞简称注释
umap_df <- as.data.frame(Embeddings(combined_obj, reduction = "umap"))
umap_df$CellType <- combined_obj$celltype
umap_df$CellTypeAbbrev <- sapply(umap_df$CellType, map_cell_name)

table(is.na(umap_df$CellTypeAbbrev), useNA = "ifany")
table(umap_df$CellTypeAbbrev, useNA = "ifany")
sum(is.na(combined_obj$celltype))


# 处理 Integrated_CellDeath_Genes_Heatmap 图片
img_heatmap <- image_read("Integrated_CellDeath_Genes_Heatmap.png")
img_heatmap_trans <- image_transparent(img_heatmap, "white")
image_write(img_heatmap_trans, "Integrated_CellDeath_Genes_Heatmap_transparent.png")

# —— 在这里插入 ↓ ——  
# —— 统一透明化所有 Heatmap ——  
library(magick)
heatmap_files <- c(
  "Integrated_TF_Activity_Heatmap_divergent.png",
  "Integrated_Metabolic_ModuleScores_Heatmap.png",
  "Integrated_CellDeath_Genes_Heatmap.png",
  "Integrated_ECM_Remodeling_Heatmap.png"
)
for (file in heatmap_files) {
  img <- image_read(file)
  img_trans <- image_transparent(img, "white")
  out_file <- sub("\\.png$", "_transparent.png", file)
  image_write(img_trans, out_file)
  message("✅ 转换完成：", out_file)
}
# —— 插入结束 ↑ ——  

# 后续如果还有其他文件，也可以加到 heatmap_files 向量里
