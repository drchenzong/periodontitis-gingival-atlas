############################################
# STEP19: 高级可视化 —— 基于二轮手动注释 (2nd_manual_anno)
# 对 Control 和 PD 两组细胞构成及差异表达进行全面展示
############################################

## === Step 1. 清空环境并加载必要包 ===
rm(list = ls())
gc()

library(Seurat)
library(ggplot2)
library(ggsci)       # 如需要备用配色
library(dplyr)
library(tidyr)
library(patchwork)
library(ComplexHeatmap)
library(circlize)
library(viridis)     # 备用
library(scales)      # 用于调色转换
library(RColorBrewer)  # 用于离散调色板
library(ggrepel)

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

## === Step 2. 导入之前更新后的 Seurat 对象（包含 2nd_manual_anno 列） ===
ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2_manual_2nd_auto_manAnno.rds")
pd_obj   <- readRDS("Integrated_all_pd_final_anno_v2_manual_2nd_auto_manAnno.rds")

## === Step 3. 为两组对象添加 group 信息（如果还没有） ===
ctrl_obj$group <- "Control"
pd_obj$group   <- "PD"

## === Step 4. 从手动注释列生成新列 celltype（转换为字符，再转换为因子） ===
if("2nd_manual_anno" %in% colnames(ctrl_obj@meta.data)){
  ctrl_obj$celltype <- as.character(ctrl_obj$`2nd_manual_anno`)
} else {
  stop("Control 对象中未找到 '2nd_manual_anno' 列！")
}
if("2nd_manual_anno" %in% colnames(pd_obj@meta.data)){
  pd_obj$celltype <- as.character(pd_obj$`2nd_manual_anno`)
} else {
  stop("PD 对象中未找到 '2nd_manual_anno' 列！")
}

## === Step 5. 去除字符串 "NA"、"N/A" 或空字符串，并转换为因子（droplevels 清除多余水平） ===
ctrl_obj$celltype[ctrl_obj$celltype %in% c("NA", "N/A", "")] <- NA
pd_obj$celltype[pd_obj$celltype %in% c("NA", "N/A", "")] <- NA

# 整理细胞类型列表，并确保“Barrier_epithelial_cell”（若存在）排在第一位
all_types <- sort(unique(c(as.character(ctrl_obj$celltype), as.character(pd_obj$celltype))))
all_types <- setdiff(all_types, c("NA", "N/A"))
if("Barrier_epithelial_cell" %in% all_types){
  all_types <- c("Barrier_epithelial_cell", setdiff(all_types, "Barrier_epithelial_cell"))
}
n_types <- length(all_types)


## === Step 6. 直接使用手动配色映射（删除自动调色方案） ===
# 定义固定的 22 种颜色
## === Step 6. 恢复原自动配色方案 ===

# 1) 获取所有细胞类型
all_types <- sort(unique(c(as.character(ctrl_obj$celltype), as.character(pd_obj$celltype))))
all_types <- setdiff(all_types, c("NA", "N/A"))
if ("Barrier_epithelial_cell" %in% all_types) {
  all_types <- c("Barrier_epithelial_cell", setdiff(all_types, "Barrier_epithelial_cell"))
}
n_types <- length(all_types)

# 2) 定义原先的基础配色
base_colors <- c(
  "#A6CEE3", "#1F78B4",  "#33A02C", "#B2DF8A",
  "#FB9A99", "#E31A1C",  "#FF7F00", "#FDBF6F", 
  "#CAB2D6", "#6A3D9A"
)

# 3) 如果细胞类型多于12种，就用 colorRampPalette 扩展，否则直接取前 n_types 个
if (length(all_types) > length(base_colors)) {
  custom_colors <- colorRampPalette(base_colors)(length(all_types))
} else {
  custom_colors <- base_colors[1:length(all_types)]
}

# 4) 为每个细胞类型指定颜色名称
names(custom_colors) <- all_types

#【单独覆写 "Mel" 为更深的红色】★
# 例如 "#8B0000" 是一个深红色（darkred），你也可改成其它你喜欢的颜色
if ("Mel" %in% names(base_colors)) {
  chord_colors["Mel"] <- "firebrick"
}









## === Step 7. 将 celltype 列统一为因子 + 设置 active ident ===
ctrl_obj$celltype <- factor(ctrl_obj$celltype, levels = all_types)
pd_obj$celltype   <- factor(pd_obj$celltype, levels = all_types)

ctrl_obj <- SetIdent(ctrl_obj, value = "celltype")
pd_obj   <- SetIdent(pd_obj, value = "celltype")
ctrl_obj$celltype <- droplevels(ctrl_obj$celltype)
pd_obj$celltype   <- droplevels(pd_obj$celltype)

cat("Control celltype levels:\n")
print(levels(ctrl_obj$celltype))
cat("Number of Control levels: ", length(levels(ctrl_obj$celltype)), "\n")
cat("PD celltype levels:\n")
print(levels(pd_obj$celltype))
cat("Number of PD levels: ", length(levels(pd_obj$celltype)), "\n")
cat("all_types:\n")
print(all_types)
cat("n_types: ", n_types, "\n")


## === Step 8. 计算并查看每种细胞类型在 Control vs PD 中的数量 ===

# 1) 统计 Control 组
ctrl_counts <- as.data.frame(table(ctrl_obj$celltype))
colnames(ctrl_counts) <- c("CellType", "Freq_ctrl")

# 2) 统计 PD 组
pd_counts <- as.data.frame(table(pd_obj$celltype))
colnames(pd_counts) <- c("CellType", "Freq_pd")

# 3) 合并并补零
comp_df <- merge(ctrl_counts, pd_counts, by = "CellType", all = TRUE)
comp_df[is.na(comp_df)] <- 0

# 4) 打印对照表
print(comp_df)

# 5) 保存结果到工作目录
write.csv(comp_df,
          file = "CellType_Counts_Control_vs_PD.csv",
          row.names = FALSE)















## === Step 8. UMAP 和 tSNE 可视化（Control 组） ===
umap_ctrl <- DimPlot(ctrl_obj, reduction = "umap", label = FALSE, pt.size = 0.5) +
  scale_color_manual(values = custom_colors) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 16) +
  theme(panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "black"),
        aspect.ratio = 1)
print(umap_ctrl)
ggsave("Integrated_Control_UMAP.png", umap_ctrl, width = 15, height = 8, dpi = 300, bg = "transparent")

tsne_ctrl <- DimPlot(ctrl_obj, reduction = "tsne", label = FALSE, pt.size = 0.5) +
  scale_color_manual(values = custom_colors) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 16) +
  theme(panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "black"),
        aspect.ratio = 1)
print(tsne_ctrl)
ggsave("Integrated_Control_tSNE.png", tsne_ctrl, width = 15, height = 8, dpi = 300, bg = "transparent")

## === Step 9. UMAP 和 tSNE 可视化（PD 组） ===
umap_pd <- DimPlot(pd_obj, reduction = "umap", label = FALSE, pt.size = 0.5) +
  scale_color_manual(values = custom_colors) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 16) +
  theme(panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "black"),
        aspect.ratio = 1)
print(umap_pd)
ggsave("Integrated_PD_UMAP.png", umap_pd, width = 11, height = 8, dpi = 300, bg = "transparent")

tsne_pd <- DimPlot(pd_obj, reduction = "tsne", label = FALSE, pt.size = 0.5) +
  scale_color_manual(values = custom_colors) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 16) +
  theme(panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "black"),
        aspect.ratio = 1)
print(tsne_pd)
ggsave("Integrated_PD_tSNE.png", tsne_pd, width = 11, height = 8, dpi = 300, bg = "transparent")


## === Step 10. 绘制镂空（Donut）图：展示两组细胞构成比例，背景为白色 ===
ctrl_comp <- as.data.frame(table(ctrl_obj$celltype))
ctrl_comp <- ctrl_comp %>% mutate(perc = Freq/sum(Freq)*100,
                                  manual_anno = as.character(Var1))
donut_ctrl <- ggplot(ctrl_comp, aes(x = 2, y = Freq, fill = manual_anno)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y", start = 0) +
  scale_fill_manual(name = "", values = custom_colors) +
  theme_void() +
  theme(legend.position = "right",
        legend.key.height = unit(0.5, "cm"),
        plot.background = element_rect(fill = "white", color = NA)) +
  xlim(0.5, 2.5)
print(donut_ctrl)
ggsave("Integrated_Control_Donut.png", donut_ctrl, width = 8, height = 6, dpi = 300, bg = "transparent")

pd_comp <- as.data.frame(table(pd_obj$celltype))
pd_comp <- pd_comp %>% mutate(perc = Freq/sum(Freq)*100,
                              manual_anno = as.character(Var1))
donut_pd <- ggplot(pd_comp, aes(x = 2, y = Freq, fill = manual_anno)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y", start = 0) +
  scale_fill_manual(name = "", values = custom_colors, guide = guide_legend(ncol = 2)) +
  theme_void() +
  theme(legend.position = "right",
        legend.key.height = unit(0.5, "cm"),
        plot.background = element_rect(fill = "white", color = NA)) +
  xlim(0.5, 2.5)
print(donut_pd)
ggsave("Integrated_PD_Donut.png", donut_pd, width = 8, height = 6, dpi = 300, bg = "transparent")


## === Step 11. 统计分析：比较 Control 与 PD 组各细胞类型比例差异（卡方检验 + Fisher 精确检验） ===
ctrl_counts <- as.data.frame(table(ctrl_obj$celltype))
colnames(ctrl_counts) <- c("CellType", "Freq_ctrl")
pd_counts <- as.data.frame(table(pd_obj$celltype))
colnames(pd_counts) <- c("CellType", "Freq_pd")
comp_df <- merge(ctrl_counts, pd_counts, by = "CellType", all = TRUE)
comp_df[is.na(comp_df)] <- 0
chi_mat <- as.matrix(comp_df[, c("Freq_ctrl", "Freq_pd")])
rownames(chi_mat) <- comp_df$CellType
chi_res <- chisq.test(chi_mat)
print(chi_res)
capture.output(chi_res, file = "Integrated_CellType_ChiSquare_Test.txt")

total_ctrl <- sum(comp_df$Freq_ctrl)
total_pd <- sum(comp_df$Freq_pd)
fisher_results <- data.frame(CellType=character(), p.value=numeric(), odds_ratio=numeric(), stringsAsFactors = FALSE)
for(ct in comp_df$CellType) {
  count_ctrl <- comp_df$Freq_ctrl[comp_df$CellType == ct]
  count_pd <- comp_df$Freq_pd[comp_df$CellType == ct]
  tab <- matrix(c(count_ctrl, total_ctrl - count_ctrl,
                  count_pd, total_pd - count_pd), nrow = 2, byrow = TRUE)
  fisher_test <- fisher.test(tab)
  fisher_results <- rbind(fisher_results,
                          data.frame(CellType = ct,
                                     p.value = fisher_test$p.value,
                                     odds_ratio = as.numeric(fisher_test$estimate)))
}
fisher_results$adj.p.value <- p.adjust(fisher_results$p.value, method = "fdr")
print(fisher_results)
write.csv(fisher_results, "Integrated_Individual_CellType_Fisher_Test.csv", row.names = FALSE)


############################################
# 11+: 合并 Control 和 PD 数据集，并进行差异表达分析
############################################

## === Step 12. 合并对象 + 差异表达 ===
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrepel)

ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2_manual_2nd_auto_manAnno.rds")
pd_obj   <- readRDS("Integrated_all_pd_final_anno_v2_manual_2nd_auto_manAnno.rds")

# 对 ctrl_obj 添加 celltype 列（复制自 "2nd_manual_anno"）
ctrl_obj <- AddMetaData(
  object = ctrl_obj,
  metadata = as.character(ctrl_obj@meta.data$'2nd_manual_anno'),
  col.name = "celltype"
)
ctrl_obj@meta.data$celltype <- factor(ctrl_obj@meta.data$celltype)

# 对 pd_obj 添加 celltype 列（复制自 "2nd_manual_anno"）
pd_obj <- AddMetaData(
  object = pd_obj,
  metadata = as.character(pd_obj@meta.data$'2nd_manual_anno'),
  col.name = "celltype"
)
pd_obj@meta.data$celltype <- factor(pd_obj@meta.data$celltype)

# 合并对象（在合并时加入 cell id 前缀以区分来源）
combined_obj <- merge(ctrl_obj, y = pd_obj, add.cell.ids = c("Control", "PD"))
combined_obj <- JoinLayers(combined_obj, assay = "RNA")
combined_obj$group <- sapply(strsplit(colnames(combined_obj), "_"), `[`, 1)

colnames(combined_obj@meta.data)

# === Step 13. 保存合并对象为 RDS ===
saveRDS(combined_obj, "Integrated_Combined_Control_PD_Final.rds")

# === Step 14. 再次载入 + 差异表达分析 ===
combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
Idents(combined_obj) <- "group"
print(table(Idents(combined_obj)))

cell_types <- unique(combined_obj$celltype)
cell_types <- cell_types[!is.na(cell_types) & cell_types != ""]
cat("共检测到", length(cell_types), "种细胞类型：\n")
print(cell_types)

for(cell in cell_types){
  subset_obj <- subset(combined_obj, subset = celltype == cell)
  groups_present <- unique(subset_obj$group)
  if(length(groups_present) < 2){
    message("细胞类型 ", cell, " 仅包含组: ", paste(groups_present, collapse = ", "), "，跳过差异表达分析。")
    next
  }
  DefaultAssay(subset_obj) <- "RNA"
  Idents(subset_obj) <- subset_obj$group
  
  de <- FindMarkers(subset_obj, ident.1 = "PD", ident.2 = "Control",
                    min.pct = 0.25, logfc.threshold = 0.25)
  if(nrow(de) == 0){
    message("细胞类型 ", cell, " 没有发现差异表达基因，跳过。")
    next
  }
  de$gene <- rownames(de)
  de <- de %>% filter(!is.na(p_val_adj))
  de <- de %>% mutate(color_group = case_when(
    is.na(p_val_adj) ~ "nonsig",
    p_val_adj >= 0.05 ~ "nonsig",
    p_val_adj < 0.05 & abs(avg_log2FC) < 1 ~ "lowsig",
    p_val_adj < 0.05 & avg_log2FC >= 1 ~ "up",
    p_val_adj < 0.05 & avg_log2FC <= -1 ~ "down",
    TRUE ~ "nonsig"
  ))
  de <- de %>% mutate(p_val_adj_fixed = if_else(p_val_adj == 0, 1e-300, p_val_adj))
  
  x_vals <- de$avg_log2FC
  x_range <- range(x_vals, na.rm = TRUE)
  if(x_range[1] == x_range[2]){
    x_range <- x_range + c(-0.05, 0.05)
  }
  
  y_vals <- -log10(de$p_val_adj_fixed)
  y_range <- range(y_vals, na.rm = TRUE)
  if(y_range[1] == y_range[2]){
    y_range <- y_range + c(-0.05, 0.05)
  }
  
  volcano <- ggplot(de, aes(x = avg_log2FC, y = -log10(p_val_adj_fixed))) +
    geom_point(aes(color = color_group), size = 4, alpha = 1) +
    scale_color_manual(values = c("nonsig" = "grey85",
                                  "lowsig" = "grey50",
                                  "up" = "firebrick",
                                  "down" = "dodgerblue"),
                       name = "Gene Category",
                       breaks = c("nonsig", "lowsig", "up", "down"),
                       labels = c("Non-significant", "Low significance", "Upregulated", "Downregulated")) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
    theme_classic(base_size = 16) +
    labs(title = paste("Volcano Plot for", cell, "(PD vs Control)"),
         x = "Average log2 fold change",
         y = "-log10 adjusted p-value",
         caption = "NonSig: p_adj ≥ 0.05; LowSig: p_adj < 0.05 & |log2FC| < 1;\nUp: p_adj < 0.05 & log2FC ≥ 1; Down: p_adj < 0.05 & log2FC ≤ -1") +
    theme(
      plot.background   = element_rect(fill = "transparent", color = NA),
      panel.background  = element_rect(fill = "transparent", color = NA),
      legend.background = element_rect(fill = "transparent", color = NA),
      text              = element_text(color = "black")
    ) +
    coord_cartesian(xlim = x_range, ylim = y_range)
  
  out_file <- paste0("Integrated_", cell, "_Volcano.png")
  ggsave(out_file, volcano, width = 10, height = 8, dpi = 300, bg = "transparent")
  
 # 火山图上显示基因名  
 # repel_data <- subset(de, color_group %in% c("up", "down"))
 #  if(nrow(repel_data) > 0){
 #   volcano <- volcano + geom_text_repel(data = repel_data,
 #                                       aes(label = gene),
 #                                        size = 3,
 #                                        segment.color = NA,
 #                                        max.overlaps = 30)
 #  }
  
  tryCatch({
    print(volcano)
    ggsave(out_file, volcano, width = 10, height = 8, dpi = 300, bg = "transparent")
    message("保存火山图: ", out_file)
  }, error = function(e){
    message("Error in plotting volcano for ", cell, ": ", e$message)
  })
}

############################################
# 15+: 绘制热图、条形图和点图
############################################

## === Step 15. 热图、条形图和点图的生成 (原代码保持不变) ===
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(ggplot2)
library(ComplexHeatmap)
library(viridis)
library(RColorBrewer)
library(circlize)
library(dplyr)
library(tidyr)

combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
combined_obj <- JoinLayers(combined_obj, assay = "RNA")
Idents(combined_obj) <- "group"

de_markers <- FindMarkers(
  combined_obj, 
  ident.1 = "Control", 
  ident.2 = "PD", 
  assay = "RNA", 
  slot = "data", 
  min.pct = 0.25, 
  logfc.threshold = 0.25
)
top_markers <- rownames(de_markers %>% arrange(p_val_adj) %>% head(50))
avg_expr <- AggregateExpression(combined_obj, assays = "RNA", slot = "data", group.by = "group")$RNA
expr_matrix_raw <- as.matrix(avg_expr[top_markers, ])
expr_matrix_raw[is.na(expr_matrix_raw)] <- 0

png("Integrated_Top50_DEGs_Heatmap_RawExpression.png", width = 1200, height = 2400, res = 300, bg = "transparent")
Heatmap(expr_matrix_raw,
        name = "Expression",
        col = colorRamp2(c(min(expr_matrix_raw), mean(expr_matrix_raw), max(expr_matrix_raw)), 
                         c("dodgerblue", "white", "firebrick")),
        show_row_names = TRUE,
        show_column_names = TRUE,
        cluster_rows = TRUE,
        cluster_columns = TRUE,
        row_names_gp = gpar(fontsize = 10, col = "black"), 
        column_names_gp = gpar(fontsize = 12, col = "black"),
        heatmap_legend_param = list(title = "Expr", legend_height = unit(4, "cm")),
        column_title = "Top 50 DEGs (Control vs. PD) - Raw Expression")
dev.off()

# 堆叠条形图
if(sum(table(combined_obj@meta.data$group)) == 0 | sum(table(combined_obj@meta.data$celltype)) == 0){
  stop("combined_obj 的 group 或 celltype 列为空，请检查数据。")
}
temp_tab <- table(Group = combined_obj@meta.data$group, 
                  CellType = combined_obj@meta.data$celltype)
if(length(temp_tab) == 0){
  stop("生成的频数表为空，请检查 combined_obj@meta.data$group 和 celltype 列是否有数据。")
}
cell_composition <- as.data.frame(temp_tab)
if(ncol(cell_composition) == 3){
  colnames(cell_composition) <- c("Group", "CellType", "Count")
} else {
  colnames(cell_composition) <- c("CellType", "Count")
  unique_group <- unique(combined_obj@meta.data$group)
  if(length(unique_group) == 0){
    stop("无法确定 group 值，请检查 combined_obj@meta.data$group。")
  }
  cell_composition$Group <- unique_group[1]
  cell_composition <- cell_composition[, c("Group", "CellType", "Count")]
}
cell_composition <- cell_composition %>%
  group_by(Group) %>%
  mutate(Percentage = Count / sum(Count) * 100)

p1 <- ggplot(cell_composition, aes(x = Group, y = Percentage, fill = CellType)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = custom_colors) +
  theme_minimal(base_size = 16) +
  labs(title = "Cell Type Composition in Control and PD", y = "% Total Cells", x = "Group") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 20),
        axis.text.y = element_text(size = 20, color = "black"),
        axis.title.x    = element_text(size = 22, color = "black", face = "bold"),
        axis.title.y    = element_text(size = 22, color = "black", face = "bold"),
        plot.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "black"))
ggsave("Integrated_CellType_Composition.png", p1, width = 10, height = 8, dpi = 300, bg = "transparent")


# 绘制TOP50
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(ggplot2)
library(dplyr)
library(viridis)

combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
Idents(combined_obj) <- "group"

de_markers <- FindMarkers(combined_obj, ident.1 = "PD", ident.2 = "Control", 
                          assay = "RNA", slot = "data", 
                          min.pct = 0.25, logfc.threshold = 0.5)
top_50_markers <- rownames(de_markers %>% arrange(p_val_adj) %>% head(50))

avg_expr <- AverageExpression(combined_obj, assays = "RNA", features = top_50_markers, return.seurat = TRUE)
pct_exp_matrix <- DotPlot(combined_obj, features = top_50_markers, cols = viridis(50), dot.scale = 6)$data %>%
  select(features.plot, id, pct.exp)

dot_plot <- DotPlot(combined_obj, features = top_50_markers, cols = c("blue", "yellow"), dot.scale = 6) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),
        axis.text.y = element_text(size = 12, color = "black"),
        plot.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "black")) +
  labs(title = "Top 50 DEGs (PD vs Control) across Cell Types") +
  guides(color = guide_colorbar(title = "Avg Expression"),
         size = guide_legend(title = "Pct Expressed"))
ggsave("Integrated_Top50_DEGs_DotPlot_by_group.png", dot_plot, width = 20, height = 6, dpi = 300, bg = "transparent")


setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

library(Seurat)
library(ggplot2)
library(ComplexHeatmap)
library(viridis)
library(RColorBrewer)
library(circlize)
library(dplyr)
library(tidyr)

combined_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
Idents(combined_obj) <- combined_obj$group
de_markers <- FindMarkers(combined_obj, ident.1 = "Control", ident.2 = "PD", 
                          assay = "RNA", slot = "data", 
                          min.pct = 0.25, logfc.threshold = 0.5)

library(ggplot2)
top50_markers <- rownames(de_markers %>% arrange(p_val_adj) %>% head(50))
p2 <- DotPlot(combined_obj, features = top50_markers, group.by = "celltype") +
  scale_color_viridis(option = "D") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),
        axis.text.y = element_text(color = "black"),
        plot.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "black")) +
  labs(title = "Top 50 DEGs Expression in Cell Types",
       x = "Genes", y = "Cell Types",
       color = "Avg Expression", size = "% Expressed")
ggsave("Integrated_Top50_DEGs_DotPlot_by_cell.png", p2, width = 20, height = 6, dpi = 300, bg = "transparent")

## === Step 16. 将最终的配色存到 combined_obj@misc 并保存 ===
combined_obj@misc$custom_colors <- custom_colors
saveRDS(combined_obj, "Integrated_Combined_Control_PD_Final.rds")

#【在这里追加代码，保存 custom_colors 方便以后使用】★
saveRDS(custom_colors, "custom_colors.rds")

cat("\n=== 可视化完成 ✅ 生成 Heatmap、Bar Plot、DotPlot，并存储手动配色！===\n")

############################################################
# 17 新增：为所有 ggplot 再次强制背景透明的“补丁”段落 ★
############################################################

# -- 1) 强制让 donut 的内外圈边界透明:
donut_ctrl$layers[[1]]$aes_params$color <- NA
donut_pd$layers[[1]]$aes_params$color <- NA

donut_ctrl <- donut_ctrl + theme(
  panel.background = element_rect(fill = "transparent", color = NA),
  plot.background  = element_rect(fill = "transparent", color = NA),
  legend.background = element_rect(fill = "transparent", color = NA),
  legend.box.background = element_rect(fill = "transparent", color = NA),
  legend.key = element_rect(fill = "transparent", color = NA)
)
donut_pd <- donut_pd + theme(
  panel.background = element_rect(fill = "transparent", color = NA),
  plot.background  = element_rect(fill = "transparent", color = NA),
  legend.background = element_rect(fill = "transparent", color = NA),
  legend.box.background = element_rect(fill = "transparent", color = NA),
  legend.key = element_rect(fill = "transparent", color = NA)
)

ggsave("Integrated_Control_Donut_transparent.png", donut_ctrl, width = 8, height = 6, dpi = 300, bg = "transparent")
ggsave("Integrated_PD_Donut_transparent.png", donut_pd, width = 8, height = 6, dpi = 300, bg = "transparent")

# -- 2) 强制 BarPlot 背景透明
p1 <- p1 + theme(
  panel.background = element_rect(fill = "transparent", color = NA),
  plot.background  = element_rect(fill = "transparent", color = NA),
  legend.background = element_rect(fill = "transparent", color = NA),
  legend.box.background = element_rect(fill = "transparent", color = NA),
  legend.key = element_rect(fill = "transparent", color = NA)
)
ggsave("Integrated_CellType_Composition_transparent.png", p1, width = 10, height = 8, dpi = 300, bg = "transparent")

# -- 3) 强制 UMAP / tSNE 背景透明
library(magick)

file_list <- c("Integrated_Control_UMAP.png", 
               "Integrated_Control_tSNE.png", 
               "Integrated_PD_UMAP.png", 
               "Integrated_PD_tSNE.png",
               "Integrated_Top50_DEGs_DotPlot_by_group.png",
               "Integrated_Top50_DEGs_DotPlot_by_cell.png")

for(file in file_list) {
  img <- image_read(file)
  img_trans <- image_transparent(img, "white")
  new_file <- paste0(tools::file_path_sans_ext(file), "_transparent.png")
  image_write(img_trans, new_file)
  message("保存透明背景图片：", new_file)
}

cat("\n=== 已追加“补丁”让所有图真正实现全透明背景，且手动配色也已存入对象！===\n")

############################################################
# 18 新增：保存每种细胞类型中 PD vs Control 差异表达的高表达（up）和低表达（down）基因列表
############################################################

deg_output_dir <- "./DEG_Lists by volcano_score = |avg_log2FC| * (–log10(p_val_adj))"
if(!dir.exists(deg_output_dir)) {
  dir.create(deg_output_dir)
}

Idents(combined_obj) <- "group"
cell_types <- unique(combined_obj$celltype)
cell_types <- cell_types[!is.na(cell_types) & cell_types != ""]

for(cell in cell_types){
  subset_obj <- subset(combined_obj, subset = celltype == cell)
  groups_present <- unique(subset_obj$group)
  if(length(groups_present) < 2){
    message("细胞类型 ", cell, " 仅包含组: ", paste(groups_present, collapse = ", "), "，跳过差异表达分析。")
    next
  }
  
  DefaultAssay(subset_obj) <- "RNA"
  Idents(subset_obj) <- subset_obj$group
  
  de <- FindMarkers(subset_obj, ident.1 = "PD", ident.2 = "Control",
                    min.pct = 0.25, logfc.threshold = 0.25)
  if(nrow(de) == 0){
    message("细胞类型 ", cell, " 没有发现差异表达基因，跳过。")
    next
  }
  de$gene <- rownames(de)
  de <- de %>% filter(!is.na(p_val_adj) & p_val_adj < 0.05)
  
  de <- de %>% mutate(volcano_score = abs(avg_log2FC) * (-log10(p_val_adj)))
  
  up_genes <- de %>% filter(avg_log2FC >= 1) %>% arrange(desc(volcano_score))
  down_genes <- de %>% filter(avg_log2FC <= -1) %>% arrange(desc(volcano_score))
  
  if(nrow(up_genes) > 0) {
    up_genes$Direction <- "up"
  } else {
    up_genes$Direction <- character(0)
  }
  if(nrow(down_genes) > 0) {
    down_genes$Direction <- "down"
  } else {
    down_genes$Direction <- character(0)
  }
  
  deg_table <- rbind(up_genes, down_genes)
  deg_table <- deg_table %>% arrange(Direction, desc(volcano_score))
  
  out_deg_file <- file.path(deg_output_dir, paste0("Integrated_", cell, "_DEG_List.csv"))
  write.csv(deg_table, out_deg_file, row.names = FALSE)
  message("保存 DEG 列表：", out_deg_file)
}
