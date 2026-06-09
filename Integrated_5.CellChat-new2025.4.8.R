############################################
# STEP25: 细胞通讯网络分析
# 分析内容：关键细胞互作网络及拓扑结构
# 可视化：Chord 图（调整布局避免空间问题）、BubblePlot、细胞信号协同行为（角色热图）、Word Cloud
# 作者：Chen Zong 2025.4.7
############################################

# 清理环境，然后可以从5）开始跑
rm(list=ls())
gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")
###############################
# 1) 加载或安装相关包
###############################
# 如未安装，请取消注释相应安装行
# install.packages("tidyverse")
# install.packages("ggalluvial")
# install.packages("ComplexHeatmap")
# install.packages("circlize")
# install.packages("wordcloud")
# install.packages("RColorBrewer")
# BiocManager::install("CellChat")
# BiocManager::install("Seurat")

library(tidyverse)
library(Seurat)
library(CellChat)
library(RColorBrewer)
library(ggplot2)
library(circlize)
library(ComplexHeatmap)
library(ggalluvial)
library(wordcloud)
library(grid)
library(patchwork)
library(dplyr)
library(NMF)

packageVersion("CellChat")
packageDescription("CellChat")
ls("package:CellChat")

# 定义一个完全透明的 ggplot 主题
theme_transparent <- theme(
  panel.background = element_rect(fill = "transparent", color = NA),
  plot.background  = element_rect(fill = "transparent", color = NA),
  legend.background= element_rect(fill = "transparent", color = NA)
)

###############################
# 2) 数据读取与构建 CellChat 对象
###############################
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")
seurat_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")
meta <- seurat_obj@meta.data
data.input <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")

# 构建 Control 组 CellChat 对象（仅保留 Control 组细胞）
control_cells <- rownames(meta)[meta$group == "Control"]
meta_control <- meta[control_cells, , drop = FALSE]
data_control <- data.input[, control_cells]

cellchat_control <- createCellChat(object = data_control, meta = meta_control, group.by = "celltype")
cellchat_control <- addMeta(cellchat_control, meta = meta_control)
cellchat_control@DB <- CellChatDB.human

cellchat_control <- subsetData(cellchat_control)
cellchat_control <- identifyOverExpressedGenes(cellchat_control)
cellchat_control <- identifyOverExpressedInteractions(cellchat_control)
cellchat_control <- computeCommunProb(cellchat_control)
cellchat_control <- filterCommunication(cellchat_control, min.cells = 5)
cellchat_control <- computeCommunProbPathway(cellchat_control)
cellchat_control <- aggregateNet(cellchat_control)

saveRDS(cellchat_control, file = "Integrated_control_data_processed.rds")
cat("Control 组对象已保存为 Integrated_control_data_processed.rds\n")

# 构建 PD 组 CellChat 对象（仅保留 PD 组细胞）
pd_cells <- rownames(meta)[meta$group == "PD"]
meta_pd <- meta[pd_cells, , drop = FALSE]
data_pd <- data.input[, pd_cells]

cellchat_pd <- createCellChat(object = data_pd, meta = droplevels(meta_pd), group.by = "celltype")
cellchat_pd <- addMeta(cellchat_pd, meta = meta_pd)
cellchat_pd@DB <- CellChatDB.human

cellchat_pd <- subsetData(cellchat_pd)
cellchat_pd <- identifyOverExpressedGenes(cellchat_pd)
cellchat_pd <- identifyOverExpressedInteractions(cellchat_pd)
cellchat_pd <- computeCommunProb(cellchat_pd)
cellchat_pd <- filterCommunication(cellchat_pd, min.cells = 5)
cellchat_pd <- computeCommunProbPathway(cellchat_pd)
cellchat_pd <- aggregateNet(cellchat_pd)

saveRDS(cellchat_pd, file = "Integrated_pd_data_processed.rds")
cat("PD 组对象已保存为 Integrated_pd_data_processed.rds\n")

###############################
# 3) 加载处理后对象，并保存原始身份信息
###############################
cellchat_control <- readRDS("Integrated_control_data_processed.rds")
cellchat_pd      <- readRDS("Integrated_pd_data_processed.rds")

cellchat_control@meta$original_ident <- cellchat_control@meta$celltype
cellchat_pd@meta$original_ident      <- cellchat_pd@meta$celltype

###############################
# 4) 定义细胞名称缩写映射（后续绘图使用缩写）
###############################
# 使用你提供的新映射列表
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
  "Plasma_cell"                  = "PC",
  "Regulatory_T_cell"            = "Treg",
  "Vascular_endothelial_cell"    = "VEC"
)

map_cell_name <- function(x) {
  if (is.na(x)) {
    return(NA)
  } else if (x %in% names(cell_abbrev)) {
    return(cell_abbrev[[x]])
  } else {
    return(x)
  }
}

cellchat_control@meta$idents_abbrev <- sapply(cellchat_control@meta$original_ident, map_cell_name)
cellchat_pd@meta$idents_abbrev      <- sapply(cellchat_pd@meta$original_ident, map_cell_name)

cellchat_control@idents <- as.factor(cellchat_control@meta$idents_abbrev)
cellchat_pd@idents      <- as.factor(cellchat_pd@meta$idents_abbrev)

cat("Updated cell identities (Control):\n")
print(levels(cellchat_control@idents))
cat("Updated cell identities (PD):\n")
print(levels(cellchat_pd@idents))

###############################
# 5) 重新计算通信概率及通路信息
###############################
cellchat_control <- computeCommunProb(cellchat_control)
cellchat_control <- computeCommunProbPathway(cellchat_control)
cellchat_control <- aggregateNet(cellchat_control)
cellchat_control <- netAnalysis_computeCentrality(cellchat_control)

cellchat_pd <- computeCommunProb(cellchat_pd)
cellchat_pd <- computeCommunProbPathway(cellchat_pd)
cellchat_pd <- aggregateNet(cellchat_pd)
cellchat_pd <- netAnalysis_computeCentrality(cellchat_pd)

# 可选保存以避免重复计算
saveRDS(cellchat_control, file = "Integrated_cellchat_control_afterComputation.rds")
saveRDS(cellchat_pd, file = "Integrated_cellchat_pd_afterComputation.rds")



# 可选载入以避免重复计算
cellchat_control <- readRDS("Integrated_cellchat_control_afterComputation.rds")
cellchat_pd      <- readRDS("Integrated_cellchat_pd_afterComputation.rds")


# 定义一个完全透明的 ggplot 主题
theme_transparent <- theme(
  panel.background = element_rect(fill = "transparent", color = NA),
  plot.background  = element_rect(fill = "transparent", color = NA),
  legend.background= element_rect(fill = "transparent", color = NA)
)

###############################
# 6) 统一定义配色方案
###############################
################################
# Step 6: 定义自动配色 + 单独覆写 "Mel"
################################

all_cell_types <- sort(union(levels(cellchat_control@idents), levels(cellchat_pd@idents)))
base_colors <- c(
  "#A6CEE3", "#1F78B4",  "#33A02C", "#B2DF8A",
  "#FB9A99", "#E31A1C",  "#FF7F00", "#FDBF6F", 
  "#CAB2D6", "#6A3D9A"
)

if (length(all_cell_types) > length(base_colors)) {
  chord_colors <- colorRampPalette(base_colors)(length(all_cell_types))
} else {
  chord_colors <- base_colors[1:length(all_cell_types)]
}
names(chord_colors) <- all_cell_types

# ★【单独覆写 "Mel" 为更深的红色】★
# 例如 "#8B0000" 是一个深红色（darkred），你也可改成其它你喜欢的颜色
if ("Mel" %in% names(chord_colors)) {
  chord_colors["Mel"] <- "firebrick"
}



###############################
# 7) 获取并筛选所有 p < 0.05 的交互
###############################
comm_control_full <- subsetCommunication(cellchat_control, slot.name = "netP")
comm_control_full <- comm_control_full[comm_control_full$pval < 0.05, ]
comm_pd_full <- subsetCommunication(cellchat_pd, slot.name = "netP")
comm_pd_full <- comm_pd_full[comm_pd_full$pval < 0.05, ]

###############################
# 8) 网络中心性、条形图、散点图、热图
###############################
cellchat_control <- netAnalysis_computeCentrality(cellchat_control)
cellchat_pd      <- netAnalysis_computeCentrality(cellchat_pd)

## (A) Bar 图
# 构造 Control 和 PD 合并的所有细胞类型（保证同名细胞颜色一致）
all_cell_types <- sort(union(levels(cellchat_control@idents), levels(cellchat_pd@idents)))

# 对于 PD 组，仅保留 PD 中存在的细胞类型颜色
pd_cell_types <- levels(cellchat_pd@idents)
chord_colors_pd <- setNames(chord_colors[pd_cell_types], pd_cell_types)

print(chord_colors_pd)

png("Integrated_SignalingRole_Bar_PD.png", width = 1200, height = 600, 
    res = 300, bg = "transparent", type = "cairo")
par(bg = "transparent")
netAnalysis_signalingRole_network(cellchat_pd, color.use = chord_colors_pd)
dev.off()

png("Integrated_SignalingRole_Bar_Control.png", width = 1200, height = 600, 
    res = 300, bg = "transparent", type = "cairo")
par(bg = "transparent")
netAnalysis_signalingRole_network(cellchat_control, color.use = chord_colors)
dev.off()

## (B) Scatter 图
## (B) Scatter 图 - Control
p_scatter_ctrl <- netAnalysis_signalingRole_scatter(cellchat_control) +
  theme_minimal(base_size = 14) +
  theme_transparent +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border     = element_blank(),
    axis.line        = element_line(color = "black"),
    axis.text.x      = element_text(size = 20, angle = 0, hjust = 0.5),  # 放大 x 轴刻度
    axis.text.y      = element_text(size = 20)                           # 放大 y 轴刻度
  ) +
  scale_fill_manual(values = chord_colors) +
  scale_color_manual(values = chord_colors)

ggsave(
  "Integrated_SignalingRole_Scatter_Control.png",
  plot   = p_scatter_ctrl,
  width  = 6,
  height = 5,
  dpi    = 300,
  bg     = "transparent"
)


## (B) Scatter 图 - PD
p_scatter_pd <- netAnalysis_signalingRole_scatter(cellchat_pd) +
  theme_minimal(base_size = 14) +
  theme_transparent +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border     = element_blank(),
    axis.line        = element_line(color = "black"),
    axis.text.x      = element_text(size = 20, angle = 0, hjust = 0.5),
    axis.text.y      = element_text(size = 20)
  ) +
  scale_fill_manual(values = chord_colors) +
  scale_color_manual(values = chord_colors)

ggsave(
  "Integrated_SignalingRole_Scatter_PD.png",
  plot   = p_scatter_pd,
  width  = 6,
  height = 5,
  dpi    = 300,
  bg     = "transparent"
)


###############################
# (C) Heatmap
###############################

# C1) 先对两个对象分别计算中心性（一次即可，同时得到 outgoing 和 incoming）
cellchat_control <- netAnalysis_computeCentrality(cellchat_control)
cellchat_pd      <- netAnalysis_computeCentrality(cellchat_pd)

# -------------------------
# C2) Outgoing Heatmap
# -------------------------
## C2.1 Control 组 - Outgoing
heatmap_control_outgoing <- netAnalysis_signalingRole_heatmap(
  object    = cellchat_control,
  pattern   = "outgoing",    # 指定 outgoing
  color.use = chord_colors
)
heatmap_control_outgoing@column_names_param$gp <- grid::gpar(fontsize = 8, col = "black")
heatmap_control_outgoing@row_names_param$gp    <- grid::gpar(fontsize = 8, col = "black")

png("Integrated_SignalingRole_Heatmap_Control_outgoing.png",
    width = 2000, height = 4000, res = 300,
    bg = "transparent", type = "cairo")
par(bg = "transparent")
draw(
  heatmap_control_outgoing,
  newpage              = TRUE,
  merge_legend         = TRUE,
  height               = unit(10, "in"),
  heatmap_legend_side  = "right",
  annotation_legend_side = "right"
)
dev.off()

## C2.2 PD 组 - Outgoing
pd_levels  <- levels(cellchat_pd@idents)
pd_colors  <- chord_colors[pd_levels]
heatmap_pd_outgoing <- netAnalysis_signalingRole_heatmap(
  object          = cellchat_pd,
  pattern         = "outgoing",   # 指定 outgoing
  color.use       = pd_colors,
  cluster.rows    = FALSE,
  cluster.cols    = FALSE
)
heatmap_pd_outgoing@column_names_param$gp <- grid::gpar(fontsize = 8, col = "black")
heatmap_pd_outgoing@row_names_param$gp    <- grid::gpar(fontsize = 8, col = "black")

png("Integrated_SignalingRole_Heatmap_PD_outgoing.png",
    width = 2000, height = 4000, res = 300,
    bg = "transparent", type = "cairo")
par(bg = "transparent")
draw(
  heatmap_pd_outgoing,
  newpage              = TRUE,
  merge_legend         = TRUE,
  height               = unit(10, "in"),
  heatmap_legend_side  = "right",
  annotation_legend_side = "right"
)
dev.off()

# -------------------------
# C3) Incoming Heatmap
# -------------------------
## C3.1 Control 组 - Incoming
heatmap_control_incoming <- netAnalysis_signalingRole_heatmap(
  object    = cellchat_control,
  pattern   = "incoming",    # 指定 incoming
  color.use = chord_colors,
  cluster.rows = FALSE,      # 如数据量大，可先关闭聚类
  cluster.cols = FALSE
)
heatmap_control_incoming@column_names_param$gp <- grid::gpar(fontsize = 8, col = "black")
heatmap_control_incoming@row_names_param$gp    <- grid::gpar(fontsize = 8, col = "black")

png("Integrated_SignalingRole_Heatmap_Control_incoming.png",
    width = 2000, height = 4000, res = 300,
    bg = "transparent", type = "cairo")
par(bg = "transparent")
draw(
  heatmap_control_incoming,
  newpage              = TRUE,
  merge_legend         = TRUE,
  height               = unit(10, "in"),
  heatmap_legend_side  = "right",
  annotation_legend_side = "right"
)
dev.off()

## C3.2 PD 组 - Incoming
heatmap_pd_incoming <- netAnalysis_signalingRole_heatmap(
  object          = cellchat_pd,
  pattern         = "incoming",   # 指定 incoming
  color.use       = pd_colors,
  cluster.rows    = FALSE,
  cluster.cols    = FALSE
)
heatmap_pd_incoming@column_names_param$gp <- grid::gpar(fontsize = 8, col = "black")
heatmap_pd_incoming@row_names_param$gp    <- grid::gpar(fontsize = 8, col = "black")

png("Integrated_SignalingRole_Heatmap_PD_incoming.png",
    width = 2000, height = 4000, res = 300,
    bg = "transparent", type = "cairo")
par(bg = "transparent")
draw(
  heatmap_pd_incoming,
  newpage              = TRUE,
  merge_legend         = TRUE,
  height               = unit(10, "in"),
  heatmap_legend_side  = "right",
  annotation_legend_side = "right"
)
dev.off()


## (D) All the Bars
## -- 对 Control 组每个通路生成 bar 图 --
all_pathways_ctrl <- cellchat_control@netP$pathways

for (pw in all_pathways_ctrl) {
  fname <- paste0("Integrated_SignalingRole_Bar_Control_", pw, ".png")
  png(filename = fname, width = 4, height = 3, units = "in", res = 300, bg = "white")
  netAnalysis_signalingRole_network(
    object    = cellchat_control,
    slot.name = "netP",
    signaling = pw,
    color.use = chord_colors
  )
  dev.off()
}


## -- 对 PD 组每个通路生成 bar 图 --
all_pathways_pd <- cellchat_pd@netP$pathways

# 为保证返回的配色向量不包含 NA，只选取存在于 chord_colors 中的 PD 组细胞类型
pd_cell_types <- levels(cellchat_pd@idents)
valid_pd_cell_types <- intersect(names(chord_colors), pd_cell_types)
chord_colors_pd <- chord_colors[valid_pd_cell_types]

for (pw in all_pathways_pd) {
  fname <- paste0("Integrated_SignalingRole_Bar_PD_", pw, ".png")
  png(filename = fname, width = 4, height = 3, units = "in", res = 300, bg = "white")
  netAnalysis_signalingRole_network(
    object    = cellchat_pd,
    slot.name = "netP",
    signaling = pw,
    color.use = chord_colors_pd
  )
  dev.off()
}



###############################
# 9) RiverPlot（通信模式识别后绘制）
###############################
## 9.1 自定义 pattern 颜色
pattern_colors <- c(
  "Pattern 1" = "#377EB8",
  "Pattern 2" = "#4DAF4A",
  "Pattern 3" = "#E41A1C"
)

## 【Outgoing】流程
# Control 组 Outgoing
cellchat_control <- identifyCommunicationPatterns(cellchat_control, pattern = "outgoing", k = 3)
df_cell <- cellchat_control@netP$pattern$outgoing$pattern$cell
df_sig  <- cellchat_control@netP$pattern$outgoing$pattern$signaling
df_cell$Pattern <- factor(df_cell$Pattern, levels = c("Pattern 1", "Pattern 2", "Pattern 3"))
df_sig$Pattern  <- factor(df_sig$Pattern, levels = c("Pattern 1", "Pattern 2", "Pattern 3"))
cellchat_control@netP$pattern$outgoing$pattern$cell <- df_cell
cellchat_control@netP$pattern$outgoing$pattern$signaling <- df_sig

png("Integrated_RiverPlot_Control_outgoing.png", width = 3000, height = 3200, res = 300)
netAnalysis_river(
  object              = cellchat_control,
  pattern             = "outgoing",
  color.use           = chord_colors,
  color.use.pattern   = pattern_colors,
  color.use.signaling = pattern_colors
)
dev.off()

# PD 组 Outgoing
cellchat_pd <- identifyCommunicationPatterns(cellchat_pd, pattern = "outgoing", k = 3)
df_cell_pd <- cellchat_pd@netP$pattern$outgoing$pattern$cell
df_sig_pd  <- cellchat_pd@netP$pattern$outgoing$pattern$signaling
df_cell_pd$Pattern <- factor(df_cell_pd$Pattern, levels = c("Pattern 1", "Pattern 2", "Pattern 3"))
df_sig_pd$Pattern  <- factor(df_sig_pd$Pattern, levels = c("Pattern 1", "Pattern 2", "Pattern 3"))
cellchat_pd@netP$pattern$outgoing$pattern$cell <- df_cell_pd
cellchat_pd@netP$pattern$outgoing$pattern$signaling <- df_sig_pd

png("Integrated_RiverPlot_PD_outgoing.png", width = 3000, height = 3200, res = 300)
netAnalysis_river(
  object              = cellchat_pd,
  pattern             = "outgoing",
  color.use           = chord_colors,
  color.use.pattern   = pattern_colors,
  color.use.signaling = pattern_colors
)
dev.off()

## 【Incoming】流程
# Control 组 Incoming
cellchat_control <- identifyCommunicationPatterns(cellchat_control, pattern = "incoming", k = 3)
df_cell_incoming <- cellchat_control@netP$pattern$incoming$pattern$cell
df_sig_incoming  <- cellchat_control@netP$pattern$incoming$pattern$signaling
df_cell_incoming$Pattern <- factor(df_cell_incoming$Pattern, levels = c("Pattern 1", "Pattern 2", "Pattern 3"))
df_sig_incoming$Pattern  <- factor(df_sig_incoming$Pattern, levels = c("Pattern 1", "Pattern 2", "Pattern 3"))
cellchat_control@netP$pattern$incoming$pattern$cell <- df_cell_incoming
cellchat_control@netP$pattern$incoming$pattern$signaling <- df_sig_incoming

png("Integrated_RiverPlot_Control_incoming.png", width = 3000, height = 3200, res = 300)
netAnalysis_river(
  object              = cellchat_control,
  pattern             = "incoming",
  color.use           = chord_colors,
  color.use.pattern   = pattern_colors,
  color.use.signaling = pattern_colors
)
dev.off()

# PD 组 Incoming
cellchat_pd <- identifyCommunicationPatterns(cellchat_pd, pattern = "incoming", k = 3)
df_cell_pd_incoming <- cellchat_pd@netP$pattern$incoming$pattern$cell
df_sig_pd_incoming  <- cellchat_pd@netP$pattern$incoming$pattern$signaling
df_cell_pd_incoming$Pattern <- factor(df_cell_pd_incoming$Pattern, levels = c("Pattern 1", "Pattern 2", "Pattern 3"))
df_sig_pd_incoming$Pattern  <- factor(df_sig_pd_incoming$Pattern, levels = c("Pattern 1", "Pattern 2", "Pattern 3"))
cellchat_pd@netP$pattern$incoming$pattern$cell <- df_cell_pd_incoming
cellchat_pd@netP$pattern$incoming$pattern$signaling <- df_sig_pd_incoming

png("Integrated_RiverPlot_PD_incoming.png", width = 3000, height = 3200, res = 300)
netAnalysis_river(
  object              = cellchat_pd,
  pattern             = "incoming",
  color.use           = chord_colors,
  color.use.pattern   = pattern_colors,
  color.use.signaling = pattern_colors
)
dev.off()








###############################
# 10) 绘制 Bubble Plot（Top30，并合并 Collagen/HLA）
###############################
mergeLargeFamilies <- function(pathway_vec) {
  pathway_vec[grepl("^COL\\d", pathway_vec)] <- "COLLAGEN"
  pathway_vec[grepl("^HLA-", pathway_vec)] <- "HLA"
  return(pathway_vec)
}

## (A) Control 组 Bubble Plot
comm_control_small <- comm_control_full
comm_control_small$pathway_name <- mergeLargeFamilies(comm_control_small$pathway_name)

summarized_control_small <- comm_control_small %>%
  group_by(pathway_name, source, target) %>%
  summarize(prob_mean = mean(prob), .groups = "drop") %>%
  arrange(desc(prob_mean))

topN_bubble <- 50
summarized_control_top <- head(summarized_control_small, topN_bubble)
comm_control_filtered <- semi_join(comm_control_small, summarized_control_top,
                                   by = c("pathway_name", "source", "target"))

top_comm_pairs_control <- head(arrange(comm_control_filtered, desc(prob)), 30)
top_comm_pairs_control$source_abbrev <- top_comm_pairs_control$source
top_comm_pairs_control$target_abbrev <- top_comm_pairs_control$target

sources_control_use  <- unique(top_comm_pairs_control$source_abbrev)
targets_control_use  <- unique(top_comm_pairs_control$target_abbrev)
pathways_control_use <- intersect(unique(top_comm_pairs_control$pathway_name), cellchat_control@netP$pathways)

bubble_plot_control <- netVisual_bubble(
  cellchat_control,
  sources.use = sources_control_use,
  targets.use = targets_control_use,
  signaling   = pathways_control_use,
  remove.isolate = TRUE,
  title.name = "Control: Top30 (Collagen/HLA merged)"
)
bubble_plot_control <- bubble_plot_control + theme_transparent
ggsave("Integrated_bubblePlot_Control.png", bubble_plot_control,
       width = 12, height = 18, dpi = 400, bg = "transparent")

## (B) PD 组 Bubble Plot
comm_pd_small <- comm_pd_full
comm_pd_small$pathway_name <- mergeLargeFamilies(comm_pd_small$pathway_name)

summarized_pd_small <- comm_pd_small %>%
  group_by(pathway_name, source, target) %>%
  summarize(prob_mean = mean(prob), .groups = "drop") %>%
  arrange(desc(prob_mean))

topN_bubble_pd <- 50
summarized_pd_top <- head(summarized_pd_small, topN_bubble_pd)
comm_pd_filtered <- semi_join(comm_pd_small, summarized_pd_top,
                              by = c("pathway_name", "source", "target"))

top_comm_pairs_pd <- head(arrange(comm_pd_filtered, desc(prob)), 30)
top_comm_pairs_pd$source_abbrev <- top_comm_pairs_pd$source
top_comm_pairs_pd$target_abbrev <- top_comm_pairs_pd$target

sources_pd_use  <- unique(top_comm_pairs_pd$source_abbrev)
targets_pd_use  <- unique(top_comm_pairs_pd$target_abbrev)
pathways_pd_use <- intersect(unique(top_comm_pairs_pd$pathway_name), cellchat_pd@netP$pathways)

bubble_plot_pd <- netVisual_bubble(
  cellchat_pd,
  sources.use = sources_pd_use,
  targets.use = targets_pd_use,
  signaling   = pathways_pd_use,
  remove.isolate = TRUE,
  title.name = "PD: Top30 (Collagen/HLA merged)"
)
bubble_plot_pd <- bubble_plot_pd + theme_transparent
ggsave("Integrated_bubblePlot_PD.png", bubble_plot_pd,
       width = 12, height = 18, dpi = 400, bg = "transparent")



###############################
# (C) 细胞对-细胞对 Bubble Plot：同时展示 Probability (size) & Significance (color)
###############################
library(dplyr)
library(ggplot2)

###############################
# (C0)  检查 pval_mean 的统计分布 -- #
###############################
df_control_pairs <- comm_control_full %>%
  group_by(source, target) %>%
  summarize(pval_mean = mean(pval, na.rm = TRUE), .groups = "drop")

cat("Number of NA pval_mean (Control): ", sum(is.na(df_control_pairs$pval_mean)), "\n")
cat("Number of pval_mean == 0 (Control): ", sum(df_control_pairs$pval_mean == 0, na.rm = TRUE), "\n")
cat("Range of pval_mean (Control): ", range(df_control_pairs$pval_mean, na.rm = TRUE), "\n")

ggplot(df_control_pairs, aes(x = pval_mean)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "white") +
  scale_x_log10() +    # 用 log10 变换更易观察分布
  theme_minimal(base_size = 14) +
  labs(title = "Distribution of pval_mean (Control)", x = "pval_mean (log scale)")

cat("Number of pval_mean < 1e-5 (Control): ", sum(df_control_pairs$pval_mean < 1e-5, na.rm = TRUE), "\n")

# 查看所有数据（如果需要）
View(df_control_pairs)

###############################
# (C1) Control 组
###############################

df_control_pairs <- comm_control_full %>%
  group_by(source, target) %>%
  summarise(
    prob_mean = mean(prob),
    pval_mean = mean(pval),  # 也可以用 median(pval)
    .groups   = "drop"
  )

df_control_pairs <- df_control_pairs %>%
  mutate(
    p_bin = case_when(
      pval_mean < 1e-4 ~ "p<1e-4",
      pval_mean < 1e-3 ~ "p<1e-3",
      pval_mean < 1e-2 ~ "p<1e-2",
      pval_mean < 0.05 ~ "p<0.05",
      TRUE            ~ "p>=0.05"
    )
  )

df_control_pairs$p_bin <- factor(
  df_control_pairs$p_bin,
  levels = c("p<1e-4", "p<1e-3", "p<1e-2", "p<0.05", "p>=0.05")
)

p_cell2cell_control <- ggplot(df_control_pairs, aes(x = source, y = target)) +
  geom_point(
    aes(
      color = prob_mean,  # 颜色映射到概率
      size  = p_bin       # 大小映射到离散的 p 值区间
    ),
    alpha = 0.8
  ) +
  # 连续型颜色梯度：黄->蓝->红，可根据需要调整
  scale_color_gradientn(colors = c("yellow", "blue", "red"), na.value = "grey50") +
  # 对离散型大小做自定义映射
  scale_size_manual(
    values = c(
      "p<1e-4"  = 6,
      "p<1e-3"  = 5,
      "p<1e-2"  = 4,
      "p<0.05"  = 3,
      "p>=0.05" = 2
    )
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 18),
    axis.text.y      = element_text(size = 18),                         # 放大 y 轴刻度文字
    axis.title.x     = element_text(size = 20),                         # （可选）放大 x 轴标题
    axis.title.y     = element_text(size = 20),                         # （可选）放大 y 轴标题
    panel.grid.major = element_line(color = "grey80"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background  = element_rect(fill = "transparent", color = NA)
  ) +
  labs(
    title = "Cell-Cell Communication (Control)",
    x     = "Source Cell Type", 
    y     = "Target Cell Type",
    color = "Communication",
    size  = "p-value Range"
  ) +
  # 关键：通过 guides 设置顺序，保证 color 图例在前、size 图例在后
  guides(
    color = guide_colorbar(order = 1),
    size  = guide_legend(order = 2)
  )

ggsave(
  filename = "Integrated_Cell2Cell_Control_colorProb_sizeP.png",
  plot     = p_cell2cell_control,
  width    = 10,
  height   = 9,
  dpi      = 300,
  bg       = "transparent"
)


###############################
# (C2) PD 组
###############################

df_pd_pairs <- comm_pd_full %>%
  group_by(source, target) %>%
  summarise(
    prob_mean = mean(prob),
    pval_mean = mean(pval),
    .groups   = "drop"
  )

df_pd_pairs <- df_pd_pairs %>%
  mutate(
    p_bin = case_when(
      pval_mean < 1e-4 ~ "p<1e-4",
      pval_mean < 1e-3 ~ "p<1e-3",
      pval_mean < 1e-2 ~ "p<1e-2",
      pval_mean < 0.05 ~ "p<0.05",
      TRUE            ~ "p>=0.05"
    )
  )

df_pd_pairs$p_bin <- factor(
  df_pd_pairs$p_bin,
  levels = c("p<1e-4", "p<1e-3", "p<1e-2", "p<0.05", "p>=0.05")
)

p_cell2cell_pd <- ggplot(df_pd_pairs, aes(x = source, y = target)) +
  geom_point(
    aes(
      color = prob_mean,
      size  = p_bin
    ),
    alpha = 0.8
  ) +
  scale_color_gradientn(colors = c("yellow", "blue", "red"), na.value = "grey50") +
  scale_size_manual(
    values = c(
      "p<1e-4"  = 6,
      "p<1e-3"  = 5,
      "p<1e-2"  = 4,
      "p<0.05"  = 3,
      "p>=0.05" = 2
    )
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 18),
    axis.text.y      = element_text(size = 18),                         # 放大 y 轴刻度文字
    axis.title.x     = element_text(size = 20),                         # （可选）放大 x 轴标题
    axis.title.y     = element_text(size = 20),                         # （可选）放大 y 轴标题
    panel.grid.major = element_line(color = "grey80"),
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background  = element_rect(fill = "transparent", color = NA)
  ) +
  labs(
    title = "Cell-Cell Communication (PD)",
    x     = "Source Cell Type", 
    y     = "Target Cell Type",
    color = "Communication",
    size  = "p-value Range"
  ) +
  guides(
    color = guide_colorbar(order = 1),
    size  = guide_legend(order = 2)
  )

ggsave(
  filename = "Integrated_Cell2Cell_PD_colorProb_sizeP.png",
  plot     = p_cell2cell_pd,
  width    = 10,
  height   = 9,
  dpi      = 300,
  bg       = "transparent"
)


###############################
# 11) Sankey 图绘制（单组与合并组）
###############################
sankey_data_control <- top_comm_pairs_control %>%
  group_by(source = source, target = target) %>%
  summarize(freq = sum(prob), .groups = "drop")
sankey_data_control$source <- factor(sankey_data_control$source, levels = all_cell_types)
sankey_data_control$target <- factor(sankey_data_control$target, levels = all_cell_types)

p_sankey_control <- ggplot(sankey_data_control,
                           aes(y = freq, axis1 = source, axis2 = target)) +
  geom_alluvium(aes(fill = source), width = 1/12, alpha = 0.8) +
  geom_stratum(width = 1/12, fill = "grey", color = NA) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_x_discrete(limits = c("Source", "Target"), expand = c(.05, .05)) +
  theme_minimal() +
  theme_transparent +
  scale_fill_manual(values = chord_colors)
ggsave("Integrated_Sankey_Control.png", p_sankey_control,
       width = 6, height = 10, dpi = 300, bg = "transparent")

sankey_data_pd <- top_comm_pairs_pd %>%
  group_by(source = source, target = target) %>%
  summarize(freq = sum(prob), .groups = "drop")
sankey_data_pd$source <- factor(sankey_data_pd$source, levels = all_cell_types)
sankey_data_pd$target <- factor(sankey_data_pd$target, levels = all_cell_types)

p_sankey_pd <- ggplot(sankey_data_pd,
                      aes(y = freq, axis1 = source, axis2 = target)) +
  geom_alluvium(aes(fill = source), width = 1/12, alpha = 0.8) +
  geom_stratum(width = 1/12, fill = "grey", color = NA) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_x_discrete(limits = c("Source", "Target"), expand = c(.05, .05)) +
  theme_minimal() +
  theme_transparent +
  scale_fill_manual(values = chord_colors)
ggsave("Integrated_Sankey_PD.png", p_sankey_pd,
       width = 6, height = 10, dpi = 300, bg = "transparent")

df_control <- top_comm_pairs_control %>%
  dplyr::select(-source, -target) %>%
  mutate(group = "Control") %>%
  dplyr::rename(source = source_abbrev, target = target_abbrev)
df_pd <- top_comm_pairs_pd %>%
  dplyr::select(-source, -target) %>%
  mutate(group = "PD") %>%
  dplyr::rename(source = source_abbrev, target = target_abbrev)
df_combined <- bind_rows(df_control, df_pd) %>%
  group_by(group, source, target) %>%
  summarize(freq = sum(prob), .groups = "drop")
p_sankey_combined <- ggplot(df_combined,
                            aes(y = freq, axis1 = group, axis2 = source, axis3 = target)) +
  geom_alluvium(aes(fill = source), width = 1/12, alpha = 0.8) +
  geom_stratum(width = 1/12, fill = "grey", color = NA) +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_x_discrete(limits = c("Group", "Source", "Target"), expand = c(.05, .05)) +
  theme_minimal() +
  theme_transparent +
  scale_fill_manual(values = chord_colors)
ggsave("Integrated_Sankey_Combined_Control_PD.png", p_sankey_combined,
       width = 12, height = 12, dpi = 300, bg = "transparent")

# 加颜色图
############################################
# 替换你的 Sankey 绘图部分
############################################

# 1) 准备数据
df_control <- top_comm_pairs_control %>%
  dplyr::select(-source, -target) %>%
  mutate(group = "Control") %>%
  dplyr::rename(source = source_abbrev, target = target_abbrev)

df_pd <- top_comm_pairs_pd %>%
  dplyr::select(-source, -target) %>%
  mutate(group = "PD") %>%
  dplyr::rename(source = source_abbrev, target = target_abbrev)

df_combined <- bind_rows(df_control, df_pd) %>%
  group_by(group, source, target) %>%
  summarize(freq = sum(prob), .groups = "drop")

# 2) 为了给 Group=Control/PD 也分配颜色，需要把它们也加入配色向量
#    原先 chord_colors 只包含细胞类型，这里额外添加 "Control" "PD"
all_sankey_strata <- c("Control", "PD", names(chord_colors))
# 创建一个新的配色向量
# 你可以随意指定 Control / PD 的颜色，也可以和细胞颜色风格保持一致
my_sankey_colors <- c(
  "Control" = "dodgerblue", 
  "PD"      = "firebrick",   #
  chord_colors
)
# 先定义所有需要在图例中出现的细胞类型
my_legend_breaks <- names(chord_colors)  # 仅包含细胞类型，不包含 "Control"/"PD"

# 3) 绘制 Sankey
library(ggalluvial)
p_sankey_combined <- ggplot(
  df_combined,
  aes(y = freq, axis1 = group, axis2 = source, axis3 = target)
) +
  # (a) 流线：依然根据 source 来决定 fill
  geom_alluvium(aes(fill = source), width = 1/12, alpha = 0.6) +
  # (b) 竖条：使用 after_stat(stratum) 做映射，这样每个 stratum 用自己的名称找颜色
  geom_stratum(
    aes(fill = after_stat(stratum)),
    width = 1/12, 
    color = "white"  # 竖条之间用白线分割
  ) +
  # (c) 文字：黑字
  geom_text(
    stat = "stratum",
    aes(label = after_stat(stratum)),
    size = 3,
    color = "black"
  ) +
  # 三个坐标轴名称
  scale_x_discrete(limits = c("Group", "Source", "Target"), expand = c(.05, .05)) +
  # 基础主题
  theme_minimal() +
  theme_transparent +
  # 手动指定 fill 颜色映射
  scale_fill_manual(
    values = my_sankey_colors,
    breaks = my_legend_breaks # 确保legend里顺序或显示你想要的
  ) +
  labs(title = "Sankey Plot (Combined: Control & PD)")

# 4) 保存图片
ggsave(
  "Integrated_Sankey_Combined_Control_PD_coloredStrata.png", 
  p_sankey_combined,
  width = 12, 
  height = 12, 
  dpi = 300, 
  bg = "transparent"
)


###############################
# 12) 绘制 Chord 图
###############################

top_pathways_control <- cellchat_control@netP$pathways
top_pathways_pd      <- cellchat_pd@netP$pathways

safePlotPNG <- function(filename, plot_expr) {
  png(filename, width = 5200, height = 5200, bg = "transparent", type = "cairo")
  par(bg = "transparent")
  plot_expr
  dev.off()
  cat("Chord plot saved to", filename, "\n")
}

safePlotPNG("Integrated_Chord_Control_noTopText.png", {
  netVisual_aggregate(
    object             = cellchat_control,
    signaling          = top_pathways_control,
    layout             = "chord",
    color.use          = chord_colors,
    vertex.label.cex   = 7,
    edge.label.cex     = 7,
    show.legend        = FALSE,
    label.edge         = FALSE,
    title.name         = NULL,       # 先置空
    track.margin       = c(1, 1)
  )
  # 关键：再用 title() 手动清空所有标题/副标题
  title(main = "", sub = "", xlab = "", ylab = "")
  circos.clear()
})


safePlotPNG("Integrated_Chord_PD_noTopText.png", {
  netVisual_aggregate(
    object             = cellchat_pd,
    signaling          = top_pathways_pd,
    layout             = "chord",
    color.use          = chord_colors,
    vertex.label.cex   = 7,
    edge.label.cex     = 7,
    show.legend        = FALSE,
    label.edge         = FALSE,
    title.name         = NULL,
    track.margin       = c(1, 1)
  )
  title(main = "", sub = "", xlab = "", ylab = "")
  circos.clear()
})


###############################
# 12.X) 分别绘制 Control 和 PD 组的通路交互 Chord 图（改进版，IGV调色板）
###############################

library(dplyr)
library(tidyr)
library(circlize)
library(RColorBrewer)

# 定义一个函数，输入对象（cellchat_control 或 cellchat_pd）和输出文件名，生成对应组的 chord 图
# 参数 topN 用于控制只展示重叠程度最高的 topN 个通路
plot_pathway_chord <- function(cellchat_obj, output_png, topN = 20) {
  # 从对象的数据库中提取 ligand-receptor 通路信息
  if ("interaction" %in% names(cellchat_obj@DB)) {
    db <- cellchat_obj@DB$interaction
  } else {
    db <- cellchat_obj@DB
  }
  
  # 假定数据库中包含 "pathway_name", "ligand" 和 "receptor" 三个字段
  # 将 ligand 与 receptor 基因合并，得到每个通路对应的基因列表
  pathway_genes <- db %>%
    dplyr::select(pathway_name, ligand, receptor) %>%
    tidyr::pivot_longer(
      cols = c(ligand, receptor),
      names_to = "role",
      values_to = "gene"
    ) %>%
    dplyr::group_by(pathway_name) %>%
    dplyr::summarise(genes = list(unique(gene))) %>%
    dplyr::ungroup()
  
  # 仅保留当前对象中实际存在的通路（如 cellchat_obj@netP$pathways）
  valid_group_pathways <- intersect(cellchat_obj@netP$pathways, pathway_genes$pathway_name)
  pathway_genes <- pathway_genes %>% filter(pathway_name %in% valid_group_pathways)
  
  # 获取所有通路名称
  pathways <- pathway_genes$pathway_name
  n <- length(pathways)
  if(n == 0){
    stop("当前对象中没有有效的通路！")
  }
  
  # 构造一个 n x n 的矩阵，存储任意两个通路之间共享基因的数量
  overlap_matrix <- matrix(0, nrow = n, ncol = n, dimnames = list(pathways, pathways))
  for(i in 1:n){
    for(j in i:n){
      genes_i <- pathway_genes$genes[[i]]
      genes_j <- pathway_genes$genes[[j]]
      overlap <- length(intersect(genes_i, genes_j))
      overlap_matrix[i, j] <- overlap
      overlap_matrix[j, i] <- overlap
    }
  }
  
  # 可选过滤：剔除总基因数为0的通路（一般已在 valid_group_pathways 中过滤）
  pathway_total_genes <- sapply(pathway_genes$genes, length)
  valid_idx <- which(pathway_total_genes > 0)
  overlap_matrix <- overlap_matrix[valid_idx, valid_idx, drop = FALSE]
  
  # 根据每个通路与其他通路的总重叠量，选取 topN 通路
  overlap_sum <- rowSums(overlap_matrix)
  topN_use <- min(length(overlap_sum), topN)
  top_indices <- order(overlap_sum, decreasing = TRUE)[1:topN_use]
  overlap_matrix <- overlap_matrix[top_indices, top_indices, drop = FALSE]
  
  # 重新获取有效通路数
  n_valid <- nrow(overlap_matrix)
  if(n_valid < 2) {
    stop("Top 通路数不足以绘制 Chord 图，请尝试调小 topN 或检查数据。")
  }
  
  
  
  # 使用 IGV 调色板
  igv_palette <- c("#A6CEE3", "#1F78B4", "#33A02C", "#B2DF8A", "#FB9A99", "#E31A1C", "#FF7F00", "#CAB2D6", "#6A3D9A", "#B15928", "#FDBF6F")
  if(n_valid <= length(igv_palette)){
    pathway_colors <- setNames(igv_palette[1:n_valid], rownames(overlap_matrix))
  } else {
    pathway_colors <- setNames(colorRampPalette(igv_palette)(n_valid), rownames(overlap_matrix))
  }
  
  # 绘制 chord 图：先清除 circlize 设置，然后预设 gap.degree 参数
  png(output_png, width = 3000, height = 3000, res = 300, bg = "transparent", type = "cairo")
  par(bg = "transparent")
  circos.clear()
  circos.par(gap.degree = 4)  # 设定所有扇区间隙为4度
  
  chordDiagram(
    overlap_matrix, 
    grid.col    = pathway_colors, 
    transparency= 0.1,       # 降低透明度
    link.lwd    = 2,         # 线条宽度
    link.border = NA         # 去掉边框
  )
  
  # 去掉标题（如需添加标题，可自行添加）
  title(main = "", sub = "", xlab = "", ylab = "")
  circos.clear()
  dev.off()
  
  cat("Chord diagram saved as", output_png, "\n")
}

# 分别绘制 Control 组与 PD 组的通路交互 Chord 图
plot_pathway_chord(cellchat_control, "Integrated_Chord_Pathway_Interactions_Control.png", topN = 20)
plot_pathway_chord(cellchat_pd,      "Integrated_Chord_Pathway_Interactions_PD.png", topN = 20)




#############################################################################
# 12.Y)模块1 显示前15个配受体对，这15个配受体对也许属于1个通路，也许属于15个通路
#############################################################################

# ----------- (1) 绘制 Control 组 Chord 图 -----------
df_comm_ctrl <- subsetCommunication(cellchat_control, slot.name = "netP")
df_comm_ctrl <- df_comm_ctrl[df_comm_ctrl$pval < 0.05, ]
# 如果 p 值均为0，可以考虑直接用 prob 排序
df_comm_ctrl$score <- df_comm_ctrl$prob  # 或者其他合适的排序指标

df_comm_ctrl_top10 <- df_comm_ctrl %>%
  arrange(desc(score)) %>%
  head(15)

# 使用 pathway_name 作为信号通路标识
pairs_ctrl <- unique(df_comm_ctrl_top10$pathway_name)
print(pairs_ctrl)  # 检查筛选后的信号通路名称

png("ChordDiagram_Control_top10LR.png", width = 4800, height = 4800, res = 300, bg = "transparent")
circos.clear()
circos.par(gap.degree = 0)  # 可以尝试调整 gap.degree
p_chord_control <- netVisual_chord_gene(
  object      = cellchat_control,
  signaling   = pairs_ctrl,    
  color.use   = chord_colors,  
  show.legend = FALSE,         
  lab.cex     = 0.6            
)
print(p_chord_control)
dev.off()

# ----------- (2) 绘制 PD 组 Chord 图 -----------
df_comm_pd <- subsetCommunication(cellchat_pd, slot.name = "netP")
df_comm_pd <- df_comm_pd[df_comm_pd$pval < 0.05, ]
# 如果 p 值均为0，可以考虑直接用 prob 排序
df_comm_pd$score <- df_comm_pd$prob  # 或者其他合适的排序指标

df_comm_pd_top10 <- df_comm_pd %>%
  arrange(desc(score)) %>%
  head()

# 使用 pathway_name 作为信号通路标识
pairs_pd <- unique(df_comm_pd_top10$pathway_name)
print(pairs_pd)  # 检查筛选后的信号通路名称

png("ChordDiagram_PD_top10LR.png", width = 4800, height = 4800, res = 300, bg = "transparent")
circos.clear()
circos.par(gap.degree = 0)  # 可以尝试调整 gap.degree
p_chord_pd <- netVisual_chord_gene(
  object      = cellchat_pd,
  signaling   = pairs_pd,    
  color.use   = chord_colors,  
  show.legend = FALSE,         
  lab.cex     = 0.6            
)
print(p_chord_pd)
dev.off()

#############################################################################
# 模块2 查阅一共生成多少显著通路，自己定义感兴趣的通路分析
#############################################################################

# ----------- (3) 查看通路 -----------
library(dplyr)

# Control 组
df_comm_ctrl <- subsetCommunication(cellchat_control, slot.name = "netP")
df_comm_ctrl <- df_comm_ctrl[df_comm_ctrl$pval < 0.05, ]
df_comm_ctrl$score <- df_comm_ctrl$prob  # 用 prob 作为评分指标

sig_pathways_ctrl <- df_comm_ctrl %>%
  group_by(pathway_name) %>%
  summarise(
    count = n(),
    avg_score = mean(score)
  ) %>%
  arrange(desc(avg_score))
print("Control 组显著通路：")
print(sig_pathways_ctrl, n=Inf)

# PD 组
df_comm_pd <- subsetCommunication(cellchat_pd, slot.name = "netP")
df_comm_pd <- df_comm_pd[df_comm_pd$pval < 0.05, ]
df_comm_pd$score <- df_comm_pd$prob

sig_pathways_pd <- df_comm_pd %>%
  group_by(pathway_name) %>%
  summarise(
    count = n(),
    avg_score = mean(score)
  ) %>%
  arrange(desc(avg_score))
print("PD 组显著通路：")
print(sig_pathways_pd, n=Inf)

# ----------- (4) 选择通路 -----------

# 自定义选择你感兴趣的通路（可以同时指定多个）
selected_pathways <- c("CCL", "GALECTIN", "IGF", "SEMA3", "TWEAK")  

# 绘制 Control 组的 Chord 图
png("ChordDiagram_Control_selected.png", width = 4000, height = 4000, res = 300, bg = "transparent")
circos.clear()
# 如果通路较多，可以微调 gap.degree，这里设为0或小数值以确保空间足够
circos.par(gap.degree = 0)
p_chord_control <- netVisual_chord_gene(
  object      = cellchat_control,
  signaling   = selected_pathways,    
  color.use   = chord_colors,  
  show.legend = FALSE,         
  lab.cex     = 0.8            
)
print(p_chord_control)
dev.off()

# 绘制 PD 组的 Chord 图
png("ChordDiagram_PD_selected.png", width = 4000, height = 4000, res = 300, bg = "transparent")
circos.clear()
circos.par(gap.degree = 0)
p_chord_pd <- netVisual_chord_gene(
  object      = cellchat_pd,
  signaling   = selected_pathways,    
  color.use   = chord_colors,  
  show.legend = FALSE,         
  lab.cex     = 0.8            
)
print(p_chord_pd)
dev.off()






###############################
# 13) 绘制 Word Cloud
###############################
# (A) 通路 Word Cloud - Control
pathway_control_df <- comm_control_full %>%
  group_by(pathway_name) %>%
  summarize(prob_sum = sum(prob), .groups = "drop") %>%
  arrange(desc(prob_sum))
n_ctrl <- nrow(pathway_control_df)
color_vec_ctrl <- rep(brewer.pal(8, "Dark2"), length.out = n_ctrl)
color_vec_ctrl[1] <- "dodgerblue"

png("Integrated_WordCloud_Pathway_Control.png", width = 800, height = 800, 
    res = 300, bg = "transparent", type = "cairo")
par(bg = "transparent")
wordcloud(
  words         = pathway_control_df$pathway_name,
  freq          = pathway_control_df$prob_sum,
  scale         = c(4, 0.5),
  random.order  = FALSE,
  rot.per       = 0.1,
  colors        = color_vec_ctrl,
  random.color  = FALSE
)
dev.off()

# (B) 通路 Word Cloud - PD
pathway_pd_df <- comm_pd_full %>%
  group_by(pathway_name) %>%
  summarize(prob_sum = sum(prob), .groups = "drop") %>%
  arrange(desc(prob_sum))
n_pd <- nrow(pathway_pd_df)
color_vec_pd <- rep(brewer.pal(8, "Dark2"), length.out = n_pd)
color_vec_pd[1] <- "dodgerblue"

png("Integrated_WordCloud_Pathway_PD.png", width = 800, height = 800, 
    res = 300, bg = "transparent", type = "cairo")
par(bg = "transparent")
wordcloud(
  words         = pathway_pd_df$pathway_name,
  freq          = pathway_pd_df$prob_sum,
  scale         = c(4, 0.5),
  random.order  = FALSE,
  rot.per       = 0.1,
  colors        = color_vec_pd,
  random.color  = FALSE
)
dev.off()

# (C) 细胞对 Word Cloud
pair_name <- function(src, tgt) paste0(src, "->", tgt)
cellpair_control_df <- comm_control_full %>%
  mutate(pair = pair_name(source, target)) %>%
  group_by(pair) %>%
  summarize(prob_sum = sum(prob), .groups = "drop") %>%
  arrange(desc(prob_sum))
n_ctrl_pair <- nrow(cellpair_control_df)
color_vec_ctrl_pair <- rep(brewer.pal(8, "Dark2"), length.out = n_ctrl_pair)
color_vec_ctrl_pair[1] <- "dodgerblue"

png("Integrated_WordCloud_CellPair_Control.png", width = 800, height = 800, 
    res = 300, bg = "transparent", type = "cairo")
par(bg = "transparent")
wordcloud(
  words        = cellpair_control_df$pair,
  freq         = cellpair_control_df$prob_sum,
  scale        = c(4, 0.5),
  random.order = FALSE,
  rot.per      = 0.1,
  colors       = color_vec_ctrl_pair,
  random.color = FALSE
)
dev.off()

cellpair_pd_df <- comm_pd_full %>%
  mutate(pair = pair_name(source, target)) %>%
  group_by(pair) %>%
  summarize(prob_sum = sum(prob), .groups = "drop") %>%
  arrange(desc(prob_sum))
n_pd_pair <- nrow(cellpair_pd_df)
color_vec_pd_pair <- rep(brewer.pal(8, "Dark2"), length.out = n_pd_pair)
color_vec_pd_pair[1] <- "dodgerblue"

png("Integrated_WordCloud_CellPair_PD.png", width = 800, height = 800, 
    res = 300, bg = "transparent", type = "cairo")
par(bg = "transparent")
wordcloud(
  words        = cellpair_pd_df$pair,
  freq         = cellpair_pd_df$prob_sum,
  scale        = c(4, 0.5),
  random.order = FALSE,
  rot.per      = 0.1,
  colors       = color_vec_pd_pair,
  random.color = FALSE
)
dev.off()



cat("所有绘图完成，请查看前缀为 Integrated_ 的输出文件。\n")

# -------------------------------
# 14) UMAP 和 tSNE 可视化（Control + PD）
# -------------------------------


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
  "Plasma_cell"                  = "PC",
  "Regulatory_T_cell"            = "Treg",
  "Vascular_endothelial_cell"    = "VEC"
)

map_cell_name <- function(x) {
  if (is.na(x)) {
    return(NA)
  } else if (x %in% names(cell_abbrev)) {
    return(cell_abbrev[[x]])
  } else {
    return(x)
  }
}

# 读取整合的 Seurat 对象（注意路径和文件名需与前面一致）
seurat_obj <- readRDS("Integrated_Combined_Control_PD_Final.rds")

# 添加细胞简称信息，利用 map_cell_name 函数（注意：这里如果 map_cell_name 未定义，请确保在上方已定义）
seurat_obj$celltype_abbrev <- sapply(seurat_obj$celltype, map_cell_name)
seurat_obj$celltype_abbrev <- factor(seurat_obj$celltype_abbrev, levels = names(chord_colors))

# 若对象还未归一化、寻找高变基因、缩放、PCA，则预处理
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
seurat_obj <- ScaleData(seurat_obj, features = VariableFeatures(seurat_obj))
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj))

# 运行 UMAP 和 tSNE 降维
seurat_obj <- RunUMAP(seurat_obj, dims = 1:20)
seurat_obj <- RunTSNE(seurat_obj, dims = 1:20)

p_umap <- DimPlot(seurat_obj, reduction = "umap", group.by = "celltype_abbrev", label = FALSE, pt.size = 0.5) +
  scale_color_manual(values = chord_colors) +
  coord_fixed(ratio = 1) +
  theme_minimal(base_size = 16) +
  ggtitle("UMAP: Control + PD") +
  theme(panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        legend.background = element_rect(fill = "white", color = NA),
        text = element_text(color = "black"),
        aspect.ratio = 1)
print(p_umap)
ggsave("Integrated_UMAP.png", p_umap, width = 15, height = 8, dpi = 300, bg = "transparent")

p_tsne <- DimPlot(
  seurat_obj, 
  reduction = "tsne",             # 关键：切换为 t-SNE
  group.by = "celltype_abbrev",   # 这里替换成你想用来分组/上色的列
  label = FALSE,
  pt.size = 0.5,
  raster = FALSE                  # 关闭 raster 化，点就会是圆形
) +
  scale_color_manual(values = chord_colors) +
  coord_fixed(ratio = 1) +        # 让 x、y 比例一致
  theme_minimal(base_size = 16) +
  ggtitle("t-SNE: Control + PD") +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    text = element_text(color = "black"),
    aspect.ratio = 1
  )

print(p_tsne)
ggsave("Integrated_tSNE.png", p_tsne, width = 15, height = 8, dpi = 300, bg = "transparent")






library(magick)

# UMAP 与 TSNE 图片透明化
img_umap <- image_read("Integrated_UMAP.png")
img_umap_trans <- image_transparent(img_umap, "white")
image_write(img_umap_trans, "Integrated_UMAP_transparent.png")

img_tsne <- image_read("Integrated_TSNE.png")
img_tsne_trans <- image_transparent(img_tsne, "white")
image_write(img_tsne_trans, "Integrated_TSNE_transparent.png")

###############################
# 将 Bar 图 / RiverPlot 图 后处理成透明背景
###############################

# 处理 SignalingRole Bar 图文件（针对 Control 组和 PD 组）
bar_ctrl_files <- list.files(pattern = "^Integrated_SignalingRole_Bar_Control_.*\\.png$")
for(file in bar_ctrl_files) {
  img <- image_read(file)
  img_trans <- image_transparent(img, "white")
  new_file <- sub("\\.png$", "_transparent.png", file)
  image_write(img_trans, new_file)
  cat("Processed:", new_file, "\n")
}

bar_pd_files <- list.files(pattern = "^Integrated_SignalingRole_Bar_PD_.*\\.png$")
for(file in bar_pd_files) {
  img <- image_read(file)
  img_trans <- image_transparent(img, "white")
  new_file <- sub("\\.png$", "_transparent.png", file)
  image_write(img_trans, new_file)
  cat("Processed:", new_file, "\n")
}

# 处理 RiverPlot 图文件（包括 outgoing 和 incoming 版本）
river_files <- list.files(pattern = "^Integrated_RiverPlot_.*\\.png$")
for(file in river_files) {
  img <- image_read(file)
  img_trans <- image_transparent(img, "white")
  new_file <- sub("\\.png$", "_transparent.png", file)
  image_write(img_trans, new_file)
  cat("Processed:", new_file, "\n")
}

# 处理 Heatmap 图文件（包括 outgoing 和 incoming 版本）
heatmap_files <- list.files(pattern = "^Integrated_SignalingRole_Heatmap_.*\\.png$")
for(file in heatmap_files) {
  tryCatch({
    # 如果文件大小为 0，则跳过
    if(file.info(file)$size == 0) {
      cat("Skipped (0kb):", file, "\n")
    } else {
      img <- image_read(file)
      img_trans <- image_transparent(img, "white")
      new_file <- sub("\\.png$", "_transparent.png", file)
      image_write(img_trans, new_file)
      cat("Processed:", new_file, "\n")
    }
  }, error = function(e) {
    cat("Error processing", file, ":", e$message, "\n")
  })
}


# 查看 PD 和 Control 组各细胞数量
print(table(cellchat_pd@meta$celltype))
print(table(cellchat_pd@meta$idents_abbrev))
print(table(cellchat_control@meta$celltype))
print(table(cellchat_control@meta$idents_abbrev))
cat("所有绘图完成，请查看前缀为 Integrated_ 的输出文件.\n")
