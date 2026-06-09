#############################################
# STEP16: 二轮聚类：基于第一轮手动注释 (1st_manual_anno)
# 对所有细胞进行二轮聚类（分辨率设为 0.3），并生成肘型图用于评估 PCA 维度
#############################################

rm(list=ls())
gc()

library(Seurat)

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

#############################################
# (A) Control 组二轮聚类
#############################################

# 读取 Control 对象（确保之前已保存好手动注释的对象）
ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2_manual.rds")

# 获取所有第一轮手动注释的唯一标签
ctrl_annots <- unique(ctrl_obj$`1st_manual_anno`)
print(ctrl_annots)

# 【修改处】新建一列 "2nd_idents" 用于保存二轮聚类结果（保留原来的 2nd_idents 供后续手动注释使用）
ctrl_obj$`2nd_idents` <- NA

# 针对每个第一轮手动注释的细胞群分别进行二轮聚类
for (annot in ctrl_annots) {
  message("Processing Control subgroup: ", annot)
  
  # 提取该注释群的子集
  subset_obj <- subset(ctrl_obj, subset = `1st_manual_anno` == annot)
  
  # 二轮聚类流程：标准化、找高变基因、ScaleData、PCA
  subset_obj <- NormalizeData(subset_obj)
  subset_obj <- FindVariableFeatures(subset_obj, selection.method = "vst", nfeatures = 2000)
  subset_obj <- ScaleData(subset_obj, features = rownames(subset_obj))
  subset_obj <- RunPCA(subset_obj, features = VariableFeatures(object = subset_obj))
  
  # 生成肘型图（ElbowPlot），预览前50个PC（这里不保存PNG，可根据需要开启保存）
  ElbowPlot(subset_obj, ndims = 50)
  
  # 根据肘型图结果选择前多少个PC，这里默认使用1:15（你可根据肘型图调整）
  dims_to_use <- 1:15
  
  # 进行邻近图构建、聚类（分辨率设为 0.3）和 UMAP 降维
  subset_obj <- FindNeighbors(subset_obj, dims = dims_to_use)
  subset_obj <- FindClusters(subset_obj, resolution = 0.7)
  subset_obj <- RunUMAP(subset_obj, dims = dims_to_use)
  
  # 获取该子集的二轮聚类结果（聚类编号），构造新的标签，如 "T_cell_0"
  new_clusters <- Idents(subset_obj)
  new_labels <- paste0(annot, "_", new_clusters)
  
  # 【修改处】将二轮聚类结果保存到新列“2nd_idents”
  ctrl_obj$`2nd_idents`[Cells(subset_obj)] <- new_labels
  
  # 保存当前子集检查点，方便后续调试或重复运行
  saveRDS(subset_obj, file = paste0("Control_", annot, "_2nd_clustering.rds"))
  
  # 内存清理（可选）
  rm(subset_obj)
  gc()
}

# 查看二轮聚类结果分布（注意左侧为1st_manual_anno，右侧为2nd_idents）
print(table(ctrl_obj$`1st_manual_anno`, ctrl_obj$`2nd_idents`))

# 保存更新后的 Control 对象
saveRDS(ctrl_obj, "Integrated_all_control_final_anno_v2_manual_2nd.rds")
message("Control 组二轮聚类完成并保存！")

#############################################
# (B) PD 组二轮聚类
#############################################

# 读取 PD 对象（确保之前已保存好手动注释的对象）
pd_obj <- readRDS("Integrated_all_pd_final_anno_v2_manual.rds")

# 获取所有第一轮手动注释的唯一标签
pd_annots <- unique(pd_obj$`1st_manual_anno`)
print(pd_annots)

# 【修改处】新建“2nd_idents”列
pd_obj$`2nd_idents` <- NA

# 针对每个第一轮注释的细胞群分别进行二轮聚类
for (annot in pd_annots) {
  message("Processing PD subgroup: ", annot)
  
  # 提取该注释群的子集
  subset_obj <- subset(pd_obj, subset = `1st_manual_anno` == annot)
  
  # 二轮聚类流程
  subset_obj <- NormalizeData(subset_obj)
  subset_obj <- FindVariableFeatures(subset_obj, selection.method = "vst", nfeatures = 2000)
  subset_obj <- ScaleData(subset_obj, features = rownames(subset_obj))
  subset_obj <- RunPCA(subset_obj, features = VariableFeatures(object = subset_obj))
  
  # 生成肘型图，保存前50个PC的图像（这里选择预览）
  ElbowPlot(subset_obj, ndims = 50)
  
  dims_to_use <- 1:15  # 默认使用1:15，根据肘型图结果可调整
  
  subset_obj <- FindNeighbors(subset_obj, dims = dims_to_use)
  subset_obj <- FindClusters(subset_obj, resolution = 0.7)
  subset_obj <- RunUMAP(subset_obj, dims = dims_to_use)
  
  # 获取聚类结果，构造新标签（例如 "T_cell_0"）
  new_clusters <- Idents(subset_obj)
  new_labels <- paste0(annot, "_", new_clusters)
  
  # 【修改处】将二轮聚类结果保存到“2nd_idents”
  pd_obj$`2nd_idents`[Cells(subset_obj)] <- new_labels
  
  # 保存当前子集检查点
  saveRDS(subset_obj, file = paste0("PD_", annot, "_2nd_clustering.rds"))
  
  rm(subset_obj)
  gc()
}

# 查看 PD 组二轮聚类结果
print(table(pd_obj$`1st_manual_anno`, pd_obj$`2nd_idents`))

# 保存更新后的 PD 对象
saveRDS(pd_obj, "Integrated_all_pd_final_anno_v2_manual_2nd.rds")
message("PD 组二轮聚类完成并保存！")


rm(list=ls())
gc()

############################################
# STEP17: 二轮自动注释：基于二轮聚类结果（2nd_idents）
# 对 Control 组和 PD 组分别用不同参考数据库进行自动注释，
# 结果分别存储在新的列中，列名前缀为 "2nd_"
# 自动注释包括：
#   1) HumanPrimaryCellAtlasData  → 2nd_atlas_anno
#   2) BlueprintEncodeData         → 2nd_blueprint_anno
#   3) MonacoImmuneData            → 2nd_monaco_anno
#   4) NovershternHematopoieticData→ 2nd_novershtern_anno
############################################

# 加载必要包
library(Seurat)
library(SingleR)
library(celldex)
library(dplyr)
library(ggplot2)
library(monocle3)
library(SeuratWrappers)  # 提供 as.cell_data_set() 函数

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/human")

############################################
# (A) Control 组自动注释
############################################

# 读取 Control 对象（确保该对象中已包含二轮聚类结果，
# 且“2nd_idents”列已生成；若不存在，则复制“2nd_manual_anno”）
ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2_manual_2nd.rds")
DefaultAssay(ctrl_obj) <- "RNA"
cat("【Control】细胞数：", ncol(ctrl_obj), "\n")
if (!"2nd_idents" %in% colnames(ctrl_obj@meta.data)) {
  ctrl_obj$`2nd_idents` <- ctrl_obj$`2nd_manual_anno`
}
ctrl_obj$`2nd_idents` <- factor(ctrl_obj$`2nd_idents`)

# 提取 normalized 表达矩阵（注意：转换为 dense 可能需要大量内存）
expr_mat_ctrl <- as.matrix(GetAssayData(ctrl_obj, assay = "RNA", layer = "data"))

## 1) HumanPrimaryCellAtlasData 注释 → 2nd_atlas_anno
ref_ctrl <- HumanPrimaryCellAtlasData()
singler_atlas <- SingleR(
  test = expr_mat_ctrl,
  ref = ref_ctrl,
  clusters = ctrl_obj$`2nd_idents`,
  labels = ref_ctrl$label.fine
)
singler_atlas$labels <- gsub("cells$", "cell", singler_atlas$labels)
cluster_anno_atlas <- singler_atlas$labels
names(cluster_anno_atlas) <- levels(ctrl_obj$`2nd_idents`)
anno_vector_atlas <- cluster_anno_atlas[as.character(ctrl_obj$`2nd_idents`)]
names(anno_vector_atlas) <- colnames(ctrl_obj)
ctrl_obj <- AddMetaData(ctrl_obj, anno_vector_atlas, col.name = "2nd_atlas_anno")

## 2) BlueprintEncodeData 注释 → 2nd_blueprint_anno
ref_blueprint <- BlueprintEncodeData()
singler_blueprint <- SingleR(
  test = expr_mat_ctrl,
  ref = ref_blueprint,
  clusters = ctrl_obj$`2nd_idents`,
  labels = ref_blueprint$label.fine
)
singler_blueprint$labels <- gsub("cells$", "cell", singler_blueprint$labels)
cluster_anno_blueprint <- singler_blueprint$labels
names(cluster_anno_blueprint) <- levels(ctrl_obj$`2nd_idents`)
anno_vector_blueprint <- cluster_anno_blueprint[as.character(ctrl_obj$`2nd_idents`)]
names(anno_vector_blueprint) <- colnames(ctrl_obj)
ctrl_obj <- AddMetaData(ctrl_obj, anno_vector_blueprint, col.name = "2nd_blueprint_anno")

## 3) MonacoImmuneData 注释 → 2nd_monaco_anno
ref_monaco <- MonacoImmuneData()
singler_monaco <- SingleR(
  test = expr_mat_ctrl,
  ref = ref_monaco,
  clusters = ctrl_obj$`2nd_idents`,
  labels = ref_monaco$label.fine
)
singler_monaco$labels <- gsub("cells$", "cell", singler_monaco$labels)
cluster_anno_monaco <- singler_monaco$labels
names(cluster_anno_monaco) <- levels(ctrl_obj$`2nd_idents`)
anno_vector_monaco <- cluster_anno_monaco[as.character(ctrl_obj$`2nd_idents`)]
names(anno_vector_monaco) <- colnames(ctrl_obj)
ctrl_obj <- AddMetaData(ctrl_obj, anno_vector_monaco, col.name = "2nd_monaco_anno")

## 4) NovershternHematopoieticData 注释 → 2nd_novershtern_anno
ref_novershtern <- NovershternHematopoieticData()
singler_novershtern <- SingleR(
  test = expr_mat_ctrl,
  ref = ref_novershtern,
  clusters = ctrl_obj$`2nd_idents`,
  labels = ref_novershtern$label.fine
)
singler_novershtern$labels <- gsub("cells$", "cell", singler_novershtern$labels)
cluster_anno_novershtern <- singler_novershtern$labels
names(cluster_anno_novershtern) <- levels(ctrl_obj$`2nd_idents`)
anno_vector_novershtern <- cluster_anno_novershtern[as.character(ctrl_obj$`2nd_idents`)]
names(anno_vector_novershtern) <- colnames(ctrl_obj)
ctrl_obj <- AddMetaData(ctrl_obj, anno_vector_novershtern, col.name = "2nd_novershtern_anno")

cat("\n【Control】 自动注释汇总：\n")
print(table(ctrl_obj$`2nd_idents`, ctrl_obj$`2nd_atlas_anno`))
print(table(ctrl_obj$`2nd_idents`, ctrl_obj$`2nd_blueprint_anno`))
print(table(ctrl_obj$`2nd_idents`, ctrl_obj$`2nd_monaco_anno`))
print(table(ctrl_obj$`2nd_idents`, ctrl_obj$`2nd_novershtern_anno`))

saveRDS(ctrl_obj, "Integrated_all_control_final_anno_v2_manual_2nd_auto.rds")
cat("Control 组二轮自动注释完成并保存为 'Integrated_all_control_final_anno_v2_manual_2nd_auto.rds'\n")


############################################
# (B) PD 组自动注释
############################################

rm(list=ls())
gc()

library(Seurat)
library(SingleR)
library(celldex)
library(dplyr)
library(ggplot2)
library(monocle3)
library(SeuratWrappers)  # 提供 as.cell_data_set() 函数

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/human")

pd_obj <- readRDS("Integrated_all_pd_final_anno_v2_manual_2nd.rds")
DefaultAssay(pd_obj) <- "RNA"
cat("【PD】 细胞数：", ncol(pd_obj), "\n")
if (!"2nd_idents" %in% colnames(pd_obj@meta.data)) {
  pd_obj$`2nd_idents` <- pd_obj$`2nd_manual_anno`
}
pd_obj$`2nd_idents` <- factor(pd_obj$`2nd_idents`)
expr_mat_pd <- as.matrix(GetAssayData(pd_obj, assay = "RNA", slot = "data"))

## 1) HumanPrimaryCellAtlasData 注释 → 2nd_atlas_anno
ref_pd <- HumanPrimaryCellAtlasData()
singler_pd_atlas <- SingleR(
  test = expr_mat_pd,
  ref = ref_pd,
  clusters = pd_obj$`2nd_idents`,
  labels = ref_pd$label.fine
)
singler_pd_atlas$labels <- gsub("cells$", "cell", singler_pd_atlas$labels)
cluster_anno_pd_atlas <- singler_pd_atlas$labels
names(cluster_anno_pd_atlas) <- levels(pd_obj$`2nd_idents`)
anno_vector_pd_atlas <- cluster_anno_pd_atlas[as.character(pd_obj$`2nd_idents`)]
names(anno_vector_pd_atlas) <- colnames(pd_obj)
pd_obj <- AddMetaData(pd_obj, anno_vector_pd_atlas, col.name = "2nd_atlas_anno")

## 2) BlueprintEncodeData 注释 → 2nd_blueprint_anno
ref_blueprint_pd <- BlueprintEncodeData()
singler_pd_blueprint <- SingleR(
  test = expr_mat_pd,
  ref = ref_blueprint_pd,
  clusters = pd_obj$`2nd_idents`,
  labels = ref_blueprint_pd$label.fine
)
singler_pd_blueprint$labels <- gsub("cells$", "cell", singler_pd_blueprint$labels)
cluster_anno_pd_blueprint <- singler_pd_blueprint$labels
names(cluster_anno_pd_blueprint) <- levels(pd_obj$`2nd_idents`)
anno_vector_pd_blueprint <- cluster_anno_pd_blueprint[as.character(pd_obj$`2nd_idents`)]
names(anno_vector_pd_blueprint) <- colnames(pd_obj)
pd_obj <- AddMetaData(pd_obj, anno_vector_pd_blueprint, col.name = "2nd_blueprint_anno")

## 3) MonacoImmuneData 注释 → 2nd_monaco_anno
ref_monaco_pd <- MonacoImmuneData()
singler_pd_monaco <- SingleR(
  test = expr_mat_pd,
  ref = ref_monaco_pd,
  clusters = pd_obj$`2nd_idents`,
  labels = ref_monaco_pd$label.fine
)
singler_pd_monaco$labels <- gsub("cells$", "cell", singler_pd_monaco$labels)
cluster_anno_pd_monaco <- singler_pd_monaco$labels
names(cluster_anno_pd_monaco) <- levels(pd_obj$`2nd_idents`)
anno_vector_pd_monaco <- cluster_anno_pd_monaco[as.character(pd_obj$`2nd_idents`)]
names(anno_vector_pd_monaco) <- colnames(pd_obj)
pd_obj <- AddMetaData(pd_obj, anno_vector_pd_monaco, col.name = "2nd_monaco_anno")

## 4) NovershternHematopoieticData 注释 → 2nd_novershtern_anno
ref_novershtern_pd <- NovershternHematopoieticData()
singler_pd_novershtern <- SingleR(
  test = expr_mat_pd,
  ref = ref_novershtern_pd,
  clusters = pd_obj$`2nd_idents`,
  labels = ref_novershtern_pd$label.fine
)
singler_pd_novershtern$labels <- gsub("cells$", "cell", singler_pd_novershtern$labels)
cluster_anno_pd_novershtern <- singler_pd_novershtern$labels
names(cluster_anno_pd_novershtern) <- levels(pd_obj$`2nd_idents`)
anno_vector_pd_novershtern <- cluster_anno_pd_novershtern[as.character(pd_obj$`2nd_idents`)]
names(anno_vector_pd_novershtern) <- colnames(pd_obj)
pd_obj <- AddMetaData(pd_obj, anno_vector_pd_novershtern, col.name = "2nd_novershtern_anno")

cat("\n【PD】 自动注释汇总：\n")
print(table(pd_obj$`2nd_idents`, pd_obj$`2nd_atlas_anno`))
print(table(pd_obj$`2nd_idents`, pd_obj$`2nd_blueprint_anno`))
print(table(pd_obj$`2nd_idents`, pd_obj$`2nd_monaco_anno`))
print(table(pd_obj$`2nd_idents`, pd_obj$`2nd_novershtern_anno`))

saveRDS(pd_obj, "Integrated_all_pd_final_anno_v2_manual_2nd_auto.rds")
cat("PD 组二轮自动注释完成并保存为 'Integrated_all_pd_final_anno_v2_manual_2nd_auto.rds'\n")

# 清理内存
rm(list=ls())
gc()

# 加载必要包
library(Seurat)
library(dplyr)
library(tidyr)

# 导入已经包含二轮自动注释信息的 Seurat 对象
# 请确保文件名与你保存时一致
ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2_manual_2nd_auto.rds")
pd_obj   <- readRDS("Integrated_all_pd_final_anno_v2_manual_2nd_auto.rds")
#############################################
# 计算 Marker 基因并保存（使用 2nd_idents 作为细胞身份）
#############################################
Idents(ctrl_obj) <- ctrl_obj$`2nd_idents`
markers_ctrl_2nd <- FindAllMarkers(
  object = ctrl_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
library(stringr)
library(dplyr)
markers_ctrl_2nd <- markers_ctrl_2nd %>%
  mutate(celltype = str_extract(cluster, "^[A-Za-z_]+"),
         clusternum = as.numeric(str_extract(cluster, "[0-9]+"))) %>%
  arrange(celltype, clusternum) %>%
  select(-celltype, -clusternum)
write.csv(markers_ctrl_2nd, "Control_2ndCluster_Marker_Genes.csv", row.names = FALSE)

Idents(pd_obj) <- pd_obj$`2nd_idents`
markers_pd_2nd <- FindAllMarkers(
  object = pd_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)
markers_pd_2nd <- markers_pd_2nd %>%
  mutate(celltype = str_extract(cluster, "^[A-Za-z_]+"),
         clusternum = as.numeric(str_extract(cluster, "[0-9]+"))) %>%
  arrange(celltype, clusternum) %>%
  select(-celltype, -clusternum)
write.csv(markers_pd_2nd, "PD_2ndCluster_Marker_Genes.csv", row.names = FALSE)

#############################################
# 汇总自动注释结果 —— 按 2nd_idents 汇总各自动注释方式的结果
#############################################
library(dplyr)
library(tidyr)
ctrl_summary <- ctrl_obj@meta.data %>%
  select(`2nd_idents`, `2nd_atlas_anno`, `2nd_blueprint_anno`, `2nd_monaco_anno`, `2nd_novershtern_anno`) %>%
  group_by(`2nd_idents`) %>%
  summarise(across(everything(), ~ paste(unique(.), collapse = ", "))) %>%
  arrange(`2nd_idents`)
cat("\n【Control】 自动注释汇总（按 2nd_idents）：\n")
# 设置选项
options(pillar.width = Inf)
options(width = 10000)
print(ctrl_summary, width = Inf, n = Inf)

pd_summary <- pd_obj@meta.data %>%
  select(`2nd_idents`, `2nd_atlas_anno`, `2nd_blueprint_anno`, 
         `2nd_monaco_anno`, `2nd_novershtern_anno`) %>% 
  group_by(`2nd_idents`) %>%
  summarise(across(everything(), ~ paste(unique(.), collapse = ", "))) %>%
  arrange(`2nd_idents`)
cat("\n【PD】 自动注释汇总（按 2nd_idents）：\n")
# 设置选项
options(pillar.width = Inf)
options(width = 10000)
print(pd_summary, width = Inf, n = Inf)









# -------------------------------
# 完整代码：基于 marker 同义词扩展对 Control 和 PD 组细胞进行二级聚类注释
# 并将每个簇对各细胞类型的匹配数和达标情况分别输出为独立列
# （新的上皮分类：Basal_epithelial_cell、Barrier_epithelial_cell、Mucosal_epithelial_cell）
# -------------------------------

# 加载必要的 R 包
library(dplyr)
library(tidyr)
library(stringr)
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/human")

# 读取 Control 和 PD 的二级聚类 Marker 文件
control_markers <- read.csv("Control_2ndCluster_Marker_Genes.csv", stringsAsFactors = FALSE)
pd_markers <- read.csv("PD_2ndCluster_Marker_Genes.csv", stringsAsFactors = FALSE)

# 检查数据是否包含 'cluster' 和 'gene' 两列
if (!all(c("cluster", "gene") %in% colnames(control_markers))) {
  stop("Control 数据缺少 'cluster' 或 'gene' 列，请检查输入文件。")
}
if (!all(c("cluster", "gene") %in% colnames(pd_markers))) {
  stop("PD 数据缺少 'cluster' 或 'gene' 列，请检查输入文件。")
}

# 统一基因名称为大写
control_markers$gene <- toupper(control_markers$gene)
pd_markers$gene <- toupper(pd_markers$gene)

# -------------------------------
# 定义阈值
# 对于非上皮细胞，要求 3 个 marker；对于上皮子类（新分类），严格要求 5 个 marker
# -------------------------------
DEFAULT_THRESHOLD <- 3
EPITHELIAL_THRESHOLD <- 5

# -------------------------------
# 定义基因同义词映射表（扩展版）
# -------------------------------
gene_synonyms <- list(
  "NT5E" = c("NT5E", "CD73", "ECTO-5'-NUCLEOTIDASE"),
  "THY1" = c("THY1", "CD90"),
  "ENG"  = c("ENG", "CD105"),
  "MS4A1"= c("MS4A1", "CD20"),
  "ITGAX"= c("ITGAX", "CD11C"),
  "CD14" = c("CD14", "LPSR"),
  "FCGR3A"= c("FCGR3A", "CD16"),
  "CD68" = c("CD68", "GP110"),
  "CD163"= c("CD163", "M130"),
  "PDGFRB"= c("PDGFRB", "CD140B"),
  "CD1A" = c("CD1A", "R1"),
  "LANGERIN" = c("LANGERIN", "CD207"),
  "CD27" = c("CD27", "TNFRSF7"),
  "CD34" = c("CD34", "GP105-120"),
  "CD44" = c("CD44", "PGP1"),
  "KIT"  = c("KIT", "CD117"),
  "PROM1"= c("PROM1", "CD133"),
  "VCAM1"= c("VCAM1", "CD106"),
  "ICAM1"= c("ICAM1", "CD54"),
  "SELE" = c("SELE", "CD62E"),
  "NKG7" = c("NKG7", "GMP-17"),
  "FOXP3"= c("FOXP3", "IK2"),
  "ALPL" = c("ALPL", "TNAP"),
  "GZMB" = c("GZMB", "CTLA1"),
  "CSPG4" = c("CSPG4", "NG2"),
  "MCAM" = c("MCAM", "CD146"),
  "S100A8"= c("S100A8", "MRP8"),
  "S100A9"= c("S100A9", "MRP14")
)

# -------------------------------
# 定义扩展 marker 列表的函数
# -------------------------------
expand_markers <- function(markers) {
  unique(unlist(lapply(markers, function(gene) {
    if (gene %in% names(gene_synonyms)) {
      return(gene_synonyms[[gene]])
    } else {
      return(gene)
    }
  })))
}

# -------------------------------
# 定义新的细胞类型 marker 列表（每个类型5个 marker）
# 包括新的上皮分类和各免疫细胞、纤维细胞亚型
# -------------------------------
cell_markers_multi <- list(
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

# -------------------------------
# 定义辅助函数：归一化细胞类型名称
# 使其只有首字母大写，其余小写，并确保仅以 "_cell" 结尾（若已结尾则不再追加）
# -------------------------------
normalize_cell_type <- function(x) {
  parts <- unlist(strsplit(x, "/"))
  parts <- sapply(parts, function(p) {
    p <- tolower(p)
    p <- paste0(toupper(substr(p, 1, 1)), substr(p, 2, nchar(p)))
    if (!grepl("_cell$", p)) {
      p <- paste0(p, "_cell")
    }
    return(p)
  })
  paste(parts, collapse = "/")
}

# -------------------------------
# 定义函数用于计算每个簇对各细胞类型的匹配情况
# 返回 scores 和 eligible 两个命名向量
# -------------------------------
compute_scores <- function(genes) {
  scores <- sapply(names(cell_markers_multi), function(ct) {
    sum(genes %in% cell_markers_multi[[ct]]$markers)
  })
  reqs <- sapply(cell_markers_multi, function(x) x$req)
  eligible <- scores >= reqs
  list(scores = scores, eligible = eligible)
}

# -------------------------------
# 定义预测函数：基于每个簇的 scores 和 eligible 确定最终注释
# 当平局时返回所有候选类型，用斜杠连接
# 这里为 Helper_T_cell、Gamma_delta_T_cell、Cytotoxic_T_cell 加入自定义条件
# -------------------------------
predict_cell_type <- function(genes) {
  cs <- compute_scores(genes)
  scores <- cs$scores
  ratios <- scores / sapply(cell_markers_multi, function(x) x$req)
  eligible <- cs$eligible
  
  # 自定义条件：Helper_T_cell 必须表达 CD4 且其它辅助 T 细胞 marker 至少1个
  if ("Helper_T_cell" %in% names(cell_markers_multi)) {
    if (eligible["Helper_T_cell"]) {
      helper_markers <- toupper(c("CD4", "IL7R", "CCR7", "TCF7", "CD3D"))
      if (!("CD4" %in% genes)) {
        eligible["Helper_T_cell"] <- FALSE
      } else {
        additional <- setdiff(helper_markers, "CD4")
        if (sum(genes %in% additional) < 1) {
          eligible["Helper_T_cell"] <- FALSE
        }
      }
    }
  }
  
  # 自定义条件：Gamma_delta_T_cell 要求至少检测到 TRDV1 或 TRDC
  if ("Gamma_delta_T_cell" %in% names(cell_markers_multi)) {
    if (eligible["Gamma_delta_T_cell"]) {
      gamma_markers <- toupper(c("TRDV1", "TRDC"))
      if (sum(genes %in% gamma_markers) < 1) {
        eligible["Gamma_delta_T_cell"] <- FALSE
      }
    }
  }
  
  # 自定义条件：Cytotoxic_T_cell 要求至少表达 CD8A 或 CD8B
  if ("Cytotoxic_T_cell" %in% names(cell_markers_multi)) {
    if (eligible["Cytotoxic_T_cell"]) {
      cyto_markers <- toupper(c("CD8A", "CD8B"))
      if (sum(genes %in% cyto_markers) < 1) {
        eligible["Cytotoxic_T_cell"] <- FALSE
      }
    }
  }
  
  # 调试输出
  cat("Cluster genes:", paste(genes, collapse = ","), "\n")
  cat("Scores:", paste(names(scores), scores, sep = "=", collapse = ", "), "\n")
  cat("Eligible:", paste(names(eligible), eligible, sep = "=", collapse = ", "), "\n\n")
  
  if (any(eligible)) {
    elig_ratios <- ratios[eligible]
    max_ratio <- max(elig_ratios)
    tied_types <- names(elig_ratios)[which(elig_ratios == max_ratio)]
    return(normalize_cell_type(paste(tied_types, collapse = "/")))
  } else {
    if (scores["Basal_epithelial_cell"] < cell_markers_multi[["Basal_epithelial_cell"]]$req) {
      scores["Basal_epithelial_cell"] <- 0
    }
    if (max(scores) > 0) {
      max_score <- max(scores)
      tied_types <- names(scores)[which(scores == max_score)]
      return(normalize_cell_type(paste(tied_types, collapse = "/")))
    } else {
      return(NA_character_)
    }
  }
}

# -------------------------------
# 定义注释函数：对每个簇进行预测，并将各细胞类型的 score 与 eligible 输出为独立列
# -------------------------------
process_annotation <- function(markers_data, output_file) {
  cluster_genes <- markers_data %>%
    group_by(cluster) %>%
    summarise(genes = list(unique(gene)), .groups = "drop")
  
  cluster_genes <- cluster_genes %>%
    rowwise() %>%
    mutate(
      scores_vec = list(compute_scores(genes)$scores),
      eligible_vec = list(compute_scores(genes)$eligible),
      predicted_cell_type = predict_cell_type(genes)
    ) %>%
    ungroup()
  
  cluster_genes <- cluster_genes %>%
    unnest_wider(scores_vec, names_sep = "_score_") %>%
    unnest_wider(eligible_vec, names_sep = "_eligible_")
  
  names(cluster_genes) <- sub("^scores_vec_score_", "score_", names(cluster_genes))
  names(cluster_genes) <- sub("^eligible_vec_eligible_", "eligible_", names(cluster_genes))
  
  out_cols <- c("cluster", "predicted_cell_type", 
                grep("^score_", names(cluster_genes), value = TRUE),
                grep("^eligible_", names(cluster_genes), value = TRUE))
  final_df <- cluster_genes[, out_cols]
  
  write.csv(final_df, output_file, row.names = FALSE)
  cat("细胞类型注释已完成，结果保存至", output_file, "\n")
}

# -------------------------------
# 运行注释函数
# -------------------------------
process_annotation(control_markers, "Integrated_Control_Cell_new_Annotations.csv")
process_annotation(pd_markers, "Integrated_PD_Cell_new_Annotations.csv")













############################################
# STEP18: 二轮手动注释 (2nd_manual_anno) after restart
# 目标：根据已有的 2nd_idents 列生成新的手动注释列 2nd_manual_anno，
# 保留原始 2nd_idents，不覆盖；同时去除 NA 水平
############################################

# 1) 清空环境并加载包
rm(list = ls())
gc()

library(Seurat)
library(dplyr)

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/human")  # 修改为实际路径

############################################
# (A) 读取带有二轮聚类和自动注释信息的对象 (Control 和 PD)
############################################
ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2_manual_2nd_auto.rds")
pd_obj   <- readRDS("Integrated_all_pd_final_anno_v2_manual_2nd_auto.rds")

cat("\n[Control] 对象细胞数:", ncol(ctrl_obj), 
    "\n已有列:", paste(colnames(ctrl_obj@meta.data), collapse=", "), "\n")
cat("\n[PD] 对象细胞数:", ncol(pd_obj),
    "\n已有列:", paste(colnames(pd_obj@meta.data), collapse=", "), "\n")

############################################
# (B) 针对 Control 组：生成新的手动注释列 2nd_manual_anno
############################################
# 定义 Control 组的映射（左边：2nd_idents；右边：手动注释名称）
manual_map_control <- c(
  # B_cell_x
  "B_cell_0" = "Plasma_cell",
  "B_cell_1" = "Memory_B_cell",
  "B_cell_2" = "Memory_B_cell",
  "B_cell_3" = "Plasma_cell",
  "B_cell_4" = "Memory_B_cell",
  "B_cell_5" = "Plasma_cell",
  "B_cell_6" = "Plasma_cell",
  "B_cell_7" = "Plasma_cell",
  "B_cell_8" = "Memory_B_cell",
  "B_cell_9" = "Plasma_cell",
  
  # Endothelial_cell_x
  "Endothelial_cell_0"  = "Vascular_endothelial_cell",
  "Endothelial_cell_1"  = "Vascular_endothelial_cell",
  "Endothelial_cell_2"  = "Vascular_endothelial_cell",
  "Endothelial_cell_3"  = "Vascular_endothelial_cell",
  "Endothelial_cell_4"  = "Vascular_endothelial_cell",
  "Endothelial_cell_5"  = "Vascular_endothelial_cell",
  "Endothelial_cell_6"  = "Vascular_endothelial_cell",
  "Endothelial_cell_7"  = "Lymphatic_endothelial_cell",
  "Endothelial_cell_8"  = "Vascular_endothelial_cell",
  "Endothelial_cell_9"  = "Vascular_endothelial_cell",
  "Endothelial_cell_10" = "Vascular_endothelial_cell",
  "Endothelial_cell_11" = "Vascular_endothelial_cell",
  "Endothelial_cell_12" = "Vascular_endothelial_cell",
  "Endothelial_cell_13" = "Vascular_endothelial_cell",
  
  # Epithelial_cell_x
  "Epithelial_cell_0"  = "Barrier_epithelial_cell",
  "Epithelial_cell_1"  = "Basal_epithelial_cell",
  "Epithelial_cell_2"  = "Basal_epithelial_cell",
  "Epithelial_cell_3"  = "Basal_epithelial_cell",
  "Epithelial_cell_4"  = "Barrier_epithelial_cell", 
  "Epithelial_cell_5"  = "Basal_epithelial_cell",
  "Epithelial_cell_6"  = "Doublets",
  "Epithelial_cell_7"  = "Basal_epithelial_cell",
  "Epithelial_cell_8"  = "Mucosal_epithelial_cell",
  "Epithelial_cell_9"  = "Basal_epithelial_cell",
  "Epithelial_cell_10" = "Mucosal_epithelial_cell",
  "Epithelial_cell_11" = "Doublets",
  "Epithelial_cell_12" = "Doublets",
  "Epithelial_cell_13" = "Basal_epithelial_cell", 
  "Epithelial_cell_14" = "Merkel_cell",
  
  # Monocyte_x
  "Monocyte_0"  = "Macrophage",
  "Monocyte_1"  = "Macrophage",
  "Monocyte_2"  = "Dendritic_cell",
  "Monocyte_3"  = "Monocyte",
  "Monocyte_4"  = "Dendritic_cell",
  "Monocyte_5"  = "Dendritic_cell",
  "Monocyte_6"  = "Dendritic_cell",
  "Monocyte_7"  = "Macrophage",
  "Monocyte_8"  = "Dendritic_cell",
  "Monocyte_9"  = "Monocyte",
  "Monocyte_10" = "Dendritic_cell",
  "Monocyte_11" = "Dendritic_cell",
  "Monocyte_12" = "Macrophage",
  "Monocyte_13" = "Neutrophil",
  "Monocyte_14" = "Dendritic_cell",
  
  # T_cell_x
  "T_cell_0"  = "Helper_T_cell",
  "T_cell_1"  = "Helper_T_cell",
  "T_cell_2"  = "Doublets",
  "T_cell_3"  = "Cytotoxic_T_cell",
  "T_cell_4"  = "Helper_T_cell",
  "T_cell_5"  = "Helper_T_cell",
  "T_cell_6"  = "Cytotoxic_T_cell",
  "T_cell_7"  = "Cytotoxic_T_cell",
  "T_cell_8"  = "Cytotoxic_T_cell",
  "T_cell_9"  = "Natural_killer_cell",
  "T_cell_10" = "Natural_killer_cell",
  "T_cell_11" = "Natural_killer_cell",
  "T_cell_12" = "Regulatory_T_cell",
  "T_cell_13" = "Helper_T_cell",
  "T_cell_14" = "Regulatory_T_cell",
  "T_cell_15" = "Cytotoxic_T_cell",
  
  # Tissue_stem_cell_x
  "Tissue_stem_cell_0"  = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_1"  = "Gingival_fibroblast",
  "Tissue_stem_cell_2"  = "Myofibroblast",
  "Tissue_stem_cell_3"  = "Doublets", #
  "Tissue_stem_cell_4"  = "Myofibroblast",
  "Tissue_stem_cell_5"  = "Gingival_fibroblast",
  "Tissue_stem_cell_6"  = "Inflammatory_fibroblast",
  "Tissue_stem_cell_7"  = "Gingival_fibroblast",
  "Tissue_stem_cell_8"  = "Gingival_fibroblast",
  "Tissue_stem_cell_9"  = "Myofibroblast",
  "Tissue_stem_cell_10" = "Myofibroblast",
  "Tissue_stem_cell_11" = "Gingival_fibroblast",
  "Tissue_stem_cell_12" = "Gingival_fibroblast",
  "Tissue_stem_cell_13" = "Gingival_fibroblast",
  "Tissue_stem_cell_14" = "Doublets",
  
  # unknown_x
  "unknown_0"  = "Mast_cell",
  "unknown_1"  = "Mast_cell",
  "unknown_10" = "Mast_cell",
  "unknown_11" = "Gingival_fibroblast",
  "unknown_12" = "Gingival_fibroblast",
  "unknown_13" = "Mast_cell",
  "unknown_14" = "Melanocyte",
  "unknown_2"  = "Gingival_fibroblast",
  "unknown_3"  = "Mast_cell",
  "unknown_4"  = "Inflammatory_fibroblast", #
  "unknown_5"  = "Gingival_fibroblast",
  "unknown_6"  = "Mast_cell",
  "unknown_7"  = "Doublets", #
  "unknown_8"  = "Gingival_fibroblast",
  "unknown_9"  = "Mast_cell"
)
# 注意：本步骤只生成新的手动注释列，不会修改原有的 2nd_idents 列
ctrl_obj$`2nd_manual_anno` <- unname(manual_map_control[ as.character(ctrl_obj$`2nd_idents`) ])

############################################
# (C) 针对 PD 组：新建 `2nd_manual_anno` 映射
############################################
manual_map_pd <- c(
  # ===================== B_cell_x =====================
  "B_cell_0"  = "Memory_B_cell",
  "B_cell_1"  = "Plasma_cell",
  "B_cell_10" = "Memory_B_cell",
  "B_cell_11" = "Doublets",
  "B_cell_12" = "Memory_B_cell",
  "B_cell_13" = "Plasma_cell",
  "B_cell_2"  = "Plasma_cell",
  "B_cell_3"  = "Plasma_cell",
  "B_cell_4"  = "Plasma_cell",
  "B_cell_5"  = "Plasma_cell",
  "B_cell_6"  = "Plasma_cell",
  "B_cell_7"  = "Plasma_cell",
  "B_cell_8"  = "Plasma_cell",
  "B_cell_9"  = "Plasma_cell",
  
  # ===================== Endothelial_cell_x =====================
  "Endothelial_cell_0"  = "Vascular_endothelial_cell",
  "Endothelial_cell_1"  = "Vascular_endothelial_cell",
  "Endothelial_cell_10" = "Vascular_endothelial_cell",
  "Endothelial_cell_11" = "Lymphatic_endothelial_cell",
  "Endothelial_cell_12" = "Vascular_endothelial_cell",
  "Endothelial_cell_13" = "Vascular_endothelial_cell",
  "Endothelial_cell_14" = "Vascular_endothelial_cell",
  "Endothelial_cell_15" = "Vascular_endothelial_cell",
  "Endothelial_cell_2"  = "Vascular_endothelial_cell",
  "Endothelial_cell_3"  = "Vascular_endothelial_cell",
  "Endothelial_cell_4"  = "Vascular_endothelial_cell",
  "Endothelial_cell_5"  = "Vascular_endothelial_cell",
  "Endothelial_cell_6"  = "Vascular_endothelial_cell",
  "Endothelial_cell_7"  = "Vascular_endothelial_cell",
  "Endothelial_cell_8"  = "Vascular_endothelial_cell",
  "Endothelial_cell_9"  = "Vascular_endothelial_cell",
  
  # ===================== Epithelial_cell_x =====================
  "Epithelial_cell_0" = "Mucosal_epithelial_cell",
  "Epithelial_cell_1" = "Basal_epithelial_cell",
  "Epithelial_cell_2" = "Mucosal_epithelial_cell",
  "Epithelial_cell_3" = "Mucosal_epithelial_cell",
  "Epithelial_cell_4" = "Mucosal_epithelial_cell",
  "Epithelial_cell_5" = "Basal_epithelial_cell",
  "Epithelial_cell_6" = "Basal_epithelial_cell",
  "Epithelial_cell_7" = "Mucosal_epithelial_cell",
  "Epithelial_cell_8" = "Mucosal_epithelial_cell",
  
  # ===================== Monocyte_x =====================
  "Monocyte_0"  = "Monocyte",
  "Monocyte_1"  = "Monocyte",
  "Monocyte_10" = "Neutrophil",
  "Monocyte_11" = "Dendritic_cell",
  "Monocyte_12" = "Helper_T_cell",
  "Monocyte_13" = "Helper_T_cell",
  "Monocyte_14" = "Dendritic_cell",
  "Monocyte_2"  = "Macrophage",
  "Monocyte_3"  = "Macrophage",
  "Monocyte_4"  = "Macrophage",
  "Monocyte_5"  = "Macrophage",
  "Monocyte_6"  = "Dendritic_cell",
  "Monocyte_7"  = "Dendritic_cell",
  "Monocyte_8"  = "Dendritic_cell",
  "Monocyte_9"  = "Dendritic_cell",
  
  # ===================== T_cell_x =====================
  "T_cell_0"  = "Helper_T_cell",
  "T_cell_1"  = "Helper_T_cell",
  "T_cell_10" = "Natural_killer_cell",
  "T_cell_11" = "Helper_T_cell",
  "T_cell_12" = "Helper_T_cell",
  "T_cell_2"  = "Cytotoxic_T_cell",
  "T_cell_3"  = "Helper_T_cell",
  "T_cell_4"  = "Cytotoxic_T_cell",
  "T_cell_5"  = "Helper_T_cell",
  "T_cell_6"  = "Helper_T_cell",
  "T_cell_7"  = "Doublets",
  "T_cell_8"  = "Natural_killer_cell",
  "T_cell_9"  = "Helper_T_cell",
  
  # ===================== Tissue_stem_cell_x =====================
  "Tissue_stem_cell_0"  = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_1"  = "Gingival_fibroblast",
  "Tissue_stem_cell_10" = "Gingival_fibroblast",
  "Tissue_stem_cell_11" = "Gingival_fibroblast",
  "Tissue_stem_cell_12" = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_13" = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_14" = "Gingival_fibroblast",
  "Tissue_stem_cell_15" = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_2"  = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_3"  = "Gingival_fibroblast",
  "Tissue_stem_cell_4"  = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_5"  = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_6"  = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_7"  = "Inflammatory_fibroblast", #
  "Tissue_stem_cell_8"  = "Gingival_fibroblast",
  "Tissue_stem_cell_9"  = "Inflammatory_fibroblast",
  
  
  # ===================== unknown_x =====================
  "unknown_0"  = "Myofibroblast",
  "unknown_1"  = "Myofibroblast",
  "unknown_10" = "Mast_cell",
  "unknown_11" = "Dendritic_cell",
  "unknown_12" = "Dendritic_cell",
  "unknown_13" = "Plasma_cell",
  "unknown_14" = "Helper_T_cell",
  "unknown_15" = "Mucosal_epithelial_cell",
  "unknown_16" = "Mast_cell",
  "unknown_2"  = "Myofibroblast",
  "unknown_3"  = "Mast_cell",
  "unknown_4"  = "Myofibroblast",
  "unknown_5"  = "Mast_cell",
  "unknown_6"  = "Mast_cell",
  "unknown_7"  = "Myofibroblast",
  "unknown_8"  = "Myofibroblast",
  "unknown_9"  = "Helper_T_cell"
)
# 将 PD 对象生成新的手动注释列，不覆盖 2nd_idents
pd_obj$`2nd_manual_anno` <- unname(manual_map_pd[ as.character(pd_obj$`2nd_idents`) ])


############################################
# (D) 保存更新后的对象（包含新生成的 2nd_manual_anno 列，同时保留 2nd_idents）
############################################
# saveRDS(ctrl_obj, "Integrated_all_control_final_anno_v2_manual_2nd_auto_manAnno_withDoublets.rds")
# saveRDS(pd_obj,   "Integrated_all_pd_final_anno_v2_manual_2nd_auto_manAnno_withDoublets.rds")
# cat("\n=== 二轮手动注释已完成，并保存到 '2nd_manual_anno' 列！===\n")

# 用 View() 查看完整表格
# View(ctrl_obj@meta.data)
# View(pd_obj@meta.data)

# ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2_manual_2nd_auto_manAnno_withDoublets.rds")
# pd_obj <- readRDS("Integrated_all_pd_final_anno_v2_manual_2nd_auto_manAnno_withDoublets.rds")

############################################
# (E) 统计各细胞类型数量
############################################
# 载入必要包（如果还没载入）
library(dplyr)

# 统计每组中各细胞类型的细胞数（基于手动注释列 2nd_manual_anno）
control_counts <- table(ctrl_obj$`2nd_manual_anno`)
pd_counts <- table(pd_obj$`2nd_manual_anno`)

cat("【Control 组】各细胞类型数量：\n")
print(control_counts)
cat("\n【PD 组】各细胞类型数量：\n")
print(pd_counts)

# 提取两组中出现的细胞类型名称
control_celltypes <- names(control_counts)
pd_celltypes <- names(pd_counts)

# 找出仅在 Control 组中出现的细胞类型
unique_to_control <- setdiff(control_celltypes, pd_celltypes)
# 找出仅在 PD 组中出现的细胞类型
unique_to_pd <- setdiff(pd_celltypes, control_celltypes)

cat("\n仅在 Control 组出现的细胞类型：\n")
if (length(unique_to_control) > 0) {
  cat(paste(unique_to_control, collapse = ", "), "\n")
} else {
  cat("无\n")
}

cat("\n仅在 PD 组出现的细胞类型：\n")
if (length(unique_to_pd) > 0) {
  cat(paste(unique_to_pd, collapse = ", "), "\n")
} else {
  cat("无\n")
}

# 将两组细胞类型数量合并为一个对比表
control_df <- as.data.frame(control_counts, stringsAsFactors = FALSE)
pd_df <- as.data.frame(pd_counts, stringsAsFactors = FALSE)
colnames(control_df) <- c("CellType", "Control_Count")
colnames(pd_df) <- c("CellType", "PD_Count")

comparison_df <- full_join(control_df, pd_df, by = "CellType") %>%
  mutate(Control_Count = ifelse(is.na(Control_Count), 0, Control_Count),
         PD_Count = ifelse(is.na(PD_Count), 0, PD_Count)) %>%
  arrange(CellType)

cat("\n【Control vs PD】细胞类型对比表：\n")
print(comparison_df)

############################################
# (F) 过滤掉 2nd_manual_anno 为 "Doublets" 的细胞，并保存对象
############################################
# 注意：这一步不会修改原有的注释列，直接在原对象基础上过滤，然后覆盖保存，文件名保持原样
ctrl_obj <- subset(ctrl_obj, subset = `2nd_manual_anno` != "Doublets")
pd_obj <- subset(pd_obj, subset = `2nd_manual_anno` != "Doublets")
cat("\n剔除 Doublets 后：\n[Control] 细胞数:", ncol(ctrl_obj), "\n[PD] 细胞数:", ncol(pd_obj), "\n")

# 重新保存，文件名与之前相同，后续代码照常使用
saveRDS(ctrl_obj, "Integrated_all_control_final_anno_v2_manual_2nd_auto_manAnno.rds")
saveRDS(pd_obj,   "Integrated_all_pd_final_anno_v2_manual_2nd_auto_manAnno.rds")


cat("\n=== 已保存剔除 Doublets 后的对象，文件名与原来一致！===\n")