###############################################################################
# (Control): gse164241_control_singlets, gse152042_control_singlets, byrd20_gingiva_singlets
# (PD): gse207502_singlets, gse164241_periodontitis_singlets, gse152042_periodontitis_singlets
# 二次QC (nFeature 200~5000; percent.mt<10; percent.ribo<40) + DoubletFinder + 去除G2M(可选) +
# Harmony(前20PC) + SingleR注释 (可选)
# 并在二次QC阶段用 “小提琴+散点” 对比过滤前后所有细胞分布.
###############################################################################

rm(list=ls())
gc()

library(Seurat)
library(dplyr)
library(DoubletFinder)
library(future)
library(future.apply)
library(ggplot2)
library(patchwork)
library(harmony)
library(SingleR)
library(celldex)
library(reshape2)  # 用于 PlotQCViolinScatter_BeforeAfter

#==========================
# 0) 工作目录
#==========================
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")  # 修改为实际路径
cat("当前工作目录：", getwd(), "\n")

#########################
# (A) 自定义可视化函数: 小提琴+散点 (过滤前 vs. 后)
#########################
PlotQCViolinScatter_BeforeAfter <- function(
    obj_before,
    obj_after,
    metrics = c("nFeature_RNA","percent.mt","percent.ribo"),
    main_label = "2ndQC"
){
  md_bf <- obj_before@meta.data[, metrics, drop=FALSE]
  md_af <- obj_after@meta.data[, metrics, drop=FALSE]
  md_bf$FilterStep <- "Before"
  md_af$FilterStep <- "After"
  md_merged <- rbind(md_bf, md_af)
  
  md_long <- reshape2::melt(md_merged, id.vars="FilterStep", 
                            variable.name="Metric", 
                            value.name="Value")
  
  p <- ggplot(md_long, aes(x=FilterStep, y=Value)) +
    geom_violin(aes(fill=FilterStep), alpha=0.3, scale="width", color="black") +
    geom_jitter(width=0.2, size=0.3, alpha=0.4) +
    facet_wrap(~ Metric, scales="free_y", ncol=2) +
    theme_bw(base_size=15) +
    theme(legend.position="none") +
    labs(title=main_label, x=NULL, y=NULL)
  return(p)
}

#########################
# 1) 加载第一轮QC & 去双胞后对象
#########################
cat("\n=== STEP1: 加载 (Control / PD) 对象 ===\n")

# Control：3个 RDS
gse164241_ctrl <- readRDS("gse164241_control_singlets.rds")
gse152042_ctrl <- readRDS("gse152042_control_singlets.rds")
byrd20_ctrl    <- readRDS("byrd20_gingiva_singlets.rds")

# PD：3个 RDS
gse207502_pd   <- readRDS("gse207502_singlets.rds")
gse164241_pd   <- readRDS("gse164241_periodontitis_singlets.rds")
gse152042_pd   <- readRDS("gse152042_periodontitis_singlets.rds")

#########################
# 2) 合并 Control
#########################
cat("\n=== STEP2: 合并 Control ===\n")
gse164241_ctrl$orig.ident <- "gse164241"
gse152042_ctrl$orig.ident <- "gse152042"
byrd20_ctrl$orig.ident    <- "byrd20"

# 使用 merge.data = TRUE 以构建统一的 count 矩阵
all_control <- merge(
  x = gse164241_ctrl,
  y = list(gse152042_ctrl, byrd20_ctrl),
  project="Integrated_Control",
  merge.data = TRUE
)
cat("合并后 Control 细胞数:", ncol(all_control), "\n")
saveRDS(all_control, "Integrated_all_control_merged.rds")

#########################
# 3) 合并 PD
#########################
cat("\n=== STEP3: 合并 PD ===\n")
gse207502_pd$orig.ident <- "gse207502"
gse164241_pd$orig.ident <- "gse164241"
gse152042_pd$orig.ident <- "gse152042"

all_pd <- merge(
  x = gse207502_pd,
  y = list(gse164241_pd, gse152042_pd),
  project="Integrated_PD",
  merge.data = TRUE
)
cat("合并后 PD 细胞数:", ncol(all_pd), "\n")
saveRDS(all_pd, "Integrated_all_pd_merged.rds")

#########################
# 4) Control 二次QC
#########################
cat("\n=== STEP4: Control 二次QC (nFeature 200~5000, mt<10, ribo<40) ===\n")
all_control <- readRDS("Integrated_all_control_merged.rds")
DefaultAssay(all_control) <- "RNA"

n0_ctrl <- ncol(all_control)
all_control[["percent.mt"]]   <- PercentageFeatureSet(all_control, pattern="^MT-")
all_control[["percent.ribo"]] <- PercentageFeatureSet(all_control, pattern="^RPL|^RPS")
ctrl_before <- all_control

all_control <- subset(
  all_control,
  subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
    percent.mt < 10 & percent.ribo < 40
)
n1_ctrl <- ncol(all_control)
cat("Control 2ndQC后剩余:", n1_ctrl, "\n")
ctrl_after <- all_control

p_ctrlQC <- PlotQCViolinScatter_BeforeAfter(
  obj_before = ctrl_before,
  obj_after  = ctrl_after,
  metrics    = c("nFeature_RNA", "percent.mt", "percent.ribo"),
  main_label = "Control 2ndQC"
)
png("Control_2ndQC_violin_scatter.png", width=1400, height=1200)
print(p_ctrlQC)
dev.off()

###############################################################################
# 5a) 对 Control 做 JoinLayers (统一 RNA 层)
###############################################################################
cat("\n=== STEP5a: JoinLayers - Control ===\n")
if (file.exists("Integrated_all_control_joined.rds")) {
  cat("检测到已存在 [Integrated_all_control_joined.rds]，直接加载...\n")
  all_control <- readRDS("Integrated_all_control_joined.rds")
} else {
  cat("对 [Control] 进行 JoinLayers...\n")
  print(all_control[["RNA"]]@layers)
  all_control <- JoinLayers(
    object = all_control,
    layers = c("counts", "data")
  )
  print(all_control[["RNA"]]@layers)
  saveRDS(all_control, "Integrated_all_control_joined.rds")
  cat("已保存为 [Integrated_all_control_joined.rds]\n")
}

###############################################################################
# 5b) 对 PD 做 JoinLayers (统一 RNA 层)
###############################################################################
cat("\n=== STEP5b: JoinLayers - PD ===\n")
if (file.exists("Integrated_all_pd_joined.rds")) {
  cat("检测到已存在 [Integrated_all_pd_joined.rds]，直接加载...\n")
  all_pd <- readRDS("Integrated_all_pd_joined.rds")
} else {
  cat("对 [PD] 进行 JoinLayers...\n")
  print(all_pd[["RNA"]]@layers)
  all_pd <- JoinLayers(
    object = all_pd,
    layers = c("counts", "data")
  )
  print(all_pd[["RNA"]]@layers)
  saveRDS(all_pd, "Integrated_all_pd_joined.rds")
  cat("已保存为 [Integrated_all_pd_joined.rds]\n")
}

###############################################################################
# 6) DoubletFinder (Control) - 分批检测（byrd20 风格，不调用额外 JoinLayers()）
###############################################################################
cat("\n=== STEP6: DoubletFinder - Control (分批5000) ===\n")

# 定义分批检测函数——直接累积分类向量，不构造中间 data.frame
doublet_in_batches <- function(
    seurat_obj,
    group_label  = "Control",
    batch_size   = 5000,
    pc_dims      = 1:15,
    doublet_rate = 0.075,
    pN_val       = 0.25,
    set_seed     = 123,
    do_homotypic = TRUE
) {
  cat("\n=== [", group_label, "] DoubletFinder 分批检测 ===\n")
  cat("细胞总数:", ncol(seurat_obj), "\n")
  DefaultAssay(seurat_obj) <- "RNA"
  
  all_cells <- colnames(seurat_obj)
  batches <- split(all_cells, ceiling(seq_along(all_cells) / batch_size))
  classification_list <- list()
  
  for (i in seq_along(batches)) {
    cat("\n--- [", group_label, "] batch", i, "/", length(batches), "---\n")
    subset_cells <- batches[[i]]
    sub_obj <- subset(seurat_obj, cells = subset_cells)
    DefaultAssay(sub_obj) <- "RNA"
    cat("  批次细胞数:", ncol(sub_obj), "\n")
    
    if (do_homotypic && !"seurat_clusters" %in% colnames(sub_obj@meta.data)) {
      sub_obj <- FindNeighbors(sub_obj, dims = pc_dims, verbose = FALSE)
      sub_obj <- FindClusters(sub_obj, resolution = 0.5, verbose = FALSE)
    }
    
    sub_obj <- NormalizeData(sub_obj, assay = "RNA", verbose = FALSE)
    sub_obj <- FindVariableFeatures(sub_obj, assay = "RNA", selection.method = "vst", nfeatures = 2000, verbose = FALSE)
    sub_obj <- ScaleData(sub_obj, assay = "RNA", features = VariableFeatures(sub_obj), verbose = FALSE)
    sub_obj <- RunPCA(sub_obj, assay = "RNA", features = VariableFeatures(sub_obj), npcs = 20, verbose = FALSE)
    
    cat("  paramSweep...\n")
    set.seed(set_seed)
    sweep.res.list <- paramSweep(sub_obj, PCs = pc_dims, sct = FALSE)
    sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
    bcmvn <- find.pK(sweep.stats)
    optimal_pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
    cat("  [", group_label, "] 最优 pK =", optimal_pK, "\n")
    
    nExp_poi <- round(doublet_rate * ncol(sub_obj))
    cat("  [", group_label, "] 预计双胞数(未同源修正) =", nExp_poi, "\n")
    homotypic.prop <- modelHomotypic(sub_obj@meta.data$seurat_clusters)
    nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
    cat("  同源修正后预计双胞数 =", nExp_poi.adj, "\n")
    
    # 调用 doubletFinder时不再传入 verbose 参数
    sub_obj <- doubletFinder(
      sub_obj,
      PCs = pc_dims,
      pN = pN_val,
      pK = optimal_pK,
      nExp = nExp_poi.adj
    )
    
    df_col <- tail(grep("^DF.classifications_", colnames(sub_obj@meta.data), value = TRUE), 1)
    if (length(df_col) != 1) {
      stop("无法唯一确定 DF.classifications 列：找到 ", paste(df_col, collapse = ", "))
    }
    
    curr_class <- sub_obj@meta.data[[df_col]]
    names(curr_class) <- Cells(sub_obj)
    classification_list[[i]] <- curr_class
    cat("  本批次分类统计:\n")
    print(table(curr_class))
  }
  
  cat("\n=== [", group_label, "] 合并批次结果 ===\n")
  all_class <- unlist(classification_list)
  
  seurat_obj$DF.classifications <- NA
  seurat_obj$DF.classifications[names(all_class)] <- all_class
  cat("  最终分类统计:\n")
  print(table(seurat_obj$DF.classifications))
  
  return(seurat_obj)
}

# 导入上一步保存的文件
all_control <- readRDS("Integrated_all_control_joined.rds")

all_control <- doublet_in_batches(
  seurat_obj   = all_control,
  group_label  = "Control",
  batch_size   = 5000,
  pc_dims      = 1:15,
  doublet_rate = 0.075,
  pN_val       = 0.25,
  set_seed     = 123,
  do_homotypic = TRUE
)

all_control_singlets <- subset(all_control, subset = DF.classifications == "Singlet")
cat("二次去双胞后 Control 细胞数:", ncol(all_control_singlets), "\n")

s.genes  <- cc.genes.updated.2019$s.genes
g2m.genes <- cc.genes.updated.2019$g2m.genes
all_control_singlets <- CellCycleScoring(
  all_control_singlets,
  s.features = s.genes,
  g2m.features = g2m.genes
)

saveRDS(all_control_singlets, "Integrated_all_control_2ndQC_singlets.rds")
cat("已保存去双胞后的 Control 对象： Integrated_all_control_2ndQC_singlets.rds\n")

###############################################################################
# 7) DoubletFinder (PD) - 分批执行（byrd20 风格）
###############################################################################
cat("\n=== STEP7: DoubletFinder - PD (分批5000) ===\n")

# 【新增加】加载 PD 的 JoinLayers 节点（确保 PD 对象与 Control 一致）
all_pd <- readRDS("Integrated_all_pd_joined.rds")

pd_batches <- split(colnames(all_pd), ceiling(seq_along(colnames(all_pd)) / 5000))
df_results_pd <- list()

for (i in seq_along(pd_batches)) {
  cat("\n--- 处理 PD 批次", i, "/", length(pd_batches), "（", length(pd_batches[[i]]), "个细胞）---\n")
  subset_pd <- subset(all_pd, cells = pd_batches[[i]])
  DefaultAssay(subset_pd) <- "RNA"
  
  if (!"seurat_clusters" %in% colnames(subset_pd@meta.data)) {
    subset_pd <- FindNeighbors(subset_pd, dims = 1:15, verbose = FALSE)
    subset_pd <- FindClusters(subset_pd, resolution = 0.5, verbose = FALSE)
  }
  
  subset_pd <- NormalizeData(subset_pd, assay = "RNA", verbose = FALSE)
  subset_pd <- FindVariableFeatures(subset_pd, assay = "RNA", selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  subset_pd <- ScaleData(subset_pd, assay = "RNA", features = VariableFeatures(subset_pd), verbose = FALSE)
  subset_pd <- RunPCA(subset_pd, assay = "RNA", features = VariableFeatures(subset_pd), npcs = 20, verbose = FALSE)
  
  cat("  paramSweep...\n")
  set.seed(123)
  sweep.res <- paramSweep(subset_pd, PCs = 1:15, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  optimal_pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  
  nExp_poi <- round(0.075 * ncol(subset_pd))
  homotypic.prop <- modelHomotypic(subset_pd@meta.data$seurat_clusters)
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
  
  subset_pd <- doubletFinder(
    subset_pd,
    PCs = 1:15,
    pN = 0.25,
    pK = optimal_pK,
    nExp = nExp_poi.adj
  )
  
  df_col_pd <- tail(grep("^DF.classifications_", colnames(subset_pd@meta.data), value = TRUE), 1)
  if (length(df_col_pd) != 1) {
    stop("无法唯一确定 DF.classifications 列：找到 ", paste(df_col_pd, collapse = ", "))
  }
  
  curr_class_pd <- subset_pd@meta.data[[df_col_pd]]
  names(curr_class_pd) <- Cells(subset_pd)
  df_results_pd[[i]] <- curr_class_pd
  cat("  本批次 PD 分类统计:\n")
  print(table(curr_class_pd))
}

# 修改合并方式：先创建 doublet_pd，再匹配赋值到 all_pd@meta.data
doublet_pd <- unlist(df_results_pd)
all_pd$DF.classifications <- NA
all_pd$DF.classifications[names(doublet_pd)] <- doublet_pd
cat("PD 最终分类统计:\n")
print(table(all_pd$DF.classifications))

all_pd_singlets <- subset(all_pd, subset = DF.classifications == "Singlet")
cat("二次去双胞后 PD 细胞数:", ncol(all_pd_singlets), "\n")

saveRDS(all_pd_singlets, "Integrated_all_pd_2ndQC_singlets.rds")

###############################################################################
# 8) Harmony 可视化与检验 (Control)
###############################################################################
cat("\n=== STEP8: Harmony 可视化 - Control ===\n")

# 假设你之前保存的经过Harmony+聚类后的Control对象保存在"Integrated_all_control_final.rds"
all_control_singlets <- readRDS("Integrated_all_control_final.rds")
DefaultAssay(all_control_singlets) <- "RNA"

#（可选）查看对象细胞数
cat("【Control】最终对象细胞数：", ncol(all_control_singlets), "\n")

# 生成 UMAP 图：按批次（orig.ident）着色，检查批次校正效果
umap_batch <- DimPlot(all_control_singlets, reduction = "umap", group.by = "orig.ident") +
  ggtitle("Control UMAP - 按 Batch 着色")

# 生成 UMAP 图：按聚类（细胞身份）着色，观察聚类效果
umap_cluster <- DimPlot(all_control_singlets, reduction = "umap", label = TRUE) +
  ggtitle("Control UMAP - 按聚类着色")

# 将两个UMAP图并排显示并保存
combined_umap <- umap_batch + umap_cluster
png("Integrated_Control_UMAP_Harmony.png", width = 1200, height = 600)
print(combined_umap)
dev.off()

# 另外，提取Harmony低维坐标，绘制散点图（以前两维为例）
harmony_embeddings <- Embeddings(all_control_singlets, reduction = "harmony")
harmony_df <- data.frame(Harmony1 = harmony_embeddings[, 1],
                         Harmony2 = harmony_embeddings[, 2],
                         Batch = all_control_singlets$orig.ident,
                         Cluster = Idents(all_control_singlets))

# 绘制基于Harmony坐标的散点图——按批次着色
p_harmony_batch <- ggplot(harmony_df, aes(x = Harmony1, y = Harmony2, color = Batch)) +
  geom_point(alpha = 0.5, size = 0.5) +
  ggtitle("Harmony Embedding - Batch") +
  theme_minimal()
png("Harmony_Embedding_Batch.png", width = 800, height = 600)
print(p_harmony_batch)
dev.off()

# 绘制基于Harmony坐标的散点图——按聚类着色
p_harmony_cluster <- ggplot(harmony_df, aes(x = Harmony1, y = Harmony2, color = Cluster)) +
  geom_point(alpha = 0.5, size = 0.5) +
  ggtitle("Harmony Embedding - Clusters") +
  theme_minimal()
png("Harmony_Embedding_Clusters.png", width = 800, height = 600)
print(p_harmony_cluster)
dev.off()

#（可选）统计各阶段细胞数量，便于比较
cat("\n【统计信息】\n")
# 假设你保存了之前的节点文件，下面示例统计控制组各阶段细胞数
all_control_merged <- readRDS("Integrated_all_control_merged.rds")
cat("合并后 Control 细胞数：", ncol(all_control_merged), "\n")

# 如果你有单独保存QC后的对象，请加载（否则使用subset方法重新筛选）
# 此处示例中直接使用之前合并后的对象进行筛选
all_control_qc <- subset(all_control_merged,
                         subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
                           percent.mt < 10 & percent.ribo < 40)
cat("QC 后 Control 细胞数：", ncol(all_control_qc), "\n")

# 从JoinLayers后的对象（统一RNA层）读取
all_control_joined <- readRDS("Integrated_all_control_joined.rds")
cat("JoinLayers 后 Control 细胞数：", ncol(all_control_joined), "\n")

# Harmony后（经过双胞检测及下游处理）的细胞数在all_control_singlets中
cat("Harmony后（去双胞） Control 细胞数：", ncol(all_control_singlets), "\n")

cat("\n=== STEP8: Harmony 可视化完成 ===\n")

###############################################################################
# STEP9: Harmony 可视化与检验 —— PD组
###############################################################################
cat("\n=== STEP9: Harmony 可视化 - PD ===\n")

# 载入经过二次QC和去除双胞后的PD对象（已保存为 singlets）
all_pd_singlets <- readRDS("Integrated_all_pd_2ndQC_singlets.rds")
DefaultAssay(all_pd_singlets) <- "RNA"

# 标准化、挑选高变基因、缩放、PCA（若你之前的PD后续步骤未包含这些，可重复执行；如果已经处理过可以跳过）
all_pd_singlets <- NormalizeData(all_pd_singlets, assay = "RNA", verbose = FALSE)
all_pd_singlets <- FindVariableFeatures(all_pd_singlets, assay = "RNA", selection.method = "vst", nfeatures = 2000, verbose = FALSE)
all_pd_singlets <- ScaleData(all_pd_singlets, assay = "RNA", features = VariableFeatures(all_pd_singlets), verbose = FALSE)
all_pd_singlets <- RunPCA(all_pd_singlets, assay = "RNA", features = VariableFeatures(all_pd_singlets), npcs = 20, verbose = FALSE)

# 运行Harmony：这里按照 "orig.ident" 进行批次校正，保留前20个PC
all_pd_singlets <- RunHarmony(
  object = all_pd_singlets,
  group.by.vars = "orig.ident",
  dims.use = 1:20
)

# 生成UMAP图：利用Harmony的低维坐标显示
all_pd_singlets <- FindNeighbors(all_pd_singlets, reduction = "harmony", dims = 1:20)
all_pd_singlets <- FindClusters(all_pd_singlets, resolution = 0.5)

# 运行UMAP和TSNE（可选TSNE）
all_pd_singlets <- RunUMAP(all_pd_singlets, reduction = "harmony", dims = 1:20)
all_pd_singlets <- RunTSNE(all_pd_singlets, reduction = "harmony", dims = 1:20)

# 保存最终PD结果（如果尚未保存）
saveRDS(all_pd_singlets, "Integrated_all_pd_final.rds")

# 生成并保存UMAP图——按批次（orig.ident）着色
umap_pd_batch <- DimPlot(all_pd_singlets, reduction = "umap", group.by = "orig.ident") +
  ggtitle("PD UMAP - 按 Batch 着色")
# 生成UMAP图——按聚类着色
umap_pd_cluster <- DimPlot(all_pd_singlets, reduction = "umap", label = TRUE) +
  ggtitle("PD UMAP - 按聚类着色")
combined_umap_pd <- umap_pd_batch + umap_pd_cluster
png("Integrated_PD_UMAP_Harmony.png", width = 1200, height = 600)
print(combined_umap_pd)
dev.off()

# 另外，提取Harmony低维坐标，绘制散点图（以前两维为例）
harmony_pd_embeddings <- Embeddings(all_pd_singlets, reduction = "harmony")
harmony_pd_df <- data.frame(Harmony1 = harmony_pd_embeddings[, 1],
                            Harmony2 = harmony_pd_embeddings[, 2],
                            Batch = all_pd_singlets$orig.ident,
                            Cluster = Idents(all_pd_singlets))

# 绘制基于Harmony坐标的散点图——按批次着色
p_harmony_pd_batch <- ggplot(harmony_pd_df, aes(x = Harmony1, y = Harmony2, color = Batch)) +
  geom_point(alpha = 0.5, size = 0.5) +
  ggtitle("PD Harmony Embedding - Batch") +
  theme_minimal()
png("Harmony_PD_Embedding_Batch.png", width = 800, height = 600)
print(p_harmony_pd_batch)
dev.off()

# 绘制基于Harmony坐标的散点图——按聚类着色
p_harmony_pd_cluster <- ggplot(harmony_pd_df, aes(x = Harmony1, y = Harmony2, color = Cluster)) +
  geom_point(alpha = 0.5, size = 0.5) +
  ggtitle("PD Harmony Embedding - Clusters") +
  theme_minimal()
png("Harmony_PD_Embedding_Clusters.png", width = 800, height = 600)
print(p_harmony_pd_cluster)
dev.off()

cat("\n【统计信息 - PD组】\n")


# 1. 合并后PD对象（未QC前）的细胞数（从Integrated_all_pd_merged.rds中获取）
all_pd_merged <- readRDS("Integrated_all_pd_merged.rds")
cat("合并后 PD 细胞数：", ncol(all_pd_merged), "\n")

# 2. QC 后 PD 细胞数：直接利用元数据统计，不调用 subset() 创建新对象
pd_meta <- all_pd_merged@meta.data
# 注意：确保元数据中已包含 nFeature_RNA、percent.mt 和 percent.ribo 信息
qc_pd_count <- sum(pd_meta$nFeature_RNA > 200 &
                     pd_meta$nFeature_RNA < 5000 &
                     pd_meta$percent.mt < 10 &
                     pd_meta$percent.ribo < 40)
cat("QC 后 PD 细胞数（仅统计）：", qc_pd_count, "\n")

# 3. 如果你保存了 PD 的 JoinLayers 后的节点（例如 Integrated_all_pd_joined.rds），则读取统计
if (file.exists("Integrated_all_pd_joined.rds")) {
  all_pd_joined <- readRDS("Integrated_all_pd_joined.rds")
  pd_joined_count <- length(Cells(all_pd_joined))
  cat("JoinLayers 后 PD 细胞数：", pd_joined_count, "\n")
} else {
  cat("未找到 PD 的 JoinLayers 节点。\n")
}

# 4. 双胞检测及去除后 PD 对象（已保存为 Integrated_all_pd_2ndQC_singlets.rds）
all_pd_singlets <- readRDS("Integrated_all_pd_2ndQC_singlets.rds")
pd_singlets_count <- length(Cells(all_pd_singlets))
cat("双胞检测及去除后 PD 细胞数：", pd_singlets_count, "\n")

cat("\n=== STEP9: Harmony 可视化 - PD 完成 ===\n")

###############################################################################
# STEP10: Marker 计算及 Atlas 注释（Control & PD）
###############################################################################

rm(list = ls())
gc()

cat("\n=== STEP10: Marker 保存及 Atlas 注释 ===\n")

library(Seurat)
library(SingleR)
library(celldex)
library(dplyr)
library(ggplot2)
library(reshape2)

### ---------------------------
### (A) 对 Control 组进行处理
### ---------------------------
cat("\n--- Processing Control Group ---\n")

# 1) 读取最终整合的 Control 对象
ctrl_obj <- readRDS("Integrated_all_control_final.rds")
DefaultAssay(ctrl_obj) <- "RNA"
cat("【Control】细胞数：", ncol(ctrl_obj), "\n")

# 2) 将当前聚类（数字簇）存储到 meta.data 的 "orig_cluster" 列
ctrl_obj$orig_cluster <- Idents(ctrl_obj)

# 3) 计算每个数字簇的正向差异表达基因，并保存 CSV
markers_ctrl <- FindAllMarkers(
  object = ctrl_obj, 
  only.pos = TRUE, 
  min.pct = 0.25, 
  logfc.threshold = 0.25
)
write.csv(markers_ctrl, "Control_Marker_Genes.csv", row.names = FALSE)
cat("Control 组 Marker 基因结果已保存为 'Control_Marker_Genes.csv'\n")

# 4) 提取 normalized 表达矩阵
expr_mat_ctrl <- as.matrix(GetAssayData(ctrl_obj, assay = "RNA", slot = "data"))


rm(list = ls())
gc()

# 5) 载入参考数据 (HumanPrimaryCellAtlasData)
ref_ctrl <- HumanPrimaryCellAtlasData()

# 6) 按“簇”运行 SingleR（Atlas 注释）
singler_ctrl <- SingleR(
  test = expr_mat_ctrl,
  ref = ref_ctrl,
  clusters = ctrl_obj$orig_cluster,
  labels = ref_ctrl$label.main
)

# 7) 将结尾为 "cells" 的标签改为 "cell"
singler_ctrl$labels <- gsub("cells$", "cell", singler_ctrl$labels)

# 8) 将按簇注释映射到每个细胞
cluster_anno_ctrl <- singler_ctrl$labels
names(cluster_anno_ctrl) <- levels(ctrl_obj$orig_cluster)
anno_vector_ctrl <- cluster_anno_ctrl[as.character(ctrl_obj$orig_cluster)]
names(anno_vector_ctrl) <- colnames(ctrl_obj)
ctrl_obj <- AddMetaData(ctrl_obj, anno_vector_ctrl, col.name = "atlas_anno")

# 9) 确保 Idents(ctrl_obj) 还是原始聚类
Idents(ctrl_obj) <- ctrl_obj$orig_cluster

# 10) 保存注释完的 Control 对象
saveRDS(ctrl_obj, "Integrated_all_control_final_anno.rds")
cat("包含 Atlas 注释的 Control 对象已保存为 'Integrated_all_control_final_anno.rds'\n")

### ---------------------------
### (B) 对 PD 组进行处理
### ---------------------------
cat("\n--- Processing PD Group ---\n")

pd_obj <- readRDS("Integrated_all_pd_final.rds")
DefaultAssay(pd_obj) <- "RNA"
cat("【PD】细胞数：", ncol(pd_obj), "\n")
pd_obj$orig_cluster <- Idents(pd_obj)

# 3) 计算每个数字簇的正向 Marker，并保存 CSV
markers_pd <- FindAllMarkers(
  object = pd_obj, 
  only.pos = TRUE, 
  min.pct = 0.25, 
  logfc.threshold = 0.25
)
write.csv(markers_pd, "PD_Marker_Genes.csv", row.names = FALSE)
cat("PD 组 Marker 基因结果已保存为 'PD_Marker_Genes.csv'\n")

# 保存 PD 对象检查点，防止内存不足
saveRDS(pd_obj, "PD_checkpoint_before_SingleR.rds")
rm(pd_obj)
gc()

# 4) 重新载入 PD 对象，继续后续步骤
pd_obj <- readRDS("PD_checkpoint_before_SingleR.rds")
DefaultAssay(pd_obj) <- "RNA"
pd_obj$orig_cluster <- Idents(pd_obj)

# 5) 提取 normalized 表达矩阵（先不转换为 dense）
sparse_mat_pd <- GetAssayData(pd_obj, assay = "RNA", slot = "data")

# 载入参考数据 (HumanPrimaryCellAtlasData)
ref_pd <- HumanPrimaryCellAtlasData()

# 获取稀疏矩阵与参考数据之间的共同基因
common_genes <- intersect(rownames(sparse_mat_pd), rownames(ref_pd))

# 只保留这些共同基因，减少矩阵尺寸
sparse_mat_pd <- sparse_mat_pd[common_genes, ]

# 再将子集转换为 dense 矩阵
expr_mat_pd <- as.matrix(sparse_mat_pd)


# 6) 载入参考数据 (HumanPrimaryCellAtlasData)
ref_pd <- HumanPrimaryCellAtlasData()

# 7) 按簇运行 SingleR（Atlas 注释）
singler_pd <- SingleR(
  test = expr_mat_pd,
  ref = ref_pd,
  clusters = pd_obj$orig_cluster,
  labels = ref_pd$label.main
)
singler_pd$labels <- gsub("cells$", "cell", singler_pd$labels)

# 8) 将注释映射到每个细胞
cluster_anno_pd <- singler_pd$labels
names(cluster_anno_pd) <- levels(pd_obj$orig_cluster)
anno_vector_pd <- cluster_anno_pd[as.character(pd_obj$orig_cluster)]
names(anno_vector_pd) <- colnames(pd_obj)
pd_obj <- AddMetaData(pd_obj, anno_vector_pd, col.name = "atlas_anno")

# 保持原始聚类 Idents
Idents(pd_obj) <- pd_obj$orig_cluster

# 9) 保存注释完的 PD 对象
saveRDS(pd_obj, "Integrated_all_pd_final_anno.rds")
cat("包含 Atlas 注释的 PD 对象已保存为 'Integrated_all_pd_final_anno.rds'\n")

# STEP10 完成后清理内存（已将对象保存到硬盘，后续可重新加载）
rm(list = ls())
gc()

###############################################################################
# STEP11: Marker 基因表达及 UMAP 可视化（Control & PD）
###############################################################################

cat("\n=== STEP11: Marker 基因表达和可视化 ===\n")
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

### ---------------------------
### (A) Control 组可视化
### ---------------------------
cat("\n--- Visualizing Control Group ---\n")
ctrl_obj <- readRDS("Integrated_all_control_final_anno.rds")
DefaultAssay(ctrl_obj) <- "RNA"
Idents(ctrl_obj) <- ctrl_obj$orig_cluster

# 重新计算 Marker（或用之前保存的 CSV）
markers_ctrl <- FindAllMarkers(
  ctrl_obj, only.pos = TRUE, 
  min.pct = 0.25, 
  logfc.threshold = 0.25
)
top5_ctrl <- markers_ctrl %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)

cat("Control 组每个数字簇的 Top5 Marker 基因：\n")
print(top5_ctrl)

# DotPlot
dotplot_ctrl <- DotPlot(ctrl_obj, features = unique(top5_ctrl$gene)) +
  RotatedAxis() +
  ggtitle("Control UMAP - Marker DotPlot (orig_cluster)")
print(dotplot_ctrl)

# FeaturePlot（关键 Marker）
feature_genes_ctrl <- c("PECAM1", "VWF", "CD3D", "CD79A", "COL1A1", "DCN")
featureplot_ctrl <- FeaturePlot(ctrl_obj, features = feature_genes_ctrl, min.cutoff = "q9") +
  ggtitle("Control UMAP - 关键 Marker FeaturePlot")
print(featureplot_ctrl)

# UMAP 对比：orig_cluster vs. atlas_anno
umap_ctrl_orig <- DimPlot(ctrl_obj, reduction = "umap", group.by = "orig_cluster", label = TRUE) +
  ggtitle("Control UMAP - 原始聚类")
umap_ctrl_atlas <- DimPlot(ctrl_obj, reduction = "umap", group.by = "atlas_anno", label = TRUE) +
  ggtitle("Control UMAP - Atlas 注释")
combined_ctrl <- umap_ctrl_orig + umap_ctrl_atlas
cat("\nControl 组原始聚类 vs. Atlas 注释对比 UMAP：\n")
print(combined_ctrl)

### ---------------------------
### (B) PD 组可视化
### ---------------------------
cat("\n--- Visualizing PD Group ---\n")
pd_obj <- readRDS("Integrated_all_pd_final_anno.rds")
DefaultAssay(pd_obj) <- "RNA"
Idents(pd_obj) <- pd_obj$orig_cluster

markers_pd <- FindAllMarkers(
  pd_obj, only.pos = TRUE, 
  min.pct = 0.25, 
  logfc.threshold = 0.25
)
top5_pd <- markers_pd %>%
  group_by(cluster) %>%
  top_n(n = 5, wt = avg_log2FC)
cat("PD 组每个数字簇的 Top5 Marker 基因：\n")
print(top5_pd)

dotplot_pd <- DotPlot(pd_obj, features = unique(top5_pd$gene)) +
  RotatedAxis() +
  ggtitle("PD UMAP - Marker DotPlot (orig_cluster)")
print(dotplot_pd)

feature_genes_pd <- c("PECAM1", "VWF", "CD3D", "CD79A", "ACTA2", "MYH11")
featureplot_pd <- FeaturePlot(pd_obj, features = feature_genes_pd, min.cutoff = "q9") +
  ggtitle("PD UMAP - 关键 Marker FeaturePlot")
print(featureplot_pd)

umap_pd_orig <- DimPlot(pd_obj, reduction = "umap", group.by = "orig_cluster", label = TRUE) +
  ggtitle("PD UMAP - 原始聚类")
umap_pd_atlas <- DimPlot(pd_obj, reduction = "umap", group.by = "atlas_anno", label = TRUE) +
  ggtitle("PD UMAP - Atlas 注释")
combined_pd <- umap_pd_orig + umap_pd_atlas
cat("\nPD 组原始聚类 vs. Atlas 注释对比 UMAP：\n")
print(combined_pd)

# STEP11 完成后清理内存
rm(list = ls())
gc()

###############################################################################
# STEP12: 查看聚类与 Atlas 注释映射（手动注释准备）
###############################################################################

cat("\n=== STEP12: 查看聚类与 Atlas 注释映射 ===\n")
library(Seurat)
library(dplyr)

# Control 组映射关系
cat("\n--- Control 组聚类与 Atlas 注释映射 ---\n")
ctrl_obj <- readRDS("Integrated_all_control_final_anno.rds")
cat("【Control】组 cluster 与 atlas 注释映射（计数）：\n")
print(table(ctrl_obj$orig_cluster, ctrl_obj$atlas_anno))
ctrl_mapping <- ctrl_obj@meta.data %>% 
  select(orig_cluster, atlas_anno) %>% 
  distinct() %>% 
  arrange(orig_cluster)
cat("【Control】组 cluster 与 atlas 注释映射（唯一值）：\n")
print(ctrl_mapping)

# PD 组映射关系
cat("\n--- PD 组聚类与 Atlas 注释映射 ---\n")
pd_obj <- readRDS("Integrated_all_pd_final_anno.rds")
cat("【PD】组 cluster 与 atlas 注释映射（计数）：\n")
print(table(pd_obj$orig_cluster, pd_obj$atlas_anno))
pd_mapping <- pd_obj@meta.data %>% 
  select(orig_cluster, atlas_anno) %>% 
  distinct() %>% 
  arrange(orig_cluster)
cat("【PD】组 cluster 与 atlas 注释映射（唯一值）：\n")
print(pd_mapping)

cat("\n=== STEP12 完成 ===\n")

# STEP12 完成后清理内存
rm(list = ls())
gc()

###############################################################################
# STEP13: Monocle3 与 多数据库 SingleR 自动注释
###############################################################################

cat("\n=== STEP13: Monocle3 与 多参考数据库自动注释 ===\n")
cat("先处理 Control 组，再处理 PD 组；中间加入保存检查点与内存清理。\n")

library(Seurat)
library(SeuratWrappers)  # 提供 as.cell_data_set() 支持
library(monocle3)
library(SingleR)
library(celldex)
library(dplyr)
library(ggplot2)
library(patchwork)

# -------------------------------
# 函数定义（每个函数只定义一次）
# -------------------------------

# 将 Seurat 对象转换为 Monocle3 CDS 并进行聚类
convert_to_monocle <- function(seurat_obj) {
  cds <- as.cell_data_set(seurat_obj)  # Seurat 转换为 Monocle3 CDS
  cds <- cluster_cells(cds)            # Monocle3 聚类
  return(cds)
}

# 使用 Monocle3 聚类结果进行 SingleR 注释
annotate_with_monocle <- function(cds_obj, seurat_obj, ref_data, label_col) {
  # 获取 Monocle3 聚类编号
  cluster_ids <- clusters(cds_obj)
  names(cluster_ids) <- colnames(seurat_obj)
  
  # 提取表达矩阵，只保留与参考数据共有的基因，减少内存占用
  test_mat <- GetAssayData(seurat_obj, assay = "RNA", slot = "data")
  common_genes <- intersect(rownames(test_mat), rownames(ref_data))
  test_mat <- test_mat[common_genes, ]
  
  # 调用 SingleR 进行注释（按 Monocle3 聚类）
  singler_res <- SingleR(
    test = as.matrix(test_mat),
    ref = ref_data,
    clusters = cluster_ids,
    labels = ref_data[[label_col]]
  )
  
  # singler_res$labels 为每个 Monocle3 聚类的注释
  cluster_anno <- singler_res$labels
  unique_clusters <- sort(unique(cluster_ids))
  names(cluster_anno) <- unique_clusters
  
  # 将聚类注释映射回每个细胞
  anno_vector <- cluster_anno[as.character(cluster_ids)]
  names(anno_vector) <- colnames(seurat_obj)
  
  return(anno_vector)
}

# 使用 Seurat 原有聚类进行 SingleR 注释
annotate_with_singler <- function(seurat_obj, ref_data, label_col) {
  test_mat <- GetAssayData(seurat_obj, assay = "RNA", slot = "data")
  common_genes <- intersect(rownames(test_mat), rownames(ref_data))
  test_mat <- test_mat[common_genes, ]
  
  singler_res <- SingleR(
    test = as.matrix(test_mat),
    ref = ref_data,
    clusters = seurat_obj$orig_cluster,
    labels = ref_data[[label_col]]
  )
  
  cluster_anno <- singler_res$labels
  names(cluster_anno) <- levels(seurat_obj$orig_cluster)
  anno_vector <- cluster_anno[as.character(seurat_obj$orig_cluster)]
  names(anno_vector) <- colnames(seurat_obj)
  
  return(anno_vector)
}

# -------------------------------
# (A) 对 Control 组额外注释
# -------------------------------
cat("\n--- (A) 对 Control 组进行额外注释 ---\n")
ctrl_obj <- readRDS("Integrated_all_control_final_anno.rds")
cat("【Control】细胞数：", ncol(ctrl_obj), "\n")

cat("\n--- 构建 Monocle3 CDS 并聚类 ---\n")
ctrl_cds <- convert_to_monocle(ctrl_obj)

cat("\n--- 加载参考数据库 ---\n")
ref_human       <- HumanPrimaryCellAtlasData()
ref_blueprint   <- BlueprintEncodeData()
ref_monaco      <- MonacoImmuneData()
ref_novershtern <- NovershternHematopoieticData()
# 注：不加载 DICE 数据库

cat("\n--- 注释: monacle_anno (HumanPrimaryCellAtlas) ---\n")
ctrl_obj$monacle_anno <- annotate_with_monocle(ctrl_cds, ctrl_obj, ref_human, "label.main")

cat("\n--- 注释: blueprint_anno ---\n")
ctrl_obj$blueprint_anno <- annotate_with_singler(ctrl_obj, ref_blueprint, "label.main")

cat("\n--- 注释: monaco_anno ---\n")
ctrl_obj$monaco_anno <- annotate_with_singler(ctrl_obj, ref_monaco, "label.main")

cat("\n--- 注释: novershtern_anno ---\n")
ctrl_obj$novershtern_anno <- annotate_with_singler(ctrl_obj, ref_novershtern, "label.main")

cat("\n--- 保存 Control 新对象 ---\n")
saveRDS(ctrl_obj, "Integrated_all_control_final_anno_v2.rds")
cat("Control 新对象已保存为 'Integrated_all_control_final_anno_v2.rds'\n")

# 保存检查点，便于后续 PD 分析前内存清理
saveRDS(ctrl_obj, "Control_checkpoint_after_annotation.rds")
rm(ctrl_obj)
gc()

# -------------------------------
# (B) 对 PD 组额外注释
# -------------------------------
cat("\n--- (B) 对 PD 组进行额外注释 ---\n")
pd_obj <- readRDS("Integrated_all_pd_final_anno.rds")
cat("【PD】细胞数：", ncol(pd_obj), "\n")

cat("\n--- 构建 Monocle3 CDS 并聚类 ---\n")
pd_cds <- as.cell_data_set(pd_obj)
pd_cds <- cluster_cells(pd_cds)

cat("\n--- 加载参考数据库 ---\n")
ref_human       <- HumanPrimaryCellAtlasData()
ref_blueprint   <- BlueprintEncodeData()
ref_monaco      <- MonacoImmuneData()
ref_novershtern <- NovershternHematopoieticData()

cat("\n--- 注释: monacle_anno (HumanPrimaryCellAtlas) ---\n")
pd_obj$monacle_anno <- annotate_with_monocle(pd_cds, pd_obj, ref_human, "label.main")

cat("\n--- 注释: blueprint_anno ---\n")
pd_obj$blueprint_anno <- annotate_with_singler(pd_obj, ref_blueprint, "label.main")

cat("\n--- 注释: monaco_anno ---\n")
pd_obj$monaco_anno <- annotate_with_singler(pd_obj, ref_monaco, "label.main")

cat("\n--- 注释: novershtern_anno ---\n")
pd_obj$novershtern_anno <- annotate_with_singler(pd_obj, ref_novershtern, "label.main")

cat("\n--- 保存 PD 新对象 ---\n")
saveRDS(pd_obj, "Integrated_all_pd_final_anno_v2.rds")
cat("PD 新对象已保存为 'Integrated_all_pd_final_anno_v2.rds'\n")

cat("\n=== STEP13 完成: Monocle3 与 多数据库注释已保存 ===\n")

rm(list = ls())
gc()


# 内存清理
rm(list = ls())
gc()

###############################################################################
# STEP14: 多参考数据库注释结果 UMAP 可视化对比
###############################################################################

cat("\n=== STEP14: 多参考数据库 UMAP 可视化对比 ===\n")
library(Seurat)
library(ggplot2)
library(patchwork)

# 重新加载带有多数据库注释的对象
ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2.rds")
pd_obj   <- readRDS("Integrated_all_pd_final_anno_v2.rds")

# 定义绘图函数：仅绘制 meta.data 中实际存在的注释列
plot_annotation_comparison <- function(seurat_obj, dataset_name) {
  anno_cols <- c("orig_cluster", "atlas_anno", 
                 "monacle_anno", "blueprint_anno", 
                 "monaco_anno", "novershtern_anno")
  
  present_cols <- anno_cols[anno_cols %in% colnames(seurat_obj@meta.data)]
  if (length(present_cols) == 0) {
    stop("没有找到任何可用于绘图的注释列！")
  }
  
  plot_list <- lapply(present_cols, function(col) {
    DimPlot(seurat_obj, reduction = "umap", group.by = col, label = TRUE) +
      ggtitle(paste(dataset_name, "-", col, "注释"))
  })
  
  combined_plot <- wrap_plots(plot_list)
  print(combined_plot)
}

cat("\n--- Control 组 UMAP 对比 ---\n")
plot_annotation_comparison(ctrl_obj, "Control")

cat("\n--- PD 组 UMAP 对比 ---\n")
plot_annotation_comparison(pd_obj, "PD")

cat("\n=== STEP14 完成: UMAP 对比绘制完成 ===\n")

###############################################################################
# 查看各组细胞中，每个 orig_cluster 对应的多数据库注释情况
###############################################################################

# 加载所需包
library(Seurat)
library(dplyr)

setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/human")  # 修改为实际路径

# 要汇总的注释字段
annotation_cols <- c("atlas_anno", "monacle_anno", "blueprint_anno", "monaco_anno", "novershtern_anno")

### ---------------------------
### (A) Control 组
### ---------------------------
cat("\n=== Control组：各 orig_cluster 对应的自动注释标签 ===\n")
ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2.rds")
ctrl_summary <- ctrl_obj@meta.data %>%
  group_by(orig_cluster) %>%
  summarise(across(all_of(annotation_cols),
                   ~ paste(unique(.), collapse = ", "),
                   .names = "{.col}")) %>%
  arrange(as.numeric(orig_cluster))
print(ctrl_summary, n = Inf)

### ---------------------------
### (B) PD 组
### ---------------------------
cat("\n=== PD组：各 orig_cluster 对应的自动注释标签 ===\n")
pd_obj <- readRDS("Integrated_all_pd_final_anno_v2.rds")
pd_summary <- pd_obj@meta.data %>%
  group_by(orig_cluster) %>%
  summarise(across(all_of(annotation_cols),
                   ~ paste(unique(.), collapse = ", "),
                   .names = "{.col}")) %>%
  arrange(as.numeric(orig_cluster))
print(pd_summary, n = Inf)


###############################
# STEP15: 手动注释：新增列 1st_manual_anno
###############################

library(Seurat)

## ---------------------------
## 对 Control 组
## ---------------------------

# 读取 Control 对象（请确保文件名与实际一致）
ctrl_obj <- readRDS("Integrated_all_control_final_anno_v2.rds")

# 定义 Control 组的 mapping（orig_cluster 为因子或字符时均适用）
# 注释名称规则：
# - "Endothelial cell"  → "Endothelial_cell"
# - "Tissue stem cell"  → "Tissue_stem_cell"
# - "Epithelial cell"   → "Epithelial_cell"
# - "T cell"            → "T_cell"
# - "B cell"            → "B_cell"
# - "monocyte"          → "Monocyte"（首字母大写，不加cell）
# - "unknown"           → "unknown"
control_mapping <- c(
  "0"  = "Endothelial_cell",
  "1"  = "Tissue_stem_cell",
  "2"  = "Epithelial_cell",
  "3"  = "T_cell",
  "4"  = "Tissue_stem_cell",  # 同 1
  "5"  = "T_cell",            # 同 3
  "6"  = "Monocyte",
  "7"  = "Endothelial_cell",  # 同 0
  "8"  = "Endothelial_cell",  # 同 0
  "9"  = "T_cell",            # 同 3
  "10" = "unknown",
  "11" = "B_cell",
  "12" = "Endothelial_cell",  # 同 0
  "13" = "B_cell",            # 同 11
  "14" = "Tissue_stem_cell",  # 同 1
  "15" = "unknown",           # 同 10
  "16" = "unknown",           # 同 10
  "17" = "Epithelial_cell",   # 同 2
  "18" = "Epithelial_cell",   # 同 2
  "19" = "Endothelial_cell",  # 同 0
  "20" = "Monocyte",
  "21" = "unknown"            # 同 10
)

# 根据 orig_cluster 添加新列 1st_manual_anno（这里使用 unname() 移除名称）
ctrl_obj$`1st_manual_anno` <- unname(control_mapping[as.character(ctrl_obj$orig_cluster)])

# 可选：查看各聚类对应的手动注释结果
print(table(ctrl_obj$orig_cluster, ctrl_obj$`1st_manual_anno`))

# 保存新的 Control 对象（建议另存新文件）
saveRDS(ctrl_obj, "Integrated_all_control_final_anno_v2_manual.rds")


## ---------------------------
## 对 PD 组
## ---------------------------

# 读取 PD 对象
pd_obj <- readRDS("Integrated_all_pd_final_anno_v2.rds")

# 定义 PD 组的 mapping
pd_mapping <- c(
  "0"  = "Tissue_stem_cell",
  "1"  = "Endothelial_cell",
  "2"  = "T_cell",
  "3"  = "T_cell",            # 同 2
  "4"  = "B_cell",
  "5"  = "B_cell",            # 同 4
  "6"  = "unknown",
  "7"  = "B_cell",
  "8"  = "Monocyte",
  "9"  = "Epithelial_cell",
  "10" = "Endothelial_cell",
  "11" = "unknown",
  "12" = "Endothelial_cell",   # 同 1
  "13" = "unknown",
  "14" = "unknown"             # 同 13
)

# 添加新的注释列 1st_manual_anno（使用 unname() 移除名称）
pd_obj$`1st_manual_anno` <- unname(pd_mapping[as.character(pd_obj$orig_cluster)])

# 可选：查看各聚类对应的手动注释结果
print(table(pd_obj$orig_cluster, pd_obj$`1st_manual_anno`))

# 保存新的 PD 对象
saveRDS(pd_obj, "Integrated_all_pd_final_anno_v2_manual.rds")
