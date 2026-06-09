###############################################################################
# Step 27: Integrated_B_GSEA_Analysis.R
#
# 功能:
#   1) 读取 B 细胞分化标志基因差异结果（例如 "Integrated_B_TopGenes_Strict.csv"）
#   2) 利用统一的 do_enrichment() 函数对差异结果进行：
#       - GO-BP/KEGG 富集分析
#       - 可选的 GSEA 分析
#
# 注意：
#   - 本代码假设输入文件中至少包含 "gene_short_name"、"log2_fc" 与 "p_value" 三列，
#     如列名不一致，可自动重命名（支持 "log2_fc_PD_CTL"、"log2_fc_PD_Ctl"、"p_val"）。
#   - 根据实际需求调整 p_cut 与 fc_cut 阈值。
#
# 作者: Chen Zong
# 日期: 2025.3.17
###############################################################################

# 清空环境并设置工作目录（请根据实际情况修改工作目录）
rm(list = ls())
gc()
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human")

##===========================##
##   A) 加载主要R包          ##
##===========================##
suppressPackageStartupMessages({
  library(clusterProfiler)  # enrichGO, enrichKEGG, gseGO, gseKEGG 等
  library(org.Hs.eg.db)     # 人类注释数据库
  library(dplyr)
  library(ggplot2)
  library(enrichplot)
  library(DOSE)             # gseaplot2 等函数
  library(stringr)          # 用于字符串处理
})

##---------------------------##
##   定义统一配色与字体      ##
##---------------------------##
my_theme <- theme_minimal(base_size = 12) +
  theme(
    text                = element_text(color = "black"),
    axis.text           = element_text(color = "black"),
    axis.title          = element_text(color = "black", size = 11),
    panel.background    = element_rect(fill = "transparent", color = NA),
    plot.background     = element_rect(fill = "transparent", color = NA),
    legend.background   = element_rect(fill = "transparent", color = NA),
    legend.box.background = element_rect(fill = "transparent", color = NA),
    plot.title          = element_text(size = 12, face = "bold"),
    axis.text.y         = element_text(size = 10),
    axis.text.x         = element_text(size = 10)
  )

##===========================##
##   B) 定义智能换行函数    ##
##===========================##
smart_wrap_by_words <- function(text, line_length = 7) {
  # line_length 设置为7，以避免过长的通路名称挤压图形
  words <- unlist(strsplit(text, "\\s+"))
  out_lines <- c()
  start_idx <- 1
  while (start_idx <= length(words)) {
    end_idx <- min(start_idx + line_length - 1, length(words))
    line_text <- paste(words[start_idx:end_idx], collapse = " ")
    out_lines <- c(out_lines, line_text)
    start_idx <- end_idx + 1
  }
  return(paste(out_lines, collapse = "\n"))
}

##===========================##
##   C) 定义核心函数         ##
##===========================##
do_enrichment <- function(
    diff_file,               # 输入CSV文件名
    prefix        = "Integrated_B_Trajectory",  
    p_cut         = 0.05,    # p值阈值
    fc_cut        = 0.2,     # |log2_fc| 阈值
    do_gsea       = TRUE     # 是否做 GSEA 分析
){
  cat("\n=== [INFO] 开始处理文件:", diff_file,
      "=> prefix:", prefix,
      " p_cut =", p_cut, ", fc_cut =", fc_cut, "===\n")
  
  # (C1) 读取CSV文件
  diff_all <- read.csv(diff_file, header = TRUE, stringsAsFactors = FALSE)
  cat("[Info]", prefix, " => dim(diff_all) =", dim(diff_all), "\n")
  cat("[Info]", prefix, " => colnames:", colnames(diff_all), "\n\n")
  
  # (C2) 检查并处理 log2_fc 列
  if(!("log2_fc" %in% colnames(diff_all))){
    if("log2_fc_PD_CTL" %in% colnames(diff_all)){
      diff_all$log2_fc <- diff_all$log2_fc_PD_CTL
      cat("[Fix] => rename 'log2_fc_PD_CTL' => 'log2_fc'\n")
    } else if("log2_fc_PD_Ctl" %in% colnames(diff_all)){
      diff_all$log2_fc <- diff_all$log2_fc_PD_Ctl
      cat("[Fix] => rename 'log2_fc_PD_Ctl' => 'log2_fc'\n")
    } else {
      stop("[Error]", prefix, " => 找不到 'log2_fc' 列，请检查输入文件!")
    }
  }
  
  # (C3) 检查并处理 p_value 列
  if(!("p_value" %in% colnames(diff_all))){
    if("p_val" %in% colnames(diff_all)){
      diff_all$p_value <- diff_all$p_val
      cat("[Fix] => rename 'p_val' => 'p_value'\n")
    } else {
      stop("[Error]", prefix, " => 找不到 'p_value' 列，请检查输入文件!")
    }
  }
  
  # (C4) 筛选差异基因：p < p_cut 且 |log2_fc| > fc_cut
  diff_sig <- subset(diff_all, (p_value < p_cut) & (abs(log2_fc) > fc_cut))
  cat("[Info]", prefix, " => 筛选后显著差异基因数量:", nrow(diff_sig), "\n")
  
  # 分别提取上调和下调基因
  gene_up   <- diff_sig$gene_short_name[ diff_sig$log2_fc > fc_cut ]
  gene_down <- diff_sig$gene_short_name[ diff_sig$log2_fc < -fc_cut ]
  cat("[Info]", prefix, " => 上调基因数量:", length(gene_up), 
      " 下调基因数量:", length(gene_down), "\n")
  
  ##=========================##
  ##   D) 准备背景基因       ##
  ##=========================##
  background_entrez <- keys(org.Hs.eg.db, keytype = "ENTREZID")
  cat("[Info]", prefix, " => 背景基因数量:", length(background_entrez), "\n")
  
  # 转换上调/下调基因为 Entrez ID
  up_mapped <- bitr(gene_up, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  down_mapped <- bitr(gene_down, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  gene_up_id   <- unique(up_mapped$ENTREZID)
  gene_down_id <- unique(down_mapped$ENTREZID)
  
  ##========================##
  ##   E1) GO 富集 (BP)    ##
  ##========================##
  ego_up <- enrichGO(
    gene          = gene_up_id,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cut,
    qvalueCutoff  = p_cut,
    universe      = background_entrez
  )
  ego_down <- enrichGO(
    gene          = gene_down_id,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff  = p_cut,
    qvalueCutoff  = p_cut,
    universe      = background_entrez
  )
  
  ## 将 GO 富集结果写入 CSV 文件
  if(!is.null(ego_up) && nrow(as.data.frame(ego_up)) > 0) {
    write.csv(as.data.frame(ego_up), paste0(prefix, "_GO_Results_up.csv"), row.names = FALSE)
  } else {
    message("No enriched GO terms (up genes).")
  }
  if(!is.null(ego_down) && nrow(as.data.frame(ego_down)) > 0) {
    write.csv(as.data.frame(ego_down), paste0(prefix, "_GO_Results_down.csv"), row.names = FALSE)
  } else {
    message("No enriched GO terms (down genes).")
  }
  
  ##========================##
  ##   E2) KEGG 富集       ##
  ##========================##
  ekegg_up <- enrichKEGG(
    gene         = gene_up_id,
    organism     = "hsa",
    pvalueCutoff = p_cut
  )
  ekegg_down <- enrichKEGG(
    gene         = gene_down_id,
    organism     = "hsa",
    pvalueCutoff = p_cut
  )
  
  # —— 立即把 KEGG 结果写成 CSV —— #
  if(!is.null(ekegg_up) && nrow(as.data.frame(ekegg_up)) > 0) {
    write.csv(as.data.frame(ekegg_up),
              paste0(prefix, "_KEGG_Up.csv"),
              row.names = FALSE)
  } else {
    message("No enriched KEGG terms (up genes).")
  }
  if(!is.null(ekegg_down) && nrow(as.data.frame(ekegg_down)) > 0) {
    write.csv(as.data.frame(ekegg_down),
              paste0(prefix, "_KEGG_Down.csv"),
              row.names = FALSE)
  } else {
    message("No enriched KEGG terms (down genes).")
  }
  
  cat("[Info]", prefix, " => GO/KEGG 富集分析完成.\n")
  
  
  ##=========================##
  ##   F) 可视化富集结果     ##
  ##=========================##
  plot_and_save <- function(enrich_obj, subprefix = "GO_BP_Up", topN = 10) {
    if (is.null(enrich_obj) || nrow(as.data.frame(enrich_obj)) < 1) {
      cat("[Warn]", prefix, "=>", subprefix, "结果为空.\n")
      return(NULL)
    }
    # 获取描述并智能换行
    descriptions <- enrich_obj@result$Description
    # 根据描述自动换行（这里每行最多7个单词）
    desc_wrapped <- sapply(descriptions, function(x) smart_wrap_by_words(x, 7))
    
    # 自定义格式化标签（小于0.001时用科学计数法，否则保留3位小数）
    custom_labels <- function(x) {
      ifelse(x < 0.001,
             formatC(x, format = "e", digits = 1),
             formatC(x, format = "f", digits = 3))
    }
    
    ## 绘制 barplot
    p_bar <- barplot(enrich_obj, showCategory = topN) +
      ggtitle(paste0(prefix, "_", subprefix, " (barplot)")) +
      scale_y_discrete(labels = desc_wrapped) +
      my_theme +
      scale_color_viridis_c(labels = custom_labels) +
      theme(
        axis.text.y = element_text(size = 12, color = "black"),
        panel.border = element_rect(color = "black", fill = NA, size = 1)
      )
    ggsave(filename = paste0(prefix, "_", subprefix, "_barplot.png"),
           plot = p_bar, dpi = 300, bg = "transparent", width = 10, height = 8)
    
    ## 绘制 dotplot，并为图形加上黑色边框
    p_dot <- dotplot(enrich_obj, showCategory = topN) +
      ggtitle(paste0(prefix, "_", subprefix, " (dotplot)")) +
      scale_y_discrete(labels = desc_wrapped) +
      my_theme +
      scale_color_viridis_c(labels = custom_labels) +
      theme(
        axis.text.y = element_text(size = 12, color = "black"),
        panel.border = element_rect(color = "black", fill = NA, size = 1)
      )
    ggsave(filename = paste0(prefix, "_", subprefix, "_dotplot.png"),
           plot = p_dot, dpi = 300, bg = "transparent", width = 10, height = 8)
    
    ## 绘制 cnetplot
    cnp <- cnetplot(enrich_obj, showCategory = min(topN, 5), foldChange = NULL,
                    circular = FALSE, colorEdge = TRUE) +
      my_theme +
      scale_color_viridis_c(labels = custom_labels) +
      theme(
        axis.text.y = element_text(size = 12, color = "black"),
        panel.border = element_rect(color = "black", fill = NA, size = 1)
      )
    ggsave(filename = paste0(prefix, "_", subprefix, "_cnetplot.png"),
           plot = cnp, dpi = 300, bg = "transparent", width = 12, height = 10)
  }
  
  # 分别可视化 GO 与 KEGG 的上调和下调结果
  plot_and_save(ego_up, "GO_BP_Up", topN = 15)
  plot_and_save(ego_down, "GO_BP_Down", topN = 15)
  plot_and_save(ekegg_up, "KEGG_Up", topN = 10)
  plot_and_save(ekegg_down, "KEGG_Down", topN = 10)
  
  cat("[Info]", prefix, " => 富集结果可视化完成.\n")
  
  ##==========================##
  ##   G) (可选) GSEA 分析     ##
  ##==========================##
  # 构建 geneList：使用全部差异结果（基于 gene_short_name）
  geneList <- sort(setNames(diff_all$log2_fc, diff_all$gene_short_name), decreasing = TRUE)
  cat("\n[Info]", prefix, " => GSEA geneList 长度:", length(geneList), "\n")
  
  if(do_gsea){
    if(length(geneList) > 10){
      tryCatch({
        gsea_go <- gseGO(
          geneList     = geneList,
          OrgDb        = org.Hs.eg.db,
          keyType      = "SYMBOL",
          ont          = "BP",
          pAdjustMethod = "BH",
          pvalueCutoff = p_cut,
          verbose      = FALSE
        )
        if(!is.null(gsea_go) && nrow(as.data.frame(gsea_go)) > 0){
          # 自定义标签格式（与前面类似）
          custom_labels_fill <- function(x) {
            ifelse(x < 0.001,
                   formatC(x, format = "e", digits = 1),
                   formatC(x, format = "f", digits = 3))
          }
          
          p_gsea_ridge <- ridgeplot(gsea_go, showCategory = 20, fill = "p.adjust") +
            scale_fill_viridis_c(labels = custom_labels_fill, trans = "log10") +
            my_theme +
            theme(
              plot.margin = margin(t = 5, r = 5, b = 5, l = 100),
              axis.text.y = element_text(size = 12, color = "black"),
              panel.border = element_rect(color = "black", fill = NA, size = 1)
            ) +
            ggtitle(paste0(prefix, "_GSEA_GO_BP (ridgeplot)")) +
            scale_x_continuous(expand = c(0.05, 0))  # 调整 x 轴扩展，压缩横坐标
          ggsave(filename = paste0(prefix, "_GSEA_GO_ridge.png"),
                 plot = p_gsea_ridge, dpi = 300, bg = "transparent", width = 10, height = 16)
          
          topPath <- as.data.frame(gsea_go)$ID[1]
          p_gsea <- gseaplot2(gsea_go, geneSetID = topPath, title = topPath) +
            my_theme +
            theme(
              panel.border = element_rect(color = "black", fill = NA, size = 1),
              axis.text = element_text(color = "black")
            ) +
            ggtitle(paste0(prefix, "_GSEA_GO_topPath"))
          ggsave(filename = paste0(prefix, "_GSEA_GO_topPath.png"),
                 plot = p_gsea, dpi = 300, bg = "transparent", width = 10, height = 8)
          
          write.csv(as.data.frame(gsea_go), 
                    paste0(prefix, "_GSEA_GO_Results.csv"), 
                    row.names = FALSE)
        } else {
          message("No significant GSEA terms.")
        }
      }, error = function(e) {
        warning("GSEA analysis error: ", e)
      })
    }
  }
  
  message("Finished: ", prefix, " analysis completed.")
}

##===============================##
##   D) 调用 do_enrichment 函数    ##
##===============================##
diff_file_bcell <- "Integrated_B_TopGenes_Strict.csv"
do_enrichment(
  diff_file = diff_file_bcell,
  prefix    = "Integrated_B_Trajectory",
  p_cut     = 0.05,
  fc_cut    = 0.2,
  do_gsea   = TRUE
)

cat("\n=== [ALL DONE] B 细胞分化 GSEA 分析完毕, 请查看输出文件. ===\n")


##===============================##
##   E) 追加：汇总 GO/KEGG/GSEA Top20 通路到一个 TXT
##===============================##
prefix <- "Integrated_B_Trajectory"

# 1) 写出 KEGG & GSEA 结果 CSV（如果对象存在且非空）
if (exists("ekegg_up") && nrow(as.data.frame(ekegg_up)) > 0) {
  write.csv(as.data.frame(ekegg_up),
            paste0(prefix, "_KEGG_Up.csv"),
            row.names = FALSE)
}
if (exists("ekegg_down") && nrow(as.data.frame(ekegg_down)) > 0) {
  write.csv(as.data.frame(ekegg_down),
            paste0(prefix, "_KEGG_Down.csv"),
            row.names = FALSE)
}
if (exists("gsea_go") && nrow(as.data.frame(gsea_go)) > 0) {
  write.csv(as.data.frame(gsea_go),
            paste0(prefix, "_GSEA_GO_Results.csv"),
            row.names = FALSE)
}

# 2) 读取各 Top20（文件不存在时给提示文字）
go_up     <- if (file.exists(paste0(prefix, "_GO_Results_up.csv"))) {
  head(read.csv(paste0(prefix, "_GO_Results_up.csv"), stringsAsFactors = FALSE)$Description, 20)
} else "<No GO Up results>"

go_down   <- if (file.exists(paste0(prefix, "_GO_Results_down.csv"))) {
  head(read.csv(paste0(prefix, "_GO_Results_down.csv"), stringsAsFactors = FALSE)$Description, 20)
} else "<No GO Down results>"

kegg_up   <- if (file.exists(paste0(prefix, "_KEGG_Up.csv"))) {
  head(read.csv(paste0(prefix, "_KEGG_Up.csv"), stringsAsFactors = FALSE)$Description, 20)
} else "<No KEGG Up results>"

kegg_down <- if (file.exists(paste0(prefix, "_KEGG_Down.csv"))) {
  head(read.csv(paste0(prefix, "_KEGG_Down.csv"), stringsAsFactors = FALSE)$Description, 20)
} else "<No KEGG Down results>"

gsea_bp   <- if (file.exists(paste0(prefix, "_GSEA_GO_Results.csv"))) {
  head(read.csv(paste0(prefix, "_GSEA_GO_Results.csv"), stringsAsFactors = FALSE)$Description, 20)
} else "<No GSEA GO‑BP results>"

# 3) 合并区块并在区块间留一个空行
all_lines <- c(
  "## GO Upregulated (Top20) ##",     go_up,     "",
  "## GO Downregulated (Top20) ##",   go_down,   "",
  "## KEGG Upregulated (Top20) ##",   kegg_up,   "",
  "## KEGG Downregulated (Top20) ##", kegg_down, "",
  "## GSEA GO‑BP (Top20) ##",         gsea_bp
)

# 4) 写入并打印
out_txt <- paste0(prefix, "_AllPathways_Top20.txt")
writeLines(all_lines, con = out_txt)
cat("==> 已生成汇总文件：", out_txt, "\n")
