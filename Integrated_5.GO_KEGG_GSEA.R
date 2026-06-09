#############################
##  0. 加载必要的 R 包     ##
#############################

# 如果以下包未安装，请先安装：
# install.packages(c("tidyverse", "ggplot2", "viridis", "stringr"))
# BiocManager::install(c("clusterProfiler", "enrichplot", "org.Hs.eg.db"))

library(tidyverse)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)   # 人类注释数据库
library(ggplot2)
library(viridis)
library(stringr)

#############################
##  1. 设置全局参数        ##
#############################

# 设置工作路径，请修改为你的 DEG 文件所在的路径
setwd("/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human/DEG_Lists by volcano_score = |avg_log2FC| * (–log10(p_val_adj))")

# 定义输出文件夹（请确保该文件夹已存在，或者取消下面注释创建它）
out_folder <- "/Volumes/T9 Chen 4T/Integrated scRNAseq data/Periodontitis_human/Integrated-5. GO_KEGG_GSEA"
# ←—— 在这里插入：确保输出目录存在
if (!dir.exists(out_folder)) {
  dir.create(out_folder, recursive = TRUE)
}

# dir.create(out_folder, recursive = TRUE)  # 若文件夹不存在，可先创建


# 设置富集分析的 p 值阈值
pCut <- 0.05

# 自定义输出图片的主题风格（背景透明、配色高级）
my_theme <- theme_minimal(base_size = 12) +
  theme(
    panel.background = element_rect(fill = "transparent", color = NA),
    plot.background = element_rect(fill = "transparent", color = NA),
    legend.background = element_rect(fill = "transparent", color = NA),
    legend.box.background = element_rect(fill = "transparent", color = NA),
    plot.title = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 11)
  )

# 使用人类的注释数据库 org.Hs.eg.db
orgDb <- org.Hs.eg.db

# 获取人类中有效的 SYMBOL 列表，用于检测基因符号的有效性
valid_symbols <- keys(orgDb, keytype = "SYMBOL")

#############################
##  2. 定义分析函数        ##
#############################

analyze_DEG_files <- function(folder_path) {
  
  # 列出当前文件夹下所有 CSV 文件（全路径），要求文件名格式：Integrated_XXX_DEG_List.csv
  csv_files <- list.files(folder_path, pattern = "^Integrated_.*_DEG_List\\.csv$", full.names = TRUE)
  
  # 依次处理每一个文件
  for(f in csv_files){
    message("Processing file: ", f)
    
    # 提取细胞类型名称（去除前缀“Integrated_”和后缀“_DEG_List.csv”）
    file_name <- basename(f)
    cell_type <- file_name %>%
      str_remove("^Integrated_") %>%
      str_remove("_DEG_List\\.csv$")
    
    # 读入数据（确保 CSV 中包含 gene, avg_log2FC, p_val_adj 等字段）
    deg_data <- read.csv(f, header = TRUE, stringsAsFactors = FALSE)
    
    # 检查基因符号是否符合要求
    geneSymbols <- deg_data$gene
    invalid_genes <- setdiff(geneSymbols, valid_symbols)
    if(length(invalid_genes) > 0){
      warning("File ", f, ": ", length(invalid_genes), " gene symbols are not valid for org.Hs.eg.db.")
    } else {
      message("All gene symbols in ", f, " are valid.")
    }
    
    # 根据 avg_log2FC 判断上调和下调，同时筛选校正后 p 值 < pCut
    deg_up <- deg_data %>% filter(avg_log2FC > 0, p_val_adj < pCut)
    deg_down <- deg_data %>% filter(avg_log2FC < 0, p_val_adj < pCut)
    
    # 构建用于 GSEA 分析的基因排名列表：以 avg_log2FC 排序，去除重复或缺失的基因
    all_genes <- deg_data %>% 
      arrange(desc(avg_log2FC)) %>% 
      distinct(gene, .keep_all = TRUE)
    
    geneList <- all_genes$avg_log2FC
    names(geneList) <- all_genes$gene
    geneList <- sort(geneList, decreasing = TRUE)
    
    ################
    #  2.1 GO 分析  #
    ################
    
    ## 上调基因 GO 分析
    if(nrow(deg_up) > 0){
      tryCatch({
        go_res_up <- enrichGO(
          gene          = deg_up$gene,
          OrgDb         = orgDb,
          keyType       = "SYMBOL",
          ont           = "ALL",
          pAdjustMethod = "BH",
          pvalueCutoff  = pCut,
          qvalueCutoff  = pCut
        )
        if(!is.null(go_res_up) && nrow(as.data.frame(go_res_up)) > 0){
          p_go_dot_up <- dotplot(go_res_up, showCategory = 10, font.size = 10) +
            my_theme + 
            scale_color_viridis_c() +
            theme(panel.border = element_rect(color = "black", fill = NA, size = 1)) +
            ggtitle(paste0(cell_type, " GO enrichment (up genes)"))
          
          ggsave(
            filename = file.path(out_folder, paste0("Integrated_", cell_type, "_GO_dotplot_up.png")),
            plot = p_go_dot_up, dpi = 300, bg = "transparent", width = 7, height = 6
          )
          
          p_go_cnet_up <- cnetplot(go_res_up, showCategory = 5, foldChange = NULL,
                                   circular = FALSE, colorEdge = TRUE) +
            my_theme +
            theme(panel.border = element_rect(color = "black", fill = NA, size = 1)) +
            ggtitle(paste0(cell_type, " GO cnetplot (up genes)"))
          
          ggsave(
            filename = file.path(out_folder, paste0("Integrated_", cell_type, "_GO_cnetplot_up.png")),
            plot = p_go_cnet_up, dpi = 300, bg = "transparent", width = 8, height = 6
          )
          
          write.csv(as.data.frame(go_res_up), 
                    file = file.path(out_folder, paste0("Integrated_", cell_type, "_GO_Results_up.csv")), 
                    row.names = FALSE)
        } else {
          message("No enriched GO terms (up genes) for ", cell_type)
        }
      }, error = function(e) {
        warning("GO (up) analysis error for ", cell_type, ": ", e)
      })
    }
    
    ## 下调基因 GO 分析
    if(nrow(deg_down) > 0){
      tryCatch({
        go_res_down <- enrichGO(
          gene          = deg_down$gene,
          OrgDb         = orgDb,
          keyType       = "SYMBOL",
          ont           = "ALL",
          pAdjustMethod = "BH",
          pvalueCutoff  = pCut,
          qvalueCutoff  = pCut
        )
        if(!is.null(go_res_down) && nrow(as.data.frame(go_res_down)) > 0){
          p_go_dot_down <- dotplot(go_res_down, showCategory = 10, font.size = 10) +
            my_theme + 
            scale_color_viridis_c() +
            theme(panel.border = element_rect(color = "black", fill = NA, size = 1)) +
            ggtitle(paste0(cell_type, " GO enrichment (down genes)"))
          
          ggsave(
            filename = file.path(out_folder, paste0("Integrated_", cell_type, "_GO_dotplot_down.png")),
            plot = p_go_dot_down, dpi = 300, bg = "transparent", width = 7, height = 6
          )
          
          p_go_cnet_down <- cnetplot(go_res_down, showCategory = 5, foldChange = NULL,
                                     circular = FALSE, colorEdge = TRUE) +
            my_theme +
            theme(panel.border = element_rect(color = "black", fill = NA, size = 1)) +
            ggtitle(paste0(cell_type, " GO cnetplot (down genes)"))
          
          ggsave(
            filename = file.path(out_folder, paste0("Integrated_", cell_type, "_GO_cnetplot_down.png")),
            plot = p_go_cnet_down, dpi = 300, bg = "transparent", width = 8, height = 6
          )
          
          write.csv(as.data.frame(go_res_down), 
                    file = file.path(out_folder, paste0("Integrated_", cell_type, "_GO_Results_down.csv")), 
                    row.names = FALSE)
        } else {
          message("No enriched GO terms (down genes) for ", cell_type)
        }
      }, error = function(e) {
        warning("GO (down) analysis error for ", cell_type, ": ", e)
      })
    }
    
    ################
    #  2.2 KEGG 分析 #
    ################
    # 人类在 KEGG 数据库中对应 "hsa"
    
    ## 上调基因 KEGG 分析
    if(nrow(deg_up) > 0){
      tryCatch({
        deg_up_entrez <- bitr(deg_up$gene, 
                              fromType = "SYMBOL", 
                              toType = "ENTREZID", 
                              OrgDb = orgDb)
        if(!is.null(deg_up_entrez) && nrow(deg_up_entrez) > 0){
          kegg_res_up <- enrichKEGG(
            gene         = deg_up_entrez$ENTREZID,
            organism     = "hsa",
            pvalueCutoff = pCut
          )
          if(!is.null(kegg_res_up) && nrow(as.data.frame(kegg_res_up)) > 0){
            p_kegg_dot_up <- dotplot(kegg_res_up, showCategory = 10, font.size = 10) +
              my_theme + 
              scale_color_viridis_c() +
              theme(panel.border = element_rect(color = "black", fill = NA, size = 1)) +
              ggtitle(paste0(cell_type, " KEGG enrichment (up genes)"))
            
            ggsave(
              filename = file.path(out_folder, paste0("Integrated_", cell_type, "_KEGG_dotplot_up.png")),
              plot = p_kegg_dot_up, dpi = 300, bg = "transparent", width = 7, height = 6
            )
            
            write.csv(as.data.frame(kegg_res_up), 
                      file = file.path(out_folder, paste0("Integrated_", cell_type, "_KEGG_Results_up.csv")), 
                      row.names = FALSE)
          } else {
            message("No enriched KEGG terms (up genes) for ", cell_type)
          }
        }
      }, error = function(e) {
        warning("KEGG (up) analysis error for ", cell_type, ": ", e)
      })
    }
    
    ## 下调基因 KEGG 分析
    if(nrow(deg_down) > 0){
      tryCatch({
        deg_down_entrez <- bitr(deg_down$gene, 
                                fromType = "SYMBOL", 
                                toType = "ENTREZID", 
                                OrgDb = orgDb)
        if(!is.null(deg_down_entrez) && nrow(deg_down_entrez) > 0){
          kegg_res_down <- enrichKEGG(
            gene         = deg_down_entrez$ENTREZID,
            organism     = "hsa",
            pvalueCutoff = pCut
          )
          if(!is.null(kegg_res_down) && nrow(as.data.frame(kegg_res_down)) > 0){
            p_kegg_dot_down <- dotplot(kegg_res_down, showCategory = 10, font.size = 10) +
              my_theme + 
              scale_color_viridis_c() +
              theme(panel.border = element_rect(color = "black", fill = NA, size = 1)) +
              ggtitle(paste0(cell_type, " KEGG enrichment (down genes)"))
            
            ggsave(
              filename = file.path(out_folder, paste0("Integrated_", cell_type, "_KEGG_dotplot_down.png")),
              plot = p_kegg_dot_down, dpi = 300, bg = "transparent", width = 7, height = 6
            )
            
            write.csv(as.data.frame(kegg_res_down), 
                      file = file.path(out_folder, paste0("Integrated_", cell_type, "_KEGG_Results_down.csv")), 
                      row.names = FALSE)
          } else {
            message("No enriched KEGG terms (down genes) for ", cell_type)
          }
        }
      }, error = function(e) {
        warning("KEGG (down) analysis error for ", cell_type, ": ", e)
      })
    }
    
    ################
    #  2.3 GSEA 分析 #
    ################
    # GSEA 分析使用整个基因排名列表（上调和下调一起）
    
    if(length(geneList) > 10){
      tryCatch({
        gsea_go <- gseGO(
          geneList      = geneList,
          OrgDb         = orgDb,
          keyType       = "SYMBOL",
          ont           = "BP",          # 此处以生物过程（BP）为例
          pAdjustMethod = "BH",
          pvalueCutoff  = pCut,
          eps           = 1e-300,
          verbose       = FALSE
        )
        if(!is.null(gsea_go) && nrow(as.data.frame(gsea_go)) > 0){
          # 使用原始 pvalue 计算 -log10(pvalue) 作为颜色指标
          gsea_result_df <- as.data.frame(gsea_go)
          gsea_result_df$negLog10P <- -log10(gsea_result_df$pvalue)
          gsea_go@result <- gsea_result_df
          
          p_gsea_ridge <- ridgeplot(
            gsea_go,
            showCategory = 14,
            fill         = "negLog10P"
          ) +
            scale_fill_viridis_c(
              name   = expression(-log[10](italic(p))),
              labels = function(x) sprintf("%.1f", x)
            ) +
            my_theme +
            theme(
              text              = element_text(size = 16),           # 整体文字放大
              axis.text.y       = element_text(size = 16),           # y 轴条目再放大
              plot.title        = element_text(size = 16, face="bold"),
              panel.border      = element_rect(color = "black", fill=NA, size=1)
            ) +
            ggtitle(paste0(cell_type))
          
          
          
          ggsave(
            filename = file.path(out_folder, paste0("Integrated_", cell_type, "_GSEA_GO_ridge.png")),
            plot = p_gsea_ridge, dpi = 300, bg = "transparent", width = 7, height = 10
          )
          
          # 选取最显著通路（第一行）的 ID 进行富集曲线绘图
          topPath <- gsea_result_df$ID[1]
          p_gsea <- gseaplot2(gsea_go, geneSetID = topPath, title = topPath) +
            my_theme +
            theme(panel.border = element_rect(color = "black", fill = NA, size = 1))
          
          ggsave(
            filename = file.path(out_folder, paste0("Integrated_", cell_type, "_GSEA_GO_topPath.png")),
            plot = p_gsea, dpi = 300, bg = "transparent", width = 7, height = 6
          )
          
          write.csv(gsea_result_df, 
                    file = file.path(out_folder, paste0("Integrated_", cell_type, "_GSEA_GO_Results.csv")), 
                    row.names = FALSE)
        } else {
          message("No significant GSEA terms for ", cell_type)
        }
      }, error = function(e) {
        warning("GSEA analysis error for ", cell_type, ": ", e)
      })
    }
    
    message("Finished: Integrated_", cell_type)
  }
}

#############################
##  3. 运行分析            ##
#############################

# 使用当前工作目录作为 DEG 文件夹（也可指定其他路径）
deg_folder <- getwd()

# 分析该文件夹下所有符合条件的 CSV 文件
analyze_DEG_files(deg_folder)

message("=== 所有分析完成！ ===")
