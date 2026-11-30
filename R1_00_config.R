############################################################
# R1_00_config.R
# Shared settings and helper functions for the first-revision analyses
# (R1_01 and R1_02). Run the scripts from the folder that contains them.
############################################################

# Paths
DATA_DIR       <- "data"                               # Seurat objects from the original analysis
HARMONIZED_DIR <- file.path(DATA_DIR, "harmonized")    # gene-symbol-harmonized objects written by R1_01
OUT_DIR        <- file.path("results", "R1")
CACHE_DIR      <- file.path(OUT_DIR, "cache")
for (d in c(HARMONIZED_DIR, OUT_DIR, CACHE_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

INTEGRATED_RDS <- file.path(HARMONIZED_DIR, "Integrated_Combined_Control_PD_Final.rds")

# Packages
pkg_cran <- c("Seurat", "dplyr", "tidyr", "tibble", "purrr", "stringr", "ggplot2",
              "readr", "data.table", "Matrix", "randomForest", "caret", "pROC", "broom")
for (p in pkg_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}

# Optional packages used by selected scripts
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("org.Hs.eg.db", "AnnotationDbi")) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}

set.seed(20260918)

# Plot settings
CTRL_COL <- "dodgerblue"   # same colors as the CellChat and trajectory figures
PD_COL <- "firebrick"
BASE_THEME <- ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    text = ggplot2::element_text(color = "black"),
    axis.text = ggplot2::element_text(color = "black"),
    axis.title = ggplot2::element_text(color = "black"),
    plot.title = ggplot2::element_text(color = "black", hjust = 0.5),
    legend.text = ggplot2::element_text(color = "black"),
    legend.title = ggplot2::element_text(color = "black")
  )

# Gene exclusion list, as in the original random forest script
BASE_EXCLUDE <- c(
  "EEF1G","RPL22L1","ATP5F1E","ATP5E","ATP5MG","ATP5MC2","ATP5L",
  "ATP5G2","ATP5I","ATP6V0C","ATP5F1D","ATP5PF","TUBB4B","RNASEK",
  "HSPA1A","HSPA1B","HSPA5","HSPH1","RACK1","GNB2L1",
  "NOP53","SLC38A2","TOMM6","TRIR","CIAO2B","HBB","SHFM1",
  "DNAJA1","DDX3X","RPL17","ATP5F1B","CSRNP1","EIF4A1"
)
PREFIX_PATTERN <- "^(MT-|RPS|RPL|EEF|EIF|HSP|ATP5|TUBB|GNB)"
MANUAL_EXTRA <- c("GAS5", "PTRF", "H2AFX")
# Genes whose detection is confined to one source dataset within a condition
# (for example NME2 in gse207502). Written by R1_01; excluded from DEG-based
# feature selection and display lists only, never deleted from the object.
DATASET_SPECIFIC_FILE <- file.path(OUT_DIR, "dataset_specific_genes_flagged.csv")
DATASET_SPECIFIC_EXCLUDE <- if (file.exists(DATASET_SPECIFIC_FILE)) {
  readr::read_csv(DATASET_SPECIFIC_FILE, show_col_types = FALSE)$gene
} else character(0)


# Helper functions
load_integrated_object <- function(path = INTEGRATED_RDS) {
  if (!file.exists(path)) stop("Cannot find integrated RDS: ", path)
  obj <- readRDS(path)
  # Seurat v5: join split layers before GetAssayData and FindMarkers
  lay <- tryCatch(SeuratObject::Layers(obj[["RNA"]]), error = function(e) character())
  if (any(grepl("^(counts|data)\\.", lay))) {
    message("Joining split RNA layers ...")
    obj[["RNA"]] <- SeuratObject::JoinLayers(obj[["RNA"]])
  }
  Seurat::DefaultAssay(obj) <- "RNA"
  md <- obj@meta.data
  message("Loaded object: ", ncol(obj), " cells; ", nrow(obj), " genes")
  message("Metadata columns: ", paste(colnames(md), collapse = ", "))
  obj
}

pick_col <- function(md, candidates, required = TRUE, label = "column") {
  hit <- candidates[candidates %in% colnames(md)]
  if (length(hit) > 0) return(hit[1])
  if (required) stop("Could not find ", label, ". Tried: ", paste(candidates, collapse = ", "))
  NA_character_
}

standardize_group <- function(x) {
  y <- as.character(x)
  y[grepl("^PD$|periodontitis|disease|case", y, ignore.case = TRUE)] <- "PD"
  y[grepl("control|healthy|health|normal|HC", y, ignore.case = TRUE)] <- "Control"
  factor(y, levels = c("Control", "PD"))
}

prepare_metadata <- function(obj) {
  md <- obj@meta.data
  # Columns of the integration pipeline are listed first, so that a column inherited
  # from a source dataset (for example "cell_type" or "dataset") is not picked instead.
  group_col <- pick_col(md, c("group", "Group", "condition", "Condition", "PD_flag", "disease", "Disease"), label = "group column")
  dataset_col <- pick_col(md, c("orig.ident", "dataset", "Dataset", "orig.ident2", "sample", "Sample", "GSE", "study", "Study"), label = "dataset column")
  celltype_col <- pick_col(md, c("celltype", "cell_type", "CellType", "manual_annotation", "manual_annotation_manual", "seurat_clusters"), label = "cell-type column")
  message("[prepare_metadata] group = ", group_col, "; dataset = ", dataset_col, "; celltype = ", celltype_col)
  print(table(md[[dataset_col]], md[[group_col]], useNA = "ifany"))
  obj$rev_group <- standardize_group(md[[group_col]])
  obj$rev_dataset <- as.factor(md[[dataset_col]])
  obj$rev_celltype <- as.factor(md[[celltype_col]])
  obj
}

filter_candidate_genes <- function(deg_table, n_candidate = 50) {
  if (is.null(rownames(deg_table))) stop("DEG table must have gene symbols as rownames")
  df <- deg_table
  df$gene <- rownames(df)
  df <- df %>% dplyr::filter(!is.na(p_val_adj), p_val_adj < 0.05)
  lnc_exclude <- grep("^(SNHG|LINC)", df$gene, value = TRUE)
  excluded <- unique(c(BASE_EXCLUDE, lnc_exclude, MANUAL_EXTRA, DATASET_SPECIFIC_EXCLUDE))
  df <- df %>%
    dplyr::filter(!gene %in% excluded) %>%
    dplyr::filter(!grepl(PREFIX_PATTERN, gene, ignore.case = TRUE))
  # Entrez de-duplication, as in the original script
  ent <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                               keys = df$gene, column = "ENTREZID", keytype = "SYMBOL",
                               multiVals = "first")
  df$Entrez <- unname(ent[df$gene])
  df <- df %>% dplyr::filter(!is.na(Entrez)) %>% dplyr::distinct(Entrez, .keep_all = TRUE)
  df <- df %>% dplyr::arrange(p_val_adj)
  head(df$gene, n_candidate)
}

safe_get_expr <- function(obj, genes, assay = "RNA") {
  genes <- intersect(genes, rownames(obj))
  if (length(genes) == 0) stop("No requested genes found in object")
  mat <- Seurat::GetAssayData(obj, assay = assay, layer = "data")
  mat[genes, , drop = FALSE]
}

save_table <- function(x, filename) {
  path <- file.path(OUT_DIR, filename)
  readr::write_csv(as.data.frame(x), path)
  message("Saved: ", path)
  invisible(path)
}

save_plot <- function(p, filename, width = 7, height = 5) {
  path <- file.path(OUT_DIR, filename)
  ggplot2::ggsave(path, p, width = width, height = height, dpi = 300)
  message("Saved: ", path)
  invisible(path)
}

module_score_one_by_one <- function(obj, modules, prefix = "mod", assay = "RNA", seed = 20260918, ctrl = 100) {
  set.seed(seed)
  out_cols <- c()
  for (nm in names(modules)) {
    genes <- intersect(modules[[nm]], rownames(obj))
    if (length(genes) < 2) {
      warning("Skipping module ", nm, ": fewer than 2 genes found")
      next
    }
    col_prefix <- paste0(prefix, "_", make.names(nm), "_")
    old_cols <- colnames(obj@meta.data)
    obj <- Seurat::AddModuleScore(obj, features = list(genes), name = col_prefix,
                                  assay = assay, ctrl = ctrl, seed = seed, search = FALSE)
    new_col <- setdiff(colnames(obj@meta.data), old_cols)
    if (length(new_col) != 1) stop("Unexpected AddModuleScore output for module ", nm)
    final_col <- paste0(prefix, "_", make.names(nm))
    colnames(obj@meta.data)[colnames(obj@meta.data) == new_col] <- final_col
    out_cols <- c(out_cols, final_col)
  }
  attr(obj, "module_score_columns") <- out_cols
  obj
}

compare_by_group <- function(df, value_col, group_col = "rev_group") {
  d <- df %>% dplyr::filter(!is.na(.data[[value_col]]), !is.na(.data[[group_col]]))
  if (length(unique(d[[group_col]])) < 2) return(NULL)
  w <- suppressWarnings(wilcox.test(as.formula(paste(value_col, "~", group_col)), data = d))
  # rank-based effect size; W refers to the first level (Control)
  n_c <- as.numeric(sum(d[[group_col]] == "Control")); n_p <- as.numeric(sum(d[[group_col]] == "PD"))
  cliffs_delta_PD_vs_Control <- 1 - 2 * unname(w$statistic) / (n_c * n_p)
  d %>%
    dplyr::group_by(.data[[group_col]]) %>%
    dplyr::summarise(n = dplyr::n(), mean = mean(.data[[value_col]], na.rm = TRUE),
                     median = median(.data[[value_col]], na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = dplyr::all_of(group_col), values_from = c(n, mean, median)) %>%
    dplyr::mutate(feature = value_col, p_value = w$p.value,
                  cliffs_delta_PD_vs_Control = cliffs_delta_PD_vs_Control)
}
