############################################################
# R2_00_config.R
# Shared settings and helper functions for the second-revision analyses
# (R2_01 and R2_02). Run the scripts from the folder that contains them,
# after R1_01, whose outputs are used here.
#
# The design below (datasets, gene filters, seeds, panel size, score and
# threshold) was fixed before GSE16134 was analyzed.
############################################################

# ---------------------------------------------------------
# Paths
# ---------------------------------------------------------
DATA_DIR     <- "data"
R1_OUT_DIR   <- file.path("results", "R1")
OUT_DIR_R2   <- file.path("results", "R2")
CACHE_DIR_R2 <- file.path(OUT_DIR_R2, "cache")
FIG_DIR_R2   <- file.path(OUT_DIR_R2, "figures")
for (d in c(OUT_DIR_R2, CACHE_DIR_R2, FIG_DIR_R2)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

HARMONIZED_RDS <- file.path(DATA_DIR, "harmonized", "Integrated_Combined_Control_PD_Final.rds")  # written by R1_01
ORIGINAL_RDS   <- file.path(DATA_DIR, "Integrated_Combined_Control_PD_Final.rds")                # object used for the original CellChat analysis
DATASET_SPECIFIC_FILE <- file.path(R1_OUT_DIR, "dataset_specific_genes_flagged.csv")             # written by R1_01
TOP50_FILE            <- file.path(R1_OUT_DIR, "global_top50_genes.csv")                         # written by R1_01

# GSE16134 series matrix downloaded from GEO
GSE16134_SERIES_FILE <- file.path(DATA_DIR, "GSE16134_series_matrix.txt.gz")
# Cohort structure from the GEO record; the GSE16134 part stops if any check fails
GSE16134_EXPECTED <- list(n_samples = 310, n_diseased = 241, n_healthy = 69, n_patients = 120)

# ---------------------------------------------------------
# Design
# ---------------------------------------------------------
PAIRED_DATASETS  <- c("gse164241", "gse152042")  # the two datasets containing both conditions
CONTROL_ONLY_DS  <- "byrd20"                     # used only as extra training controls in a sensitivity analysis
EXCLUDED_DS      <- "gse207502"                  # post-treatment tissue; not used for feature ranking, model training or testing
N_CANDIDATE      <- 50
TOPN_VALUES      <- c(10, 20, 30, 50)
FINAL_PANEL_SIZE <- 20
NTREE            <- 1000
SEED             <- 20260918
N_BOOT           <- 2000   # patient-clustered bootstrap replicates
N_RANDOM_SETS    <- 1000   # expression-matched random gene sets for GSE16134
SCORE_THRESHOLD  <- 0      # threshold of the cohort-standardized score

# CellChat pathways and sender/receiver groups checked in the sensitivity analysis
CC_HIGHLIGHTED_PATHWAYS <- c("CCL", "GALECTIN", "IGF", "SEMA3", "TWEAK", "PDGF", "VISFATIN",
                             "COLLAGEN", "FN1", "LAMININ", "MIF", "CXCL", "MK", "VEGF", "ANGPTL")
CC_OUTGOING_CHECK <- list(COLLAGEN = "fibroblast", FN1 = "fibroblast", LAMININ = "fibroblast",
                          MIF = "myeloid_endothelial", CXCL = "myeloid_endothelial", MK = "myeloid_endothelial")
CC_INCOMING_CHECK <- c("CXCL", "VEGF", "ANGPTL")
CC_FIBROBLAST <- c("GingFib", "InfFib", "MyoFib")
CC_MYELOID_ENDO <- c("Mono", "DC", "Macro", "Neut", "LEC", "VEC")
CC_TNK_VASC <- c("Th", "CTL", "Treg", "NK", "LEC", "VEC")

# ---------------------------------------------------------
# Packages
# ---------------------------------------------------------
pkg_cran <- c("Seurat", "SeuratObject", "dplyr", "tidyr", "tibble", "purrr", "stringr", "ggplot2",
              "readr", "Matrix", "randomForest", "caret", "pROC", "svglite", "ggrepel", "openxlsx")
for (p in pkg_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("org.Hs.eg.db", "AnnotationDbi", "limma", "hgu133plus2.db")) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}
set.seed(SEED)

# ---------------------------------------------------------
# Plot style
# ---------------------------------------------------------
CTRL_COL <- "dodgerblue"
PD_COL   <- "firebrick"
BASE_THEME <- ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    text = ggplot2::element_text(color = "black"),
    axis.text = ggplot2::element_text(color = "black"),
    axis.title = ggplot2::element_text(color = "black"),
    plot.title = ggplot2::element_text(color = "black", hjust = 0.5),
    legend.text = ggplot2::element_text(color = "black"),
    legend.title = ggplot2::element_text(color = "black"),
    strip.text = ggplot2::element_text(color = "black")
  )

# ---------------------------------------------------------
# Gene exclusion rules, as in R1_00_config.R plus the MTRNR2L family,
# which is excluded for the same reason as MT- genes (these humanin-like
# loci are homologous to MT-RNR2)
# ---------------------------------------------------------
BASE_EXCLUDE <- c(
  "EEF1G","RPL22L1","ATP5F1E","ATP5E","ATP5MG","ATP5MC2","ATP5L",
  "ATP5G2","ATP5I","ATP6V0C","ATP5F1D","ATP5PF","TUBB4B","RNASEK",
  "HSPA1A","HSPA1B","HSPA5","HSPH1","RACK1","GNB2L1",
  "NOP53","SLC38A2","TOMM6","TRIR","CIAO2B","HBB","SHFM1",
  "DNAJA1","DDX3X","RPL17","ATP5F1B","CSRNP1","EIF4A1"
)
PREFIX_PATTERN <- "^(MT-|MTRNR2L|RPS|RPL|EEF|EIF|HSP|ATP5|TUBB|GNB)"
MANUAL_EXTRA   <- c("GAS5", "PTRF", "H2AFX")
# Predefined list of dataset-specific genes from R1_01, held fixed in every fold
if (!file.exists(DATASET_SPECIFIC_FILE)) stop("Run R1_01 first: ", DATASET_SPECIFIC_FILE, " not found")
DATASET_SPECIFIC_EXCLUDE <- readr::read_csv(DATASET_SPECIFIC_FILE, show_col_types = FALSE)$gene

# ---------------------------------------------------------
# Helper functions
# ---------------------------------------------------------
load_seurat <- function(path) {
  if (!file.exists(path)) stop("Cannot find RDS: ", path)
  message("Loading ", path, " ...")
  obj <- readRDS(path)
  lay <- tryCatch(SeuratObject::Layers(obj[["RNA"]]), error = function(e) character())
  if (any(grepl("^(counts|data)\\.", lay))) obj[["RNA"]] <- SeuratObject::JoinLayers(obj[["RNA"]])
  Seurat::DefaultAssay(obj) <- "RNA"
  message("Loaded: ", ncol(obj), " cells; ", nrow(obj), " genes")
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
  group_col   <- pick_col(md, c("group", "Group", "condition", "Condition", "PD_flag", "disease", "Disease"), label = "group column")
  dataset_col <- pick_col(md, c("orig.ident", "dataset", "Dataset", "orig.ident2", "GSE", "study", "Study"), label = "dataset column")
  celltype_col <- pick_col(md, c("celltype", "cell_type", "CellType", "manual_annotation", "manual_annotation_manual", "seurat_clusters"), label = "cell-type column")
  message("[prepare_metadata] group = ", group_col, "; dataset = ", dataset_col, "; celltype = ", celltype_col)
  obj$rev_group    <- standardize_group(md[[group_col]])
  obj$rev_dataset  <- as.character(md[[dataset_col]])
  obj$rev_celltype <- as.character(md[[celltype_col]])
  print(table(obj$rev_dataset, obj$rev_group, useNA = "ifany"))
  obj
}

filter_candidate_genes <- function(deg_table, n_candidate = N_CANDIDATE) {
  df <- deg_table
  df$gene <- rownames(df)
  df <- df %>% dplyr::filter(!is.na(p_val_adj), p_val_adj < 0.05)
  lnc_exclude <- grep("^(SNHG|LINC)", df$gene, value = TRUE)
  excluded <- unique(c(BASE_EXCLUDE, lnc_exclude, MANUAL_EXTRA, DATASET_SPECIFIC_EXCLUDE))
  df <- df %>%
    dplyr::filter(!gene %in% excluded) %>%
    dplyr::filter(!grepl(PREFIX_PATTERN, gene, ignore.case = TRUE))
  ent <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = df$gene, column = "ENTREZID",
                               keytype = "SYMBOL", multiVals = "first")
  df$Entrez <- unname(ent[df$gene])
  df <- df %>% dplyr::filter(!is.na(Entrez)) %>% dplyr::distinct(Entrez, .keep_all = TRUE) %>%
    dplyr::arrange(p_val_adj)
  head(df$gene, n_candidate)
}

safe_get_expr <- function(obj, genes, assay = "RNA") {
  genes <- intersect(genes, rownames(obj))
  if (length(genes) == 0) stop("No requested genes found in object")
  Seurat::GetAssayData(obj, assay = assay, layer = "data")[genes, , drop = FALSE]
}

save_table <- function(x, filename) {
  path <- file.path(OUT_DIR_R2, filename)
  readr::write_csv(as.data.frame(x), path)
  message("Saved: ", path)
  invisible(path)
}

save_fig <- function(p, stem, width = 6, height = 5) {
  ggplot2::ggsave(file.path(FIG_DIR_R2, paste0(stem, ".svg")), p, width = width, height = height,
                  device = svglite::svglite, bg = "white")
  ggplot2::ggsave(file.path(FIG_DIR_R2, paste0(stem, ".png")), p, width = width, height = height,
                  dpi = 300, bg = "white")
  message("Saved figure: ", stem)
}

# Cliff's delta (x = PD, y = Control)
cliffs_delta <- function(x, y) {
  w <- suppressWarnings(wilcox.test(x, y))
  n1 <- as.numeric(length(x)); n2 <- as.numeric(length(y))
  list(p = w$p.value, d = 2 * (unname(w$statistic) / (n1 * n2)) - 1)
}

module_score_one_by_one <- function(obj, modules, prefix = "mod", assay = "RNA", seed = SEED, ctrl = 100) {
  set.seed(seed)
  out_cols <- c()
  for (nm in names(modules)) {
    genes <- intersect(modules[[nm]], rownames(obj))
    if (length(genes) < 2) { warning("Skipping module ", nm, ": fewer than 2 genes found"); next }
    col_prefix <- paste0(prefix, "_", make.names(nm), "_")
    old_cols <- colnames(obj@meta.data)
    obj <- Seurat::AddModuleScore(obj, features = list(genes), name = col_prefix,
                                  assay = assay, ctrl = ctrl, seed = seed, search = FALSE)
    new_col <- setdiff(colnames(obj@meta.data), old_cols)
    final_col <- paste0(prefix, "_", make.names(nm))
    colnames(obj@meta.data)[colnames(obj@meta.data) == new_col] <- final_col
    out_cols <- c(out_cols, final_col)
  }
  attr(obj, "module_score_columns") <- out_cols
  obj
}

resolve_gse16134_file <- function() {
  if (!file.exists(GSE16134_SERIES_FILE)) stop("GSE16134 series matrix not found: ", GSE16134_SERIES_FILE)
  GSE16134_SERIES_FILE
}

auc_fixed <- function(labels, score) {
  # higher score = PD; ROC direction fixed
  as.numeric(pROC::auc(pROC::roc(response = labels, predictor = score,
                                 levels = c("Control", "PD"), direction = "<", quiet = TRUE)))
}

cluster_boot_auc <- function(labels, score, cluster, n_boot = N_BOOT, seed = SEED) {
  set.seed(seed)
  ids <- unique(cluster)
  idx_by_id <- split(seq_along(cluster), cluster)
  vals <- replicate(n_boot, {
    pick <- sample(ids, length(ids), replace = TRUE)
    ii <- unlist(idx_by_id[as.character(pick)], use.names = FALSE)
    lab <- droplevels(labels[ii])
    if (length(levels(lab)) < 2) NA_real_ else auc_fixed(factor(lab, levels = c("Control", "PD")), score[ii])
  })
  vals <- vals[!is.na(vals)]
  c(ci_low = unname(quantile(vals, 0.025)), ci_high = unname(quantile(vals, 0.975)), n_valid = length(vals))
}
