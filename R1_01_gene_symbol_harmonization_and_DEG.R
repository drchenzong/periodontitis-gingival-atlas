############################################################
# R1_01_gene_symbol_harmonization_and_DEG.R
#
# Part 1. Gene-symbol harmonization of the integrated object and the four
#         lineage objects. Rows that represent the same gene under an old and a
#         current HGNC symbol (for example SEPT7 and SEPTIN7, AES and TLE5,
#         SELK and SELENOK) are merged by summing counts, and the merged matrix
#         is renormalized (LogNormalize, scale factor 10,000). Metadata, cell
#         annotations and embeddings are carried over unchanged. Genes whose
#         detection is confined to one source dataset within a condition are
#         flagged; they are excluded from DEG-based feature selection and from
#         display lists, but are not deleted.
# Part 2. PD vs Control differential expression per cell type (Supplementary
#         Figure S1) and on all cells (Figure 1L gene list).
############################################################
source("R1_00_config.R")

# ==========================================================================
# Part 1. Gene-symbol harmonization
# ==========================================================================

FILES <- c("Integrated_Combined_Control_PD_Final.rds",
           "Integrated_Tcell_reclustered_manual_annotated.rds",
           "Integrated_Epi_reclustered_manual_annotated.rds",
           "Integrated_B_reclustered_manual_annotated.rds",
           "Integrated_Mono_reclustered_manual_annotated.rds")

# Symbol map, built once from the integrated object
current_symbols <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "SYMBOL")
build_symbol_map <- function(genes) {
  is_current <- genes %in% current_symbols
  at <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,
                                               keys = genes[!is_current],
                                               keytype = "ALIAS", columns = "SYMBOL"))
  at <- at[!is.na(at$SYMBOL), ]
  au <- at %>%
    dplyr::group_by(ALIAS) %>%
    dplyr::filter(dplyr::n_distinct(SYMBOL) == 1) %>%
    dplyr::ungroup() %>%
    dplyr::distinct(ALIAS, SYMBOL)
  m <- stats::setNames(genes, genes)
  m[au$ALIAS] <- au$SYMBOL
  # only collapse when the target symbol really has two or more rows; otherwise keep the row name
  dup <- names(which(table(m) >= 2))
  m[!(m %in% dup)] <- names(m)[!(m %in% dup)]
  m
}

# Harmonize one Seurat object
harmonize_object <- function(so, symbol_map) {
  lay <- tryCatch(SeuratObject::Layers(so[["RNA"]]), error = function(e) character())
  if (any(grepl("^(counts|data)\\.", lay))) so[["RNA"]] <- SeuratObject::JoinLayers(so[["RNA"]])
  counts <- Seurat::GetAssayData(so, assay = "RNA", layer = "counts")
  genes <- rownames(counts)
  target <- unname(symbol_map[genes])
  target[is.na(target)] <- genes[is.na(target)]
  f <- factor(target)
  collapse_mat <- Matrix::sparseMatrix(i = as.integer(f), j = seq_along(genes), x = 1,
                                       dims = c(nlevels(f), length(genes)),
                                       dimnames = list(levels(f), genes))
  new_counts <- collapse_mat %*% counts
  new_counts <- methods::as(new_counts, "CsparseMatrix")
  md <- so@meta.data
  so_new <- Seurat::CreateSeuratObject(counts = new_counts, meta.data = md, min.cells = 0, min.features = 0)
  so_new <- Seurat::NormalizeData(so_new, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  for (rd in Seurat::Reductions(so)) {
    so_new[[rd]] <- so[[rd]]
  }
  message("  genes before: ", length(genes), "; after: ", nrow(so_new),
          "; rows collapsed: ", length(genes) - nrow(so_new))
  so_new
}

# Run for the integrated object first, then the lineage objects
first <- readRDS(file.path(DATA_DIR, FILES[1]))
symbol_map <- build_symbol_map(rownames(first))
map_tab <- tibble::tibble(original_row = names(symbol_map), harmonized_symbol = unname(symbol_map)) %>%
  dplyr::filter(original_row != harmonized_symbol)
save_table(map_tab, "symbol_harmonization_map.csv")
message("Rows renamed or merged: ", nrow(map_tab))

for (f in FILES) {
  message("\n=== Harmonizing ", f, " ===")
  so <- if (f == FILES[1]) first else readRDS(file.path(DATA_DIR, f))
  extra <- setdiff(rownames(so), names(symbol_map))
  sm <- c(symbol_map, stats::setNames(extra, extra))
  so_h <- harmonize_object(so, sm)
  out_path <- file.path(HARMONIZED_DIR, f)
  saveRDS(so_h, out_path)
  message("  saved: ", out_path)
  if (f == FILES[1]) {
    harmonized_integrated <- so_h
    first <- NULL   # release the original integrated object from memory
  }
  so <- NULL
  so_h <- NULL
}

# Flag dataset-confined genes in the harmonized integrated object
so <- harmonized_integrated
dg <- paste0(as.character(so$orig.ident), "_", as.character(so$group))
cnt <- Seurat::GetAssayData(so, assay = "RNA", layer = "counts")
groups_ok <- names(which(table(dg) >= 500))
det <- sapply(groups_ok, function(g) Matrix::rowMeans(cnt[, dg == g, drop = FALSE] > 0) * 100)
flag_one_condition <- function(cols) {
  if (length(cols) < 2) return(character(0))
  x <- det[, cols, drop = FALSE]
  top <- apply(x, 1, max)
  second <- apply(x, 1, function(v) sort(v, decreasing = TRUE)[2])
  rownames(x)[top >= 10 & top >= 5 * pmax(second, 0.01)]
}
flag_ctrl <- flag_one_condition(grep("_Control$", groups_ok, value = TRUE))
flag_pd   <- flag_one_condition(grep("_PD$", groups_ok, value = TRUE))
flagged <- sort(unique(c(flag_ctrl, flag_pd)))
flag_tab <- tibble::tibble(gene = flagged) %>%
  dplyr::bind_cols(tibble::as_tibble(det[flagged, , drop = FALSE]))
save_table(flag_tab, "dataset_specific_genes_flagged.csv")
message("\nDataset-confined genes flagged: ", length(flagged))
harmonized_integrated <- NULL
so <- NULL
DATASET_SPECIFIC_EXCLUDE <- flagged

# ==========================================================================
# Part 2. Differential expression on the harmonized object
# ==========================================================================

obj <- load_integrated_object()
obj <- prepare_metadata(obj)

MIN_CELLS_PER_GROUP <- 20
flagged <- DATASET_SPECIFIC_EXCLUDE
message("Dataset-confined genes excluded from display lists: ", length(flagged))

# Cell types with enough cells in both groups
tab <- table(obj$rev_celltype, obj$rev_group)
cts <- rownames(tab)[tab[, "Control"] >= MIN_CELLS_PER_GROUP & tab[, "PD"] >= MIN_CELLS_PER_GROUP]
message("Cell types tested: ", length(cts), " of ", nrow(tab))
print(tab[cts, , drop = FALSE])

# Differential expression per cell type, cached one by one
deg_list <- list()
for (ct in cts) {
  cache_file <- file.path(CACHE_DIR, paste0("celltype_DEG_", make.names(ct), ".rds"))
  if (file.exists(cache_file)) {
    message("Using cached DEG for ", ct)
    deg_list[[ct]] <- readRDS(cache_file)
    next
  }
  message("\n=== FindMarkers for ", ct, " ===")
  cells_ct <- colnames(obj)[as.character(obj$rev_celltype) == ct]
  sub <- subset(obj, cells = cells_ct)
  Seurat::Idents(sub) <- sub$rev_group
  deg <- Seurat::FindMarkers(sub, ident.1 = "PD", ident.2 = "Control",
                             test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0.25)
  deg$gene <- rownames(deg)
  deg$cell_type <- ct
  saveRDS(deg, cache_file)
  deg_list[[ct]] <- deg
  sub <- NULL
}

all_deg <- dplyr::bind_rows(deg_list) %>%
  dplyr::mutate(is_dataset_confined = gene %in% flagged) %>%
  dplyr::filter(!is.na(p_val_adj)) %>%
  dplyr::arrange(cell_type, p_val_adj)
save_table(all_deg, "DEG_by_celltype_all.csv")

sig_deg <- all_deg %>% dplyr::filter(p_val_adj < 0.05)
save_table(sig_deg, "DEG_by_celltype_significant.csv")

# Inset tables for Supplementary Figure S1, three up and three down per cell type
inset <- sig_deg %>%
  dplyr::filter(!is_dataset_confined) %>%
  dplyr::group_by(cell_type) %>%
  dplyr::group_modify(~{
    up <- .x %>% dplyr::filter(avg_log2FC > 0) %>% dplyr::arrange(p_val_adj) %>% dplyr::slice_head(n = 3)
    dn <- .x %>% dplyr::filter(avg_log2FC < 0) %>% dplyr::arrange(p_val_adj) %>% dplyr::slice_head(n = 3)
    dplyr::bind_rows(dplyr::mutate(up, panel = "up"), dplyr::mutate(dn, panel = "down"))
  }) %>%
  dplyr::ungroup() %>%
  dplyr::select(cell_type, panel, gene, avg_log2FC, pct.1, pct.2, p_val, p_val_adj)
save_table(inset, "volcano_inset_top3_by_celltype.csv")

# Global PD vs Control DEG on all cells; top 50 genes for the Figure 1L dot plot
global_cache <- file.path(CACHE_DIR, "global_DEG_all_cells.rds")
if (file.exists(global_cache)) {
  global_deg <- readRDS(global_cache)
} else {
  Seurat::Idents(obj) <- obj$rev_group
  global_deg <- Seurat::FindMarkers(obj, ident.1 = "PD", ident.2 = "Control",
                                    test.use = "wilcox", min.pct = 0.1, logfc.threshold = 0.25)
  saveRDS(global_deg, global_cache)
}
top50 <- filter_candidate_genes(global_deg, n_candidate = 50)
global_tab <- global_deg %>%
  tibble::rownames_to_column("gene") %>%
  dplyr::filter(gene %in% top50) %>%
  dplyr::arrange(p_val_adj) %>%
  dplyr::mutate(rank = dplyr::row_number())
save_table(global_tab, "global_top50_genes.csv")
