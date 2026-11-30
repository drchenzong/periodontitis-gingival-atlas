############################################################
# R2_02_sensitivity_excluding_GSE207502.R
#
# gse207502 contains gingiva collected after scaling and root planing. Key
# atlas results are recomputed without it, and the PD vs Control direction is
# compared with the full atlas (Supplementary Table S2).
#   Part 1. Cell-type composition, Figure 1I modules, Figure 1J genes,
#           epithelial modules, key genes and the Figure 1L top-50 DEGs.
#           Existing annotation; expression statistics use log-normalized RNA
#           data, which do not depend on the Harmony embedding.
#   Part 2. CellChat. The original CellChat analysis used the non-harmonized
#           integrated object, so the same object is used here. Control cells
#           contain no gse207502, so only the PD network changes. All three
#           networks (Control, PD, PD without gse207502) are recomputed with one
#           pipeline (CellChatDB.human, the same cell abbreviations and
#           filterCommunication(min.cells = 5)).
############################################################
source("R2_00_config.R")

# ==========================================================================
# Part 1. Composition and expression
# ==========================================================================

obj <- load_seurat(HARMONIZED_RDS)
obj <- prepare_metadata(obj)
in_excl <- obj$rev_dataset != EXCLUDED_DS
message("Cells removed (gse207502): ", sum(!in_excl), "; remaining: ", sum(in_excl))

compare_two <- function(v, grp, keep) {
  out <- lapply(list(full = rep(TRUE, length(v)), excl_gse207502 = keep), function(k) {
    x <- v[k & grp == "PD"]; y <- v[k & grp == "Control"]
    cd <- cliffs_delta(x, y)
    c(mean_Control = mean(y), mean_PD = mean(x), delta = mean(x) - mean(y), cliffs_delta = cd$d, p = cd$p)
  })
  tibble::tibble(mean_Control_full = out$full["mean_Control"], mean_PD_full = out$full["mean_PD"],
                 delta_full = out$full["delta"], cliffs_full = out$full["cliffs_delta"], p_full = out$full["p"],
                 mean_PD_excl = out$excl_gse207502["mean_PD"],
                 delta_excl = out$excl_gse207502["delta"], cliffs_excl = out$excl_gse207502["cliffs_delta"],
                 p_excl = out$excl_gse207502["p"])
}

direction_flag <- function(df) {
  df %>% dplyr::mutate(direction_full = sign(delta_full), direction_excl = sign(delta_excl),
                       direction_preserved = direction_full == direction_excl)
}

grp <- obj$rev_group

# ---------------------------------------------------------
# 1. Composition
# ---------------------------------------------------------
comp_one <- function(keep) {
  tibble::tibble(ct = obj$rev_celltype[keep], g = as.character(grp[keep])) %>%
    dplyr::count(g, ct) %>% dplyr::group_by(g) %>% dplyr::mutate(prop = n / sum(n)) %>% dplyr::ungroup() %>%
    tidyr::pivot_wider(id_cols = ct, names_from = g, values_from = c(n, prop), values_fill = 0)
}
c_full <- comp_one(rep(TRUE, ncol(obj))); c_excl <- comp_one(in_excl)
comp <- dplyr::full_join(c_full, c_excl, by = "ct", suffix = c("_full", "_excl")) %>%
  dplyr::mutate(log2_ratio_full = log2((prop_PD_full + 1e-4) / (prop_Control_full + 1e-4)),
                log2_ratio_excl = log2((prop_PD_excl + 1e-4) / (prop_Control_excl + 1e-4)),
                direction_preserved = sign(log2_ratio_full) == sign(log2_ratio_excl)) %>%
  dplyr::rename(cell_type = ct)
save_table(comp, "excl_GSE207502_part1_composition_full_vs_excl.csv")

# ---------------------------------------------------------
# 2. Figure 1I modules and Figure 1J genes
# ---------------------------------------------------------
mt_genes <- grep("^MT-", rownames(obj), value = TRUE)
mt_top <- head(mt_genes[order(Matrix::rowMeans(safe_get_expr(obj, mt_genes)), decreasing = TRUE)], 10)
modules_1i <- list(
  Glycolytic = c("HK1", "HK2", "PFKL", "ALDOA", "GAPDH", "PGK1", "ENO1", "PKM"),
  TCA = c("CS", "ACLY", "IDH3A", "OGDH", "SUCLG1", "SDHA"),
  Mitochondrial = mt_top,
  ECM = c("MMP2", "MMP9", "COL1A1", "FN1", "ITGB1")
)
obj <- module_score_one_by_one(obj, modules_1i, prefix = "m1i", ctrl = 100, seed = SEED)
cols_1i <- attr(obj, "module_score_columns")
part2a <- purrr::map_dfr(cols_1i, function(cl) compare_two(obj@meta.data[[cl]], grp, in_excl) %>%
                           dplyr::mutate(feature = sub("^m1i_", "", cl), analysis = "Fig1I_module"))
genes_1j <- intersect(c("GPX4", "IL1B", "BAX", "GSDMD", "CASP8", "CASP1", "ACSL4", "BCL2", "CASP3", "SLC7A11"), rownames(obj))
e1j <- safe_get_expr(obj, genes_1j)
part2b <- purrr::map_dfr(genes_1j, function(g) compare_two(as.numeric(e1j[g, ]), grp, in_excl) %>%
                           dplyr::mutate(feature = g, analysis = "Fig1J_gene"))

# ---------------------------------------------------------
# 3. Epithelial modules (epithelial cells only)
# ---------------------------------------------------------
epi_cells <- colnames(obj)[grepl("epi|epithelial|BasEpi|MucEpi|BarEpi", obj$rev_celltype, ignore.case = TRUE)]
epi <- subset(obj, cells = epi_cells)
modules_epi <- list(
  tight_junction = c("CLDN1","CLDN4","CLDN7","OCLN","TJP1","TJP2","TJP3","JAM1","F11R"),
  adherens_junction = c("CDH1","CTNNA1","CTNNB1","CTNND1","NECTIN1","NECTIN2","PVRL4"),
  epithelial_barrier = c("KRT14","KRT5","KRT13","KRT4","TACSTD2","SPRR1A","SPRR1B","SPRR2A","SPRR2D","SPRR3","SLPI","ECM1"),
  inflammatory_chemokine = c("CXCL1","CXCL2","CXCL3","CXCL8","CCL2","CCL20","IL1B","IL6","TNF","S100A8","S100A9"),
  bacterial_response = c("TLR2","TLR4","NFKB1","RELA","NOD1","NOD2","CXCL1","CCL20","S100A8","S100A9","DEFB1","DEFB4A"),
  epithelial_differentiation = c("KRT1","KRT10","KRT13","IVL","LOR","FLG","SPRR1A","SPRR1B","SPRR2A","TGM1","TACSTD2")
)
epi <- module_score_one_by_one(epi, modules_epi, prefix = "epi_mod", ctrl = 100, seed = SEED)
cols_epi <- attr(epi, "module_score_columns")
epi_keep <- epi$rev_dataset != EXCLUDED_DS
part3 <- purrr::map_dfr(cols_epi, function(cl) compare_two(epi@meta.data[[cl]], epi$rev_group, epi_keep) %>%
                          dplyr::mutate(feature = sub("^epi_mod_", "", cl), analysis = "epithelial_module"))
epi_genes <- intersect(c("CLDN4", "TACSTD2", "CXCL1", "CCL20", "KRT14"), rownames(epi))
e_epi <- safe_get_expr(epi, epi_genes)
part3b <- purrr::map_dfr(epi_genes, function(g) compare_two(as.numeric(e_epi[g, ]), epi$rev_group, epi_keep) %>%
                           dplyr::mutate(feature = g, analysis = "epithelial_key_gene"))

# ---------------------------------------------------------
# 4. Key metabolic and cell-death genes (whole object)
# ---------------------------------------------------------
key_genes <- intersect(c("GPX4","ACSL4","SLC7A11","IL1B","GSDMD","CASP1","HK2","PFKFB3","IDH3A","SDHA","NDUFA9","COX5B"), rownames(obj))
ek <- safe_get_expr(obj, key_genes)
part4 <- purrr::map_dfr(key_genes, function(g) compare_two(as.numeric(ek[g, ]), grp, in_excl) %>%
                          dplyr::mutate(feature = g, analysis = "key_gene"))

expr_summary <- dplyr::bind_rows(part2a, part2b, part3, part3b, part4) %>% direction_flag() %>%
  dplyr::select(analysis, feature, dplyr::everything())
save_table(expr_summary, "excl_GSE207502_part2to4_expression_full_vs_excl.csv")

# ---------------------------------------------------------
# 5. Global top-50 DEGs (Figure 1L): direction after exclusion
# ---------------------------------------------------------
top50 <- readr::read_csv(TOP50_FILE, show_col_types = FALSE)
gene_col <- intersect(c("gene", "Gene", "...1", "X1"), colnames(top50))[1]
fc_col <- intersect(c("avg_log2FC", "log2FC"), colnames(top50))[1]
deg_file <- file.path(CACHE_DIR_R2, "DEG_top50_excl_gse207502.rds")
if (file.exists(deg_file)) {
  deg_ex <- readRDS(deg_file)
} else {
  o_ex <- subset(obj, cells = colnames(obj)[in_excl])
  Seurat::Idents(o_ex) <- o_ex$rev_group
  deg_ex <- Seurat::FindMarkers(o_ex, ident.1 = "PD", ident.2 = "Control", features = intersect(top50[[gene_col]], rownames(o_ex)),
                                test.use = "wilcox", min.pct = 0, logfc.threshold = 0)
  saveRDS(deg_ex, deg_file)
}
deg_ex$gene <- rownames(deg_ex)
part5 <- tibble::tibble(gene = top50[[gene_col]], log2FC_full = top50[[fc_col]]) %>%
  dplyr::left_join(deg_ex %>% dplyr::select(gene, log2FC_excl = avg_log2FC, p_adj_excl = p_val_adj), by = "gene") %>%
  dplyr::mutate(direction_preserved = sign(log2FC_full) == sign(log2FC_excl))
save_table(part5, "excl_GSE207502_part5_top50_DEG_direction_excl.csv")

# ---------------------------------------------------------
# Summary
# ---------------------------------------------------------
summ <- dplyr::bind_rows(
  tibble::tibble(analysis = "composition_all_cell_types", n = nrow(comp), n_preserved = sum(comp$direction_preserved, na.rm = TRUE)),
  expr_summary %>% dplyr::group_by(analysis) %>% dplyr::summarise(n = dplyr::n(), n_preserved = sum(direction_preserved), .groups = "drop"),
  tibble::tibble(analysis = "global_top50_DEG", n = sum(!is.na(part5$direction_preserved)), n_preserved = sum(part5$direction_preserved, na.rm = TRUE))
) %>% dplyr::mutate(pct_preserved = round(100 * n_preserved / n, 1))
save_table(summ, "excl_GSE207502_summary_direction_preserved.csv")
print(summ)
obj <- NULL
epi <- NULL

# ==========================================================================
# Part 2. CellChat
# ==========================================================================

suppressPackageStartupMessages(library(CellChat))
options(future.globals.maxSize = 8 * 1024^3)
future::plan("sequential")  # same as the original Integrated_5 CellChat script
step_msg <- function(tag, what) message(format(Sys.time(), "%H:%M:%S"), "  [", tag, "] ", what)

# ---------------------------------------------------------
# 1. Load original object and define the three cell sets
# ---------------------------------------------------------
seu <- load_seurat(ORIGINAL_RDS)
meta <- seu@meta.data
cell_abbrev <- c(
  "Barrier_epithelial_cell" = "BarEpi", "Basal_epithelial_cell" = "BasEpi", "Cytotoxic_T_cell" = "CTL",
  "Dendritic_cell" = "DC", "Gingival_fibroblast" = "GingFib", "Helper_T_cell" = "Th",
  "Inflammatory_fibroblast" = "InfFib", "Lymphatic_endothelial_cell" = "LEC", "Macrophage" = "Macro",
  "Mast_cell" = "MC", "Melanocyte" = "MelC", "Memory_B_cell" = "MemB", "Merkel_cell" = "MerC",
  "Monocyte" = "Mono", "Mucosal_epithelial_cell" = "MucEpi", "Myofibroblast" = "MyoFib",
  "Natural_killer_cell" = "NK", "Neutrophil" = "Neut", "Plasma_cell" = "PC",
  "Regulatory_T_cell" = "Treg", "Vascular_endothelial_cell" = "VEC")
ct <- as.character(meta$celltype)
meta$idents_abbrev <- ifelse(ct %in% names(cell_abbrev), unname(cell_abbrev[ct]), ct)
data.input <- Seurat::GetAssayData(seu, assay = "RNA", layer = "data")

sets <- list(
  Control = rownames(meta)[meta$group == "Control"],
  PD_full = rownames(meta)[meta$group == "PD"],
  PD_excl_gse207502 = rownames(meta)[meta$group == "PD" & meta$orig.ident != EXCLUDED_DS]
)
print(sapply(sets, length))

# ---------------------------------------------------------
# 2. Identical CellChat pipeline for each set (cached)
# ---------------------------------------------------------
run_cellchat <- function(cells, tag) {
  f <- file.path(CACHE_DIR_R2, paste0("cellchat_", tag, ".rds"))
  if (file.exists(f)) { message("Using cached: ", f); return(readRDS(f)) }
  m <- droplevels(meta[cells, , drop = FALSE])
  step_msg(tag, paste0("createCellChat (", length(cells), " cells)"))
  cc <- createCellChat(object = data.input[, cells], meta = m, group.by = "idents_abbrev")
  cc@DB <- CellChatDB.human
  step_msg(tag, "subsetData");                     cc <- subsetData(cc)
  step_msg(tag, "identifyOverExpressedGenes");     cc <- identifyOverExpressedGenes(cc)
  step_msg(tag, "identifyOverExpressedInteractions"); cc <- identifyOverExpressedInteractions(cc)
  step_msg(tag, "computeCommunProb (slowest step)"); cc <- computeCommunProb(cc)
  step_msg(tag, "filterCommunication");            cc <- filterCommunication(cc, min.cells = 5)
  step_msg(tag, "computeCommunProbPathway");       cc <- computeCommunProbPathway(cc)
  step_msg(tag, "aggregateNet");                   cc <- aggregateNet(cc)
  step_msg(tag, "netAnalysis_computeCentrality");  cc <- netAnalysis_computeCentrality(cc)
  step_msg(tag, "saving")
  saveRDS(cc, f)
  message("Saved: ", f)
  cc
}
cc <- purrr::imap(sets, run_cellchat)

# ---------------------------------------------------------
# 3. Pathway information flow and direction comparison
# ---------------------------------------------------------
flow <- function(x) {
  p <- x@netP$prob
  tibble::tibble(pathway = dimnames(p)[[3]], flow = apply(p, 3, sum))
}
fl <- purrr::imap(cc, ~flow(.x) %>% dplyr::rename(!!.y := flow)) %>%
  purrr::reduce(dplyr::full_join, by = "pathway") %>%
  dplyr::mutate(dplyr::across(-pathway, ~tidyr::replace_na(.x, 0)),
                log2_PD_full_vs_Control = log2((PD_full + 1e-6) / (Control + 1e-6)),
                log2_PD_excl_vs_Control = log2((PD_excl_gse207502 + 1e-6) / (Control + 1e-6)),
                direction_preserved = sign(log2_PD_full_vs_Control) == sign(log2_PD_excl_vs_Control),
                highlighted_pathway = pathway %in% CC_HIGHLIGHTED_PATHWAYS) %>%
  dplyr::arrange(dplyr::desc(highlighted_pathway), dplyr::desc(abs(log2_PD_full_vs_Control)))
save_table(fl, "CellChat_excl_GSE207502_pathway_flow_full_vs_excl.csv")

net_tot <- purrr::imap_dfr(cc, ~tibble::tibble(set = .y, n_interactions = sum(.x@net$count),
                                               total_weight = sum(.x@net$weight)))
save_table(net_tot, "CellChat_excl_GSE207502_total_network.csv")

summ <- tibble::tibble(
  n_pathways = nrow(fl),
  n_direction_preserved = sum(fl$direction_preserved),
  selected_pathways_preserved = paste0(sum(fl$direction_preserved[fl$highlighted_pathway]), " of ",
                                       sum(fl$highlighted_pathway)))
save_table(summ, "CellChat_excl_GSE207502_summary.csv")
print(net_tot); print(summ)

# ---------------------------------------------------------
# 3b. Sender and receiver roles
#   (a) Net gain of total outgoing weight (PD - Control) per cell type
#   (b) Outgoing signal by pathway: fibroblasts for COLLAGEN, FN1, LAMININ;
#       myeloid and endothelial cells for MIF, CXCL, MK
#   (c) Incoming signal by pathway: T/NK and vascular cells for CXCL, VEGF, ANGPTL
# ---------------------------------------------------------
role_vec <- function(x, margin, pathway = NULL) {
  if (is.null(pathway)) {
    m <- x@net$weight
  } else {
    if (!pathway %in% dimnames(x@netP$prob)[[3]]) return(setNames(numeric(0), character(0)))
    m <- x@netP$prob[, , pathway]
  }
  if (margin == "out") rowSums(m) else colSums(m)
}
align_roles <- function(margin, pathway = NULL) {
  v <- lapply(cc, role_vec, margin = margin, pathway = pathway)
  cts <- sort(unique(unlist(lapply(v, names))))
  get <- function(x) { y <- setNames(rep(0, length(cts)), cts); y[names(x)] <- x; y }
  tibble::tibble(cell_type = cts, Control = get(v$Control), PD_full = get(v$PD_full),
                 PD_excl_gse207502 = get(v$PD_excl_gse207502)) %>%
    dplyr::mutate(delta_full = PD_full - Control, delta_excl = PD_excl_gse207502 - Control,
                  direction_preserved = sign(delta_full) == sign(delta_excl),
                  rank_delta_full = rank(-delta_full, ties.method = "min"),
                  rank_delta_excl = rank(-delta_excl, ties.method = "min"))
}

# (a) total outgoing
out_total <- align_roles("out")
save_table(out_total, "CellChat_excl_GSE207502_outgoing_total_by_celltype.csv")
top3_full <- head(out_total$cell_type[order(-out_total$delta_full)], 3)
top3_excl <- head(out_total$cell_type[order(-out_total$delta_excl)], 3)

# (b) and (c) pathway-specific roles
role_rows <- list()
for (pw in names(CC_OUTGOING_CHECK)) {
  grp_cells <- if (CC_OUTGOING_CHECK[[pw]] == "fibroblast") CC_FIBROBLAST else CC_MYELOID_ENDO
  tb <- align_roles("out", pw) %>% dplyr::mutate(pathway = pw, role = "outgoing", expected_group = cell_type %in% grp_cells)
  role_rows[[paste0("out_", pw)]] <- tb
}
for (pw in CC_INCOMING_CHECK) {
  tb <- align_roles("in", pw) %>% dplyr::mutate(pathway = pw, role = "incoming", expected_group = cell_type %in% CC_TNK_VASC)
  role_rows[[paste0("in_", pw)]] <- tb
}
roles <- dplyr::bind_rows(role_rows) %>% dplyr::select(pathway, role, cell_type, expected_group, dplyr::everything())
save_table(roles, "CellChat_excl_GSE207502_pathway_roles_by_celltype.csv")

role_summary <- roles %>%
  dplyr::group_by(pathway, role) %>%
  dplyr::summarise(
    present_in_all_networks = all(c(sum(Control), sum(PD_full), sum(PD_excl_gse207502)) > 0),
    expected_group_share_of_gain_full = sum(pmax(delta_full[expected_group], 0)) / max(sum(pmax(delta_full, 0)), 1e-12),
    expected_group_share_of_gain_excl = sum(pmax(delta_excl[expected_group], 0)) / max(sum(pmax(delta_excl, 0)), 1e-12),
    top_cell_full = cell_type[which.max(delta_full)],
    top_cell_excl = cell_type[which.max(delta_excl)],
    expected_group_direction_preserved = paste0(sum(direction_preserved[expected_group]), " of ", sum(expected_group)),
    .groups = "drop") %>%
  dplyr::bind_rows(tibble::tibble(
    pathway = "ALL", role = "outgoing_total",
    top_cell_full = paste(top3_full, collapse = ";"), top_cell_excl = paste(top3_excl, collapse = ";"),
    expected_group_share_of_gain_full = sum(pmax(out_total$delta_full[out_total$cell_type %in% CC_FIBROBLAST], 0)) / sum(pmax(out_total$delta_full, 0)),
    expected_group_share_of_gain_excl = sum(pmax(out_total$delta_excl[out_total$cell_type %in% CC_FIBROBLAST], 0)) / sum(pmax(out_total$delta_excl, 0)),
    expected_group_direction_preserved = paste0(sum(out_total$direction_preserved[out_total$cell_type %in% CC_FIBROBLAST]), " of ", sum(out_total$cell_type %in% CC_FIBROBLAST))))
save_table(role_summary, "CellChat_excl_GSE207502_role_summary.csv")
message("Top-3 outgoing gain, full: ", paste(top3_full, collapse = ", "), " | excluding gse207502: ", paste(top3_excl, collapse = ", "))
print(role_summary)

# ---------------------------------------------------------
# 4. Agreement with the original CellChat objects, if available
# ---------------------------------------------------------
pub_files <- c(Control = "Integrated_cellchat_control_afterComputation.rds",
               PD_full = "Integrated_cellchat_pd_afterComputation.rds")
pub_flow <- purrr::imap(pub_files, function(f, nm) {
  path <- file.path(DATA_DIR, f)
  if (!file.exists(path)) return(NULL)
  flow(readRDS(path)) %>% dplyr::rename(!!paste0(nm, "_published") := flow)
})
pub_flow <- purrr::compact(pub_flow)
if (length(pub_flow) == 2) {
  repro <- purrr::reduce(pub_flow, dplyr::full_join, by = "pathway") %>%
    dplyr::left_join(fl %>% dplyr::select(pathway, Control, PD_full), by = "pathway") %>%
    dplyr::mutate(dplyr::across(-pathway, ~tidyr::replace_na(.x, 0)))
  save_table(repro, "CellChat_excl_GSE207502_reproducibility_vs_published.csv")
  message("Spearman rho, Control rerun vs published: ",
          round(cor(repro$Control, repro$Control_published, method = "spearman"), 3),
          "; PD rerun vs published: ", round(cor(repro$PD_full, repro$PD_full_published, method = "spearman"), 3))
}

future::plan("sequential")
