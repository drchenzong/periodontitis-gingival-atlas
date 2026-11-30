############################################################
# R1_02_composition_epithelium_figure1_lineages.R
#
# Part 1. Cell-type composition within datasets and Mantel-Haenszel tests
#         stratified by dataset (datasets that contain both conditions)
#         (Supplementary Table S3)
# Part 2. Epithelial barrier, junction and inflammation module scores
#         (Supplementary Table S4)
# Part 3. Figure 1I, 1J and 1L
# Part 4. Lineage state composition, module scores and pseudotime by condition
#         for the T-cell, epithelial, B-cell and myeloid lineages
############################################################
source("R1_00_config.R")
if (!file.exists(DATASET_SPECIFIC_FILE)) stop("Run R1_01 first: ", DATASET_SPECIFIC_FILE, " not found")

obj <- load_integrated_object()
obj <- prepare_metadata(obj)

# ==========================================================================
# Part 1. Cell-type composition
# ==========================================================================

md <- obj@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::select(cell, rev_group, rev_dataset, rev_celltype) %>%
  dplyr::filter(!is.na(rev_group), !is.na(rev_dataset), !is.na(rev_celltype))

# Detection matrix by dataset and group (relevant for rare populations such as BarEpi, Treg, MelC, MerC)
detect_mat <- md %>%
  dplyr::count(rev_dataset, rev_group, rev_celltype, name = "n") %>%
  tidyr::complete(rev_dataset, rev_group, rev_celltype, fill = list(n = 0)) %>%
  dplyr::mutate(detected = n > 0)
save_table(detect_mat, "celltype_detection_matrix_by_dataset_group.csv")

# Within-dataset tests with zero-filled 2x2 tables, so that rare cell types are kept
within_results <- purrr::map_dfr(levels(md$rev_dataset), function(ds) {
  d <- md %>% dplyr::filter(rev_dataset == ds)
  if (!all(c("Control", "PD") %in% as.character(unique(d$rev_group)))) {
    return(tibble::tibble(dataset = ds, note = "single_condition_dataset"))
  }
  total_by_group <- table(d$rev_group)
  purrr::map_dfr(levels(md$rev_celltype), function(ct) {
    a <- sum(d$rev_group == "PD" & d$rev_celltype == ct)
    b <- sum(d$rev_group == "PD" & d$rev_celltype != ct)
    c <- sum(d$rev_group == "Control" & d$rev_celltype == ct)
    e <- sum(d$rev_group == "Control" & d$rev_celltype != ct)
    tab <- matrix(c(a,b,c,e), nrow = 2, byrow = TRUE,
                  dimnames = list(group = c("PD", "Control"), status = c("celltype", "other")))
    chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
    prop_pd <- (a + 0.5) / (sum(d$rev_group == "PD") + 1)
    prop_ctrl <- (c + 0.5) / (sum(d$rev_group == "Control") + 1)
    or <- ((a + 0.5) * (e + 0.5)) / ((b + 0.5) * (c + 0.5))
    tibble::tibble(dataset = ds, cell_type = as.character(ct),
                   n_pd = a, n_control = c,
                   prop_pd = prop_pd, prop_control = prop_ctrl,
                   log2_prop_ratio = log2(prop_pd / prop_ctrl),
                   odds_ratio_haldane = or,
                   p_value = chi$p.value,
                   # with zero cells in both groups the Haldane ratio only reflects group
                   # sizes, so it is not used as a direction
                   direction = dplyr::case_when(a + c == 0 ~ "not_detected_in_dataset",
                                                a + c < 20 ~ "too_rare_under_20_cells",
                                                log2_prop_ratio > 0 ~ "PD_enriched",
                                                log2_prop_ratio < 0 ~ "PD_depleted",
                                                TRUE ~ "no_change"),
                   note = "tested_with_zero_fill")
  }) %>%
    dplyr::group_by(dataset) %>%
    dplyr::mutate(p_adj_BH_within_dataset_across_celltypes = p.adjust(p_value, method = "BH")) %>%
    dplyr::ungroup()
})
save_table(within_results, "within_dataset_celltype_composition_tests_zero_filled.csv")

# CMH/Mantel-Haenszel stratified by dataset, only using datasets containing both conditions.
paired_ds <- md %>%
  dplyr::group_by(rev_dataset) %>%
  dplyr::summarise(has_control = any(rev_group == "Control"), has_pd = any(rev_group == "PD"), .groups = "drop") %>%
  dplyr::filter(has_control & has_pd) %>%
  dplyr::pull(rev_dataset) %>% as.character()

cmh_results <- purrr::map_dfr(levels(md$rev_celltype), function(ct) {
  arr_list <- list()
  for (ds in paired_ds) {
    d <- md %>% dplyr::filter(rev_dataset == ds)
    a <- sum(d$rev_group == "PD" & d$rev_celltype == ct)
    b <- sum(d$rev_group == "PD" & d$rev_celltype != ct)
    c <- sum(d$rev_group == "Control" & d$rev_celltype == ct)
    e <- sum(d$rev_group == "Control" & d$rev_celltype != ct)
    arr_list[[ds]] <- matrix(c(a,b,c,e), nrow = 2, byrow = TRUE,
                             dimnames = list(group = c("PD", "Control"), status = c("celltype", "other")))
  }
  if (length(arr_list) < 1) return(NULL)
  arr <- array(unlist(arr_list), dim = c(2,2,length(arr_list)),
               dimnames = list(group = c("PD", "Control"), status = c("celltype", "other"), dataset = names(arr_list)))
  mt <- tryCatch(stats::mantelhaen.test(arr, correct = FALSE), error = function(e) NULL)
  # pooled Haldane OR across paired datasets for direction
  counts <- purrr::map_dfr(names(arr_list), function(ds) {
    tab <- arr_list[[ds]]
    tibble::tibble(a = tab["PD","celltype"], b = tab["PD","other"], c = tab["Control","celltype"], e = tab["Control","other"])
  })
  a <- sum(counts$a); b <- sum(counts$b); c <- sum(counts$c); e <- sum(counts$e)
  or <- ((a + 0.5) * (e + 0.5)) / ((b + 0.5) * (c + 0.5))
  tibble::tibble(cell_type = as.character(ct),
                 paired_datasets_used = paste(paired_ds, collapse = ";"),
                 cmh_p_value = ifelse(is.null(mt), NA_real_, mt$p.value),
                 common_odds_ratio = ifelse(is.null(mt), NA_real_, unname(mt$estimate)),
                 pooled_haldane_or = or,
                 direction = dplyr::case_when(a + c == 0 ~ "not_detected_in_paired_datasets",
                                              a + c < 20 ~ "too_rare_under_20_cells",
                                              or > 1 ~ "PD_enriched",
                                              TRUE ~ "PD_depleted"),
                 n_pd = a, n_control = c)
}) %>%
  dplyr::mutate(cmh_p_adj_BH = p.adjust(cmh_p_value, method = "BH"))
save_table(cmh_results, "CMH_dataset_stratified_composition_tests.csv")

# Directional consistency across paired datasets.
dir_consistency <- within_results %>%
  dplyr::filter(note == "tested_with_zero_fill", dataset %in% paired_ds) %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(n_paired_datasets = dplyr::n(),
                   directions = paste(direction, collapse = ";"),
                   n_PD_enriched = sum(direction == "PD_enriched"),
                   n_PD_depleted = sum(direction == "PD_depleted"),
                   consistent_direction = dplyr::case_when(
                     n_PD_enriched == n_paired_datasets ~ "PD_enriched_all_paired_datasets",
                     n_PD_depleted == n_paired_datasets ~ "PD_depleted_all_paired_datasets",
                     TRUE ~ "dataset_sensitive_or_mixed"),
                   .groups = "drop") %>%
  dplyr::left_join(cmh_results, by = "cell_type")
save_table(dir_consistency, "within_dataset_directional_consistency_summary.csv")

p <- within_results %>%
  dplyr::filter(note == "tested_with_zero_fill") %>%
  ggplot2::ggplot(ggplot2::aes(x = cell_type, y = log2_prop_ratio, fill = dataset)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), color = "black", linewidth = 0.1) +
  ggplot2::coord_flip() +
  ggplot2::labs(x = NULL, y = "log2 proportion ratio: PD / Control", title = "Within-dataset cell-type compositional shifts") +
  BASE_THEME
save_plot(p, "within_dataset_log2_prop_ratio.png", width = 9, height = 8)


# ==========================================================================
# Part 2. Epithelial module scores
# ==========================================================================


# Epithelial cells from the integrated annotation
ct <- as.character(obj$rev_celltype)
epi_cells <- colnames(obj)[grepl("epi|epithelial|BasEpi|MucEpi|BarEpi", ct, ignore.case = TRUE)]
if (length(epi_cells) < 100) {
  warning("Few epithelial cells detected by annotation. Running on full object; inspect rev_celltype names.")
  epi <- obj
} else {
  epi <- subset(obj, cells = epi_cells)
}

modules <- list(
  tight_junction = c("CLDN1","CLDN4","CLDN7","OCLN","TJP1","TJP2","TJP3","JAM1","F11R"),
  adherens_junction = c("CDH1","CTNNA1","CTNNB1","CTNND1","NECTIN1","NECTIN2","PVRL4"),
  epithelial_barrier = c("KRT14","KRT5","KRT13","KRT4","TACSTD2","SPRR1A","SPRR1B","SPRR2A","SPRR2D","SPRR3","SLPI","ECM1"),
  inflammatory_chemokine = c("CXCL1","CXCL2","CXCL3","CXCL8","CCL2","CCL20","IL1B","IL6","TNF","S100A8","S100A9"),
  bacterial_response = c("TLR2","TLR4","NFKB1","RELA","NOD1","NOD2","CXCL1","CCL20","S100A8","S100A9","DEFB1","DEFB4A"),
  epithelial_differentiation = c("KRT1","KRT10","KRT13","IVL","LOR","FLG","SPRR1A","SPRR1B","SPRR2A","TGM1","TACSTD2")
)

epi <- module_score_one_by_one(epi, modules, prefix = "epi_mod", ctrl = 100, seed = 20260918)
score_cols <- attr(epi, "module_score_columns")

# Overall Control vs PD comparisons.
md <- epi@meta.data %>% tibble::rownames_to_column("cell")
module_stats <- purrr::map_dfr(score_cols, ~compare_by_group(md, .x)) %>%
  dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
save_table(module_stats, "epithelial_module_scores_overall.csv")

# Cell-state-aware comparisons when epithelial subtypes are available.
state_stats <- purrr::map_dfr(score_cols, function(sc) {
  md %>%
    dplyr::filter(!is.na(rev_celltype), !is.na(rev_group)) %>%
    dplyr::group_by(rev_celltype) %>%
    dplyr::group_modify(~{
      if (length(unique(.x$rev_group)) < 2 || nrow(.x) < 10) return(tibble::tibble())
      out <- compare_by_group(.x, sc)
      if (is.null(out)) return(tibble::tibble())
      out
    }) %>%
    dplyr::ungroup()
}) %>%
  dplyr::group_by(feature) %>%
  dplyr::mutate(p_adj_BH_within_feature = p.adjust(p_value, method = "BH")) %>%
  dplyr::ungroup()
save_table(state_stats, "epithelial_module_scores_by_celltype.csv")

# Within-dataset comparisons in datasets that contain both conditions
dataset_stats <- purrr::map_dfr(score_cols, function(sc) {
  md %>%
    dplyr::filter(!is.na(rev_dataset), !is.na(rev_group)) %>%
    dplyr::group_by(rev_dataset) %>%
    dplyr::group_modify(~{
      if (length(unique(.x$rev_group)) < 2 || nrow(.x) < 10) return(tibble::tibble())
      out <- compare_by_group(.x, sc)
      if (is.null(out)) return(tibble::tibble())
      out
    }) %>%
    dplyr::ungroup()
}) %>%
  dplyr::group_by(feature) %>%
  dplyr::mutate(p_adj_BH_within_feature = p.adjust(p_value, method = "BH")) %>%
  dplyr::ungroup()
save_table(dataset_stats, "epithelial_module_scores_within_dataset.csv")

# Key epithelial genes
key_genes <- c("CLDN4","TACSTD2","CXCL1","CCL20","CDH1","TJP1","OCLN","S100A8","S100A9","KRT14","SLPI","SPRR2A","SPRR3")
key_genes <- intersect(key_genes, rownames(epi))
expr <- t(as.matrix(safe_get_expr(epi, key_genes))) %>% as.data.frame(check.names = FALSE)
expr$cell <- rownames(expr)
expr$rev_group <- epi$rev_group
expr$rev_celltype <- epi$rev_celltype
expr_long <- expr %>% tidyr::pivot_longer(cols = dplyr::all_of(key_genes), names_to = "gene", values_to = "expr")
key_stats <- expr_long %>%
  dplyr::group_by(gene) %>%
  dplyr::group_modify(~{
    if (length(unique(.x$rev_group)) < 2) return(tibble::tibble())
    w <- suppressWarnings(wilcox.test(expr ~ rev_group, data = .x))
    .x %>%
      dplyr::group_by(rev_group) %>%
      dplyr::summarise(n = dplyr::n(), mean = mean(expr), median = median(expr), pct_expr = mean(expr > 0) * 100, .groups = "drop") %>%
      tidyr::pivot_wider(names_from = rev_group, values_from = c(n, mean, median, pct_expr)) %>%
      dplyr::mutate(p_value = w$p.value)
  }) %>% dplyr::ungroup() %>% dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
save_table(key_stats, "epithelial_key_gene_expression_overall.csv")

# Plot module scores.
plot_df <- md %>% dplyr::select(cell, rev_group, rev_celltype, dplyr::all_of(score_cols)) %>%
  tidyr::pivot_longer(cols = dplyr::all_of(score_cols), names_to = "module", values_to = "score")
p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = rev_group, y = score, fill = rev_group)) +
  ggplot2::geom_violin(scale = "width", trim = TRUE) +
  ggplot2::geom_boxplot(width = 0.12, outlier.shape = NA, color = "black") +
  ggplot2::facet_wrap(~module, scales = "free_y", ncol = 2) +
  ggplot2::scale_fill_manual(values = c(Control = CTRL_COL, PD = PD_COL), drop = FALSE) +
  ggplot2::labs(x = NULL, y = "Module score", title = "Epithelial module-score comparisons") +
  BASE_THEME + ggplot2::theme(legend.position = "none")
save_plot(p, "epithelial_module_scores_violin.png", width = 8, height = 8)


# ==========================================================================
# Part 3. Figure 1I, 1J and 1L
# ==========================================================================

for (p in c("scales", "svglite", "viridisLite")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)

FIG_DIR <- file.path(OUT_DIR, "figures_svg")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- shared settings -------------------------------------------------------
GROUP_FILL <- c(Control = "#D8E7F3", PD = "#F6D9D6")
DIVERGING <- c("#2166AC", "#67A9CF", "#D1E5F0", "#FFFFFF", "#FDDBC7", "#EF8A62", "#B2182B")
TILE_TEXT_SIZE <- 4.2      # tile numbers
AXIS_TEXT_SIZE <- 12       # row and column labels
LEGEND_TEXT_SIZE <- 11
ROW_HEIGHT_IN <- 0.42      # identical row height in both panels
PANEL_WIDTH_IN <- 6.6      # identical width in both panels

BLACK_TEXT <- ggplot2::theme(
  text = ggplot2::element_text(color = "black"),
  axis.text = ggplot2::element_text(color = "black", size = AXIS_TEXT_SIZE),
  legend.text = ggplot2::element_text(color = "black", size = LEGEND_TEXT_SIZE),
  legend.title = ggplot2::element_text(color = "black", size = LEGEND_TEXT_SIZE)
)

save_fig <- function(p, stem, width, height) {
  ggplot2::ggsave(file.path(FIG_DIR, paste0(stem, ".svg")), p, width = width, height = height,
                  device = svglite::svglite, bg = "white")
  ggplot2::ggsave(file.path(FIG_DIR, paste0(stem, ".png")), p, width = width, height = height,
                  dpi = 300, bg = "white")
  message("Saved: ", stem, "  (", width, " x ", height, " in)")
}

cliffs_delta <- function(x_pd, x_ctrl) {
  w <- suppressWarnings(wilcox.test(x_pd, x_ctrl, exact = FALSE))
  n1 <- as.numeric(length(x_pd)); n2 <- as.numeric(length(x_ctrl))
  list(p = w$p.value, d = 2 * (unname(w$statistic) / (n1 * n2)) - 1)
}

# One builder for both panels
build_panel <- function(df, value_digits, col_labels, legend_limit) {
  tiles <- dplyr::bind_rows(
    df %>% dplyr::transmute(row_label, column = col_labels[1], group = "Control",
                            fill_d = NA_real_, text = Control_txt),
    df %>% dplyr::transmute(row_label, column = col_labels[2], group = "PD",
                            fill_d = NA_real_, text = PD_txt),
    df %>% dplyr::transmute(row_label, column = col_labels[3], group = NA_character_,
                            fill_d = cliffs_delta, text = sprintf("%+.2f", cliffs_delta))
  ) %>%
    dplyr::mutate(row_label = factor(row_label, levels = levels(df$row_label)),
                  column = factor(column, levels = col_labels),
                  text_color = ifelse(!is.na(fill_d) & abs(fill_d) > 0.6 * legend_limit,
                                      "white", "black"))

  ggplot2::ggplot(tiles, ggplot2::aes(x = column, y = row_label)) +
    ggplot2::geom_tile(data = dplyr::filter(tiles, !is.na(group)),
                       ggplot2::aes(fill = group), color = "white", linewidth = 0.9) +
    ggplot2::scale_fill_manual(values = GROUP_FILL, guide = "none") +
    ggnewscale_or_fill(tiles, legend_limit) +
    ggplot2::geom_text(ggplot2::aes(label = text, color = text_color),
                       size = TILE_TEXT_SIZE) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = AXIS_TEXT_SIZE) + BLACK_TEXT +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x.top = ggplot2::element_text(size = AXIS_TEXT_SIZE))
}

# Second fill scale for the change column, without extra packages
ggnewscale_or_fill <- function(tiles, legend_limit) {
  d <- dplyr::filter(tiles, !is.na(fill_d))
  cols <- colorRampPalette(DIVERGING)(201)
  idx <- round((d$fill_d + legend_limit) / (2 * legend_limit) * 200) + 1
  idx[idx < 1] <- 1; idx[idx > 201] <- 201
  d$hex <- cols[idx]
  list(
    ggplot2::geom_tile(data = d, ggplot2::aes(x = column, y = row_label),
                       fill = d$hex, color = "white", linewidth = 0.9, inherit.aes = FALSE)
  )
}

is_ctrl <- obj$rev_group == "Control"
is_pd   <- obj$rev_group == "PD"

# ---- Figure 1I -------------------------------------------------------------
mt_genes <- grep("^MT-", rownames(obj), value = TRUE)
mt_top <- head(mt_genes[order(Matrix::rowMeans(safe_get_expr(obj, mt_genes)), decreasing = TRUE)], 10)
modules_1i <- list(
  Glycolytic = c("HK1", "HK2", "PFKL", "ALDOA", "GAPDH", "PGK1", "ENO1", "PKM"),
  TCA = c("CS", "ACLY", "IDH3A", "OGDH", "SUCLG1", "SDHA"),
  Mitochondrial = mt_top,
  ECM = c("MMP2", "MMP9", "COL1A1", "FN1", "ITGB1")
)
obj <- module_score_one_by_one(obj, modules_1i, prefix = "m1i", ctrl = 100, seed = 20260918)
cols_1i <- attr(obj, "module_score_columns")

stat_1i <- dplyr::bind_rows(lapply(cols_1i, function(cl) {
  v <- obj@meta.data[[cl]]
  cd <- cliffs_delta(v[is_pd], v[is_ctrl])
  data.frame(row_label = sub("^m1i_", "", cl), mean_Control = mean(v[is_ctrl]),
             mean_PD = mean(v[is_pd]), p_value = cd$p, cliffs_delta = cd$d,
             stringsAsFactors = FALSE)
})) %>%
  dplyr::mutate(difference = mean_PD - mean_Control,
                p_adj = p.adjust(p_value, method = "BH"),
                Control_txt = sprintf("%.3f", mean_Control),
                PD_txt = sprintf("%.3f", mean_PD)) %>%
  dplyr::arrange(cliffs_delta)
stat_1i$row_label <- factor(stat_1i$row_label, levels = stat_1i$row_label)
save_table(stat_1i, "Fig1I_module_statistics.csv")

# ---- Figure 1J -------------------------------------------------------------
genes_1j <- intersect(c("GPX4", "IL1B", "BAX", "GSDMD", "CASP8", "CASP1",
                        "ACSL4", "BCL2", "CASP3", "SLC7A11"), rownames(obj))
expr_1j <- safe_get_expr(obj, genes_1j)
stat_1j <- dplyr::bind_rows(lapply(genes_1j, function(g) {
  v <- as.numeric(expr_1j[g, ])
  cd <- cliffs_delta(v[is_pd], v[is_ctrl])
  data.frame(row_label = g, mean_Control = mean(v[is_ctrl]), mean_PD = mean(v[is_pd]),
             pct_Control = 100 * mean(v[is_ctrl] > 0), pct_PD = 100 * mean(v[is_pd] > 0),
             p_value = cd$p, cliffs_delta = cd$d, stringsAsFactors = FALSE)
})) %>%
  dplyr::mutate(fold_change = mean_PD / mean_Control,
                log2FC = log2(fold_change),
                p_adj = p.adjust(p_value, method = "BH"),
                Control_txt = sprintf("%.3f", mean_Control),
                PD_txt = sprintf("%.3f", mean_PD)) %>%
  dplyr::arrange(cliffs_delta)
stat_1j$row_label <- factor(stat_1j$row_label, levels = stat_1j$row_label)
save_table(stat_1j, "Fig1J_gene_statistics.csv")

# Shared color limit so the two panels use one scale
lim <- max(abs(c(stat_1i$cliffs_delta, stat_1j$cliffs_delta)))

p_i <- build_panel(stat_1i, 3, c("Control", "PD", "PD vs Control"), lim)
p_j <- build_panel(stat_1j, 3, c("Control", "PD", "PD vs Control"), lim)

save_fig(p_i, "Fig1I_metabolic_ECM_panel", PANEL_WIDTH_IN, 1.0 + ROW_HEIGHT_IN * nrow(stat_1i))
save_fig(p_j, "Fig1J_cell_death_panel", PANEL_WIDTH_IN, 1.0 + ROW_HEIGHT_IN * nrow(stat_1j))

# Color key for the change column
key_df <- data.frame(x = seq(-lim, lim, length.out = 201), y = 1)
p_key <- ggplot2::ggplot(key_df, ggplot2::aes(x = x, y = y, fill = x)) +
  ggplot2::geom_tile() +
  ggplot2::scale_fill_gradientn(colors = DIVERGING, limits = c(-lim, lim), guide = "none") +
  ggplot2::scale_x_continuous(breaks = c(-lim, 0, lim), labels = sprintf("%+.2f", c(-lim, 0, lim))) +
  ggplot2::labs(x = "Effect size (Cliff's delta)", y = NULL) +
  ggplot2::theme_minimal(base_size = AXIS_TEXT_SIZE) + BLACK_TEXT +
  ggplot2::theme(axis.text.y = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),
                 axis.title.x = ggplot2::element_text(size = LEGEND_TEXT_SIZE))
save_fig(p_key, "Fig1IJ_color_key", 3.2, 0.9)

# ---- Figure 1L -------------------------------------------------------------
top50_file <- file.path(OUT_DIR, "global_top50_genes.csv")
top50 <- readr::read_csv(top50_file, show_col_types = FALSE)$gene
top50 <- setdiff(top50, DATASET_SPECIFIC_EXCLUDE)
ct_levels <- rev(sort(unique(as.character(obj$rev_celltype))))
obj$celltype_plot <- factor(as.character(obj$rev_celltype), levels = ct_levels)

p_dot <- Seurat::DotPlot(obj, features = top50, group.by = "celltype_plot", dot.scale = 5) +
  ggplot2::scale_color_gradientn(colors = viridisLite::viridis(100), limits = c(-2, 2),
                                 oob = scales::squish, name = "Scaled expression") +
  ggplot2::labs(x = NULL, y = NULL, size = "Percent expressed") +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(text = ggplot2::element_text(color = "black"),
                 axis.text.y = ggplot2::element_text(color = "black", size = 11),
                 axis.text.x = ggplot2::element_text(color = "black", size = 10,
                                                     angle = 90, hjust = 1, vjust = 0.5),
                 legend.text = ggplot2::element_text(color = "black", size = 10),
                 legend.title = ggplot2::element_text(color = "black", size = 11),
                 panel.grid.major = ggplot2::element_line(linewidth = 0.2))
save_fig(p_dot, "Fig1L_top50_dotplot", 18, 5.2)

# ==========================================================================
# Part 4. Lineage checks
# ==========================================================================

if (!requireNamespace("monocle3", quietly = TRUE)) stop("monocle3 is required for Part 4")
suppressPackageStartupMessages(library(monocle3))

# Set to FALSE to skip Monocle entirely and only produce module and state tables
RUN_TRAJECTORY <- TRUE

# Lineage definitions, as in the Integrated_6 trajectory scripts
LINEAGES <- list(
  T = list(file = "Integrated_Tcell_reclustered_manual_annotated.rds",
           ann = "manual_annotation_manual",
           states = c("Naive_T_cell", "Early_activated_T_cell", "Memory_T_cell",
                      "Effector_T_cell", "Proliferating_T_cell", "Exhausted_T_cell"),
           root = "Naive_T_cell"),
  Epi = list(file = "Integrated_Epi_reclustered_manual_annotated.rds",
             ann = "manual_annotation_manual",
             states = c("Basal_epithelial_cell", "Mucosal_epithelial_cell",
                        "Barrier_epithelial_cell", "Inflammatory_epithelial_cell"),
             root = "Basal_epithelial_cell"),
  B = list(file = "Integrated_B_reclustered_manual_annotated.rds",
           ann = "manual_annotation_B",
           states = c("Naive_B_cell", "Memory_B_cell", "Plasma_cell", "GerminalCenter_B_cell"),
           root = "Memory_B_cell"),
  Mono = list(file = "Integrated_Mono_reclustered_manual_annotated.rds",
              ann = "manual_annotation_mono",
              states = c("Monocyte", "M1_macrophage", "M2_macrophage"),
              root = "Monocyte")
)

LINEAGE_MODULES <- list(
  T = list(
    proteostasis = c("HSPA1A","HSPA1B","HSP90AA1","DNAJB1","HERPUD1","XBP1"),
    cytotoxic = c("GZMA","GZMB","GZMK","NKG7","PRF1"),
    apoptosis = c("DUSP2","RACK1","BAX","CASP3"),
    memory_program = c("IL7R","SELL","CCR7","TCF7","LEF1")
  ),
  Epi = list(
    barrier_junction = c("CLDN4","TACSTD2","TJP1","CDH1","KRT14","SLPI"),
    inflammatory_response = c("CXCL1","CCL20","S100A8","S100A9","IL1B","NFKB1")
  ),
  B = list(
    secretory_ER = c("XBP1","MZB1","JCHAIN","HSPA5","SEC61B","SSR3","IGHG1","IGHG2","IGHG3","IGHG4"),
    BCR_humoral = c("CD79A","CD79B","MS4A1","IGHM","IGKC","JCHAIN")
  ),
  Mono = list(
    bioenergetic = c("NDUFA9","COX5B","SDHA","IDH3A","ATP5F1A","ATP5F1B"),
    inflammatory_myeloid = c("IL1B","TNF","CXCL8","S100A8","S100A9","NFKB1","RELA"),
    antigen_presentation = c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","CD74")
  )
)

# Helpers
state_test <- function(d, st, scope, lin) {
  a <- sum(d$rev_group == "PD" & d$lineage_state == st)
  b <- sum(d$rev_group == "PD" & d$lineage_state != st)
  c <- sum(d$rev_group == "Control" & d$lineage_state == st)
  e <- sum(d$rev_group == "Control" & d$lineage_state != st)
  tab <- matrix(c(a, b, c, e), nrow = 2, byrow = TRUE)
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  prop_pd <- a / max(a + b, 1)
  prop_ctrl <- c / max(c + e, 1)
  tibble::tibble(
    lineage = lin, scope = scope, state = st,
    n_PD = a, n_Control = c, prop_PD = prop_pd, prop_Control = prop_ctrl,
    delta_PD_minus_Control = prop_pd - prop_ctrl,
    p_value = chi$p.value,
    direction = dplyr::case_when(a + c == 0 ~ "not_detected",
                                 a + c < 20 ~ "too_rare_under_20_cells",
                                 prop_pd > prop_ctrl ~ "PD_enriched",
                                 prop_pd < prop_ctrl ~ "PD_depleted",
                                 TRUE ~ "no_change")
  )
}

# One root principal node per partition that contains root cells
root_nodes_per_partition <- function(cds, root_cells) {
  closest <- cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest <- as.matrix(closest[colnames(cds), , drop = FALSE])
  pr_names <- igraph::V(monocle3::principal_graph(cds)[["UMAP"]])$name
  part <- monocle3::partitions(cds)
  by_part <- split(root_cells, as.character(part[root_cells]))
  nodes <- vapply(by_part, function(rc) {
    v <- closest[rc, 1]
    pr_names[as.numeric(names(which.max(table(v))))]
  }, character(1))
  unique(unname(nodes))
}

log_rows <- list()
add_log <- function(lin, step, status, msg = "") {
  log_rows[[length(log_rows) + 1]] <<- tibble::tibble(lineage = lin, step = step,
                                                      status = status, message = msg)
}

# Per-lineage workflow
run_lineage <- function(lin) {
  cfg <- LINEAGES[[lin]]
  if (!file.exists(file.path(HARMONIZED_DIR, cfg$file))) {
    add_log(lin, "load", "skipped", paste("missing file", cfg$file))
    return(NULL)
  }
  message("\n=== Running lineage: ", lin, " ===")
  so <- readRDS(file.path(HARMONIZED_DIR, cfg$file))
  lay <- tryCatch(SeuratObject::Layers(so[["RNA"]]), error = function(e) character())
  if (any(grepl("^(counts|data)\\.", lay))) so[["RNA"]] <- SeuratObject::JoinLayers(so[["RNA"]])
  Seurat::DefaultAssay(so) <- "RNA"
  so <- prepare_metadata(so)
  if (!cfg$ann %in% colnames(so@meta.data)) stop("Annotation column ", cfg$ann, " not found in ", cfg$file)

  # Same cell set as the published trajectory
  keep <- colnames(so)[!is.na(so@meta.data[[cfg$ann]]) & so@meta.data[[cfg$ann]] %in% cfg$states]
  so <- subset(so, cells = keep)
  so$lineage_state <- factor(as.character(so@meta.data[[cfg$ann]]), levels = cfg$states)
  message("Cells retained: ", ncol(so))
  print(table(so$lineage_state, so$rev_group))

  # Module scores
  so <- module_score_one_by_one(so, LINEAGE_MODULES[[lin]], prefix = paste0("traj_", lin),
                                ctrl = 100, seed = 20260918)
  score_cols <- attr(so, "module_score_columns")
  md <- so@meta.data %>% tibble::rownames_to_column("cell")

  paired_ds <- md %>%
    dplyr::group_by(rev_dataset) %>%
    dplyr::summarise(k = dplyr::n_distinct(rev_group), .groups = "drop") %>%
    dplyr::filter(k == 2) %>% dplyr::pull(rev_dataset) %>% as.character()

  # Module scores by condition, pooled and within paired datasets (no pseudotime needed)
  module_stats <- dplyr::bind_rows(
    purrr::map_dfr(score_cols, ~compare_by_group(md, .x)) %>% dplyr::mutate(scope = "pooled"),
    purrr::map_dfr(paired_ds, function(ds) {
      purrr::map_dfr(score_cols, ~compare_by_group(md %>% dplyr::filter(rev_dataset == ds), .x)) %>%
        dplyr::mutate(scope = ds)
    })
  ) %>%
    dplyr::mutate(lineage = lin) %>%
    dplyr::group_by(scope) %>%
    dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
    dplyr::ungroup()
  save_table(module_stats, paste0(lin, "_module_score_statistics.csv"))

  # State composition, pooled and within paired datasets (no pseudotime needed)
  state_stats <- dplyr::bind_rows(
    purrr::map_dfr(cfg$states, ~state_test(md, .x, "pooled", lin)),
    purrr::map_dfr(paired_ds, function(ds) {
      d <- md %>% dplyr::filter(rev_dataset == ds)
      purrr::map_dfr(cfg$states, ~state_test(d, .x, ds, lin))
    })
  ) %>%
    dplyr::group_by(scope) %>%
    dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
    dplyr::ungroup()
  save_table(state_stats, paste0(lin, "_state_composition.csv"))
  add_log(lin, "module_and_state", "done")

  # Trajectory, isolated so that a failure does not affect the module and state tables
  ptime_stat <- NULL
  if (RUN_TRAJECTORY) {
    ptime_stat <- tryCatch({
      counts <- Seurat::GetAssayData(so, assay = "RNA", layer = "counts")
      gene_annotation <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
      cds <- monocle3::new_cell_data_set(expression_data = counts,
                                         cell_metadata = so@meta.data,
                                         gene_metadata = gene_annotation)
      set.seed(20260918)
      cds <- monocle3::preprocess_cds(cds, num_dim = 20)
      cds <- monocle3::reduce_dimension(cds, reduction_method = "UMAP")
      cds <- monocle3::cluster_cells(cds)
      cds <- monocle3::learn_graph(cds)
      cd <- SummarizedExperiment::colData(cds)
      root_cells <- rownames(cd)[as.character(cd$lineage_state) == cfg$root]
      if (length(root_cells) == 0) stop("No root cells (", cfg$root, ")")
      root_nodes <- root_nodes_per_partition(cds, root_cells)
      message("Root principal nodes: ", paste(root_nodes, collapse = ", "))
      cds <- monocle3::order_cells(cds, root_pr_nodes = root_nodes)
      saveRDS(cds, file.path(CACHE_DIR, paste0(lin, "_monocle3_cds_seed20260918.rds")))

      ptime <- monocle3::pseudotime(cds)
      md_p <- md %>%
        dplyr::mutate(pseudotime = as.numeric(ptime[cell]),
                      pseudotime_finite = is.finite(pseudotime))
      save_table(md_p %>% dplyr::select(cell, rev_group, rev_dataset, lineage_state, pseudotime, pseudotime_finite),
                 paste0(lin, "_pseudotime_per_cell.csv"))
      md_f <- md_p %>% dplyr::filter(pseudotime_finite)
      out <- dplyr::bind_rows(
        compare_by_group(md_f, "pseudotime") %>% dplyr::mutate(scope = "pooled"),
        purrr::map_dfr(paired_ds, function(ds) {
          o <- compare_by_group(md_f %>% dplyr::filter(rev_dataset == ds), "pseudotime")
          if (is.null(o)) return(NULL)
          o %>% dplyr::mutate(scope = ds)
        })
      ) %>%
        dplyr::mutate(lineage = lin, n_cells_infinite_pseudotime = sum(!md_p$pseudotime_finite))
      save_table(out, paste0(lin, "_pseudotime_by_condition.csv"))
      add_log(lin, "trajectory", "done")
      out
    }, error = function(e) {
      message("[Trajectory failed for ", lin, "] ", conditionMessage(e))
      add_log(lin, "trajectory", "failed", conditionMessage(e))
      NULL
    })
  }

  list(ptime = ptime_stat, module = module_stats, state = state_stats)
}

# Run all lineages, one failure never stops the others
res <- lapply(names(LINEAGES), function(lin) {
  tryCatch(run_lineage(lin), error = function(e) {
    message("[Lineage failed: ", lin, "] ", conditionMessage(e))
    add_log(lin, "lineage", "failed", conditionMessage(e))
    NULL
  })
})
res <- res[!vapply(res, is.null, logical(1))]

# Combined exports
ptime_all  <- dplyr::bind_rows(lapply(res, `[[`, "ptime"))
module_all <- dplyr::bind_rows(lapply(res, `[[`, "module"))
state_all  <- dplyr::bind_rows(lapply(res, `[[`, "state"))
if (nrow(ptime_all) > 0) save_table(ptime_all, "lineage_pseudotime_by_condition.csv")
save_table(module_all, "lineage_module_score_statistics.csv")
save_table(state_all, "lineage_state_composition_pooled_and_within_dataset.csv")

state_consistency <- state_all %>%
  dplyr::filter(scope != "pooled") %>%
  dplyr::group_by(lineage, state) %>%
  dplyr::summarise(n_paired_datasets = dplyr::n(),
                   directions = paste0(scope, ":", direction, collapse = "; "),
                   verdict = dplyr::case_when(
                     all(direction == "PD_enriched") ~ "consistent_PD_enriched",
                     all(direction == "PD_depleted") ~ "consistent_PD_depleted",
                     any(direction %in% c("not_detected", "too_rare_under_20_cells")) ~ "too_rare_or_not_detected",
                     TRUE ~ "dataset_sensitive_or_mixed"),
                   .groups = "drop")
save_table(state_consistency, "lineage_state_directional_consistency.csv")
save_table(dplyr::bind_rows(log_rows), "lineage_run_log.csv")
print(dplyr::bind_rows(log_rows))

