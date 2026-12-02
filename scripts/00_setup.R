# Basic PLE analysis settings. Run the Rmd files with scripts/ as working directory.
# The single in-house input is the already annotated and deidentified PBMC RDS.
r_lib <- Sys.getenv("PLE_R_LIB_PATH", unset = path.expand("~/miniconda3/envs/R431/lib/R/library"))
if(dir.exists(r_lib)) .libPaths(c(r_lib, .libPaths()))
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(tidyverse)
})
select <- dplyr::select
rename <- dplyr::rename
filter <- dplyr::filter
count <- dplyr::count
set.seed(1234)
options(stringsAsFactors = FALSE)
PBMC_RDS_PATH <- "../tmp/20260730.pbmc.seurat.annotated.rds"
PLE_PROJECT_ROOT <- normalizePath("..", mustWork = FALSE)

GROUP_LEVELS <- c("PLE_before", "PLE_after")

PATIENT_LEVELS <- c("P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8", "P9")

PATIENT_ID_MAP <- c(
  P1 = "P1", P2 = "P2", P3 = "P3", P4 = "P4", P5 = "P5",
  P6 = "P6", P7 = "P7", P8 = "P8", P9 = "P9"
)

PATIENT_ID_LEVELS <- paste0("P", seq_along(PATIENT_LEVELS))

LINEAGE_MAP <- tibble::tribble(
  ~cell_type, ~broad_lineage,
  "HSPC/pDC", "HSPC/pDC",
  "Mono_Precursor", "Monocyte/DC",
  "CD14+ Mono", "Monocyte/DC",
  "FCGR3A+ Mono", "Monocyte/DC",
  "Macrophage", "Monocyte/DC",
  "cDC", "Monocyte/DC",
  "Neu_Precursor", "Neutrophil",
  "MMP8+LTF+ Neu", "Neutrophil",
  "S100A8+S100A12+ Neu", "Neutrophil",
  "NAMPT+MME+ Neu", "Neutrophil",
  "T_NK_Precursor", "T/NK",
  "CD8T", "T/NK",
  "CD4T", "T/NK",
  "gdT", "T/NK",
  "NK-like T", "T/NK",
  "NK", "T/NK",
  "EBM", "EBM",
  "Plasma", "Plasma",
  "platelet/Mk", "Platelet/Mk"
)

BROAD_LINEAGE_LEVELS <- c("HSPC/pDC", "Monocyte/DC", "Neutrophil", "T/NK", "Plasma", "EBM", "Platelet/Mk")

MONO_STATES <- c("Mono_Precursor", "CD14+ Mono", "FCGR3A+ Mono", "Macrophage", "cDC")

NEU_STATES <- c("Neu_Precursor", "MMP8+LTF+ Neu", "S100A8+S100A12+ Neu", "NAMPT+MME+ Neu")

TNK_STATES1 <- c("T_NK_Precursor", "CD8T", "CD4T", "gdT", "NK-like T", "NK")

CD8_FINE_STATES <- c(
  "CCR7+ CD8T", "GZMK+ CD8T", "GZMH+ CD8T", "CX3CR1+ CD8T", "SLC4A10+ CD8T"
)

CD4_FINE_STATES <- c(
  "CCR7+ CD4T", "GZMK+ CD4T", "GPR183+ CD4T", "FOXP3+ CD4T"
)

TNK_FINE_PARENT_MAP <- tibble::tribble(
  ~cell_type, ~parent_compartment,
  "CCR7+ CD8T", "CD8T",
  "GZMK+ CD8T", "CD8T",
  "GZMH+ CD8T", "CD8T",
  "CX3CR1+ CD8T", "CD8T",
  "SLC4A10+ CD8T", "CD8T",
  "CCR7+ CD4T", "CD4T",
  "GZMK+ CD4T", "CD4T",
  "GPR183+ CD4T", "CD4T",
  "FOXP3+ CD4T", "CD4T"
)

load_pbmc <- function(){
  pbmc <- readRDS(PBMC_RDS_PATH)
  DefaultAssay(pbmc) <- "RNA"
  pbmc$patient <- factor(as.character(pbmc$patient), levels = PATIENT_LEVELS)
  pbmc$patient_id <- as.character(pbmc$patient)
  pbmc$group <- factor(as.character(pbmc$group), levels = GROUP_LEVELS)
  pbmc
}

sanitize_filename <- function(x){
  x <- gsub("\\+", "pos", x)
  x <- gsub("/", "_", x)
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("_$", "", x)
  x
}

safe_genes <- function(genes, seu){
  unique(genes[genes %in% rownames(seu)])
}

make_prop_table <- function(seu, anno_col, group_col = "group", sample_col = "sample", patient_col = "patient"){
  stopifnot(all(c(anno_col, group_col, sample_col, patient_col) %in% colnames(seu@meta.data)))
  meta <- seu@meta.data %>%
    rownames_to_column("cell") %>%
    mutate(cell_type = as.character(.data[[anno_col]]),
           group = as.character(.data[[group_col]]),
           sample = as.character(.data[[sample_col]]),
           patient = as.character(.data[[patient_col]])) %>%
    filter(!is.na(cell_type), !is.na(group), !is.na(sample), !is.na(patient))

  if(is.factor(seu@meta.data[[anno_col]])){
    ct_levels <- levels(seu@meta.data[[anno_col]])
  } else {
    ct_levels <- sort(unique(meta$cell_type))
  }
  ct_levels <- ct_levels[!is.na(ct_levels)]

  sample_info <- meta %>% distinct(sample, patient, group) %>% arrange(patient, group, sample)
  sample_total <- meta %>%
    as.data.frame() %>%
    dplyr::count(sample, patient, group, name = "total_cell")

  sample_info %>%
    tidyr::crossing(cell_type = ct_levels) %>%
    left_join(meta %>%
                as.data.frame() %>%
                dplyr::count(sample, patient, group, cell_type, name = "n_cell"),
              by = c("sample", "patient", "group", "cell_type")) %>%
    mutate(n_cell = replace_na(n_cell, 0L)) %>%
    left_join(sample_total, by = c("sample", "patient", "group")) %>%
    mutate(percent_of_PBMC = n_cell / total_cell * 100,
           cell_type = factor(cell_type, levels = ct_levels),
           group = factor(group, levels = GROUP_LEVELS),
           patient = factor(patient, levels = PATIENT_LEVELS)) %>%
    anonymise_patient_col() %>%
    arrange(cell_type, patient_id, group, sample)
}

make_lineage_prop_table <- function(prop_state, lineage_map = LINEAGE_MAP){
  prop_state %>%
    mutate(cell_type_chr = as.character(cell_type)) %>%
    left_join(lineage_map, by = c("cell_type_chr" = "cell_type")) %>%
    filter(!is.na(broad_lineage)) %>%
    group_by(sample, patient, patient_id, group, broad_lineage, total_cell) %>%
    summarise(n_cell = sum(n_cell, na.rm = TRUE), .groups = "drop") %>%
    mutate(percent_of_PBMC = n_cell / total_cell * 100,
           cell_type = factor(broad_lineage, levels = BROAD_LINEAGE_LEVELS)) %>%
    arrange(cell_type, patient_id, group)
}

make_within_lineage_table <- function(prop_df, lineage_states, lineage_name = "lineage"){
  prop_df %>%
    mutate(cell_type_chr = as.character(cell_type)) %>%
    filter(cell_type_chr %in% lineage_states) %>%
    group_by(sample, patient, patient_id, group) %>%
    mutate(lineage_total_cell = sum(n_cell, na.rm = TRUE),
           percent_within_lineage = ifelse(lineage_total_cell > 0,
                                           n_cell / lineage_total_cell * 100,
                                           NA_real_),
           lineage = lineage_name) %>%
    ungroup()
}

make_within_parent_table <- function(prop_df, parent_map,
                                     parent_col = "parent_compartment"){
  stopifnot(all(c("cell_type", "n_cell", "sample", "patient", "patient_id", "group") %in% colnames(prop_df)))
  stopifnot(all(c("cell_type", parent_col) %in% colnames(parent_map)))

  map_use <- parent_map %>%
    dplyr::transmute(
      cell_type_chr = as.character(.data[["cell_type"]]),
      parent_compartment = as.character(.data[[parent_col]])
    ) %>%
    dplyr::distinct()

  prop_df %>%
    dplyr::mutate(cell_type_chr = as.character(cell_type)) %>%
    dplyr::inner_join(map_use, by = "cell_type_chr") %>%
    dplyr::group_by(sample, patient, patient_id, group, parent_compartment) %>%
    dplyr::mutate(
      parent_total_cell = sum(n_cell, na.rm = TRUE),
      percent_within_parent = dplyr::if_else(
        parent_total_cell > 0,
        n_cell / parent_total_cell * 100,
        NA_real_
      )
    ) %>%
    dplyr::ungroup()
}

paired_summary <- function(df, feature_col = "cell_type", value_col = "percent_of_PBMC", count_col = "n_cell", pseudo = 1e-4){
  feature_sym <- rlang::sym(feature_col)
  value_sym <- rlang::sym(value_col)
  count_sym <- rlang::sym(count_col)

  df2 <- df %>%
    mutate(feature = as.character(!!feature_sym), group = as.character(group)) %>%
    group_by(feature, patient, patient_id, group) %>%
    summarise(value = mean(!!value_sym, na.rm = TRUE),
              n_cell = sum(!!count_sym, na.rm = TRUE), .groups = "drop")

  value_wide <- df2 %>% select(feature, patient, patient_id, group, value) %>% pivot_wider(names_from = group, values_from = value)
  cell_wide <- df2 %>% select(feature, patient, patient_id, group, n_cell) %>% pivot_wider(names_from = group, values_from = n_cell, names_prefix = "n_cell_")

  if(!"PLE_before" %in% colnames(value_wide)) value_wide$PLE_before <- NA_real_
  if(!"PLE_after" %in% colnames(value_wide)) value_wide$PLE_after <- NA_real_
  if(!"n_cell_PLE_before" %in% colnames(cell_wide)) cell_wide$n_cell_PLE_before <- NA_real_
  if(!"n_cell_PLE_after" %in% colnames(cell_wide)) cell_wide$n_cell_PLE_after <- NA_real_

  wide <- value_wide %>%
    left_join(cell_wide, by = c("feature", "patient", "patient_id")) %>%
    mutate(delta_after_minus_before = PLE_after - PLE_before,
           fold_after_vs_before = (PLE_after + pseudo) / (PLE_before + pseudo),
           direction = case_when(
             is.na(PLE_before) | is.na(PLE_after) ~ NA_character_,
             delta_after_minus_before > 0 ~ "Up_after",
             delta_after_minus_before < 0 ~ "Down_after",
             TRUE ~ "No_change"
           ))

  sum_df <- wide %>%
    group_by(feature) %>%
    summarise(
      n_pair = sum(!is.na(PLE_before) & !is.na(PLE_after)),
      mean_before = mean(PLE_before, na.rm = TRUE),
      mean_after = mean(PLE_after, na.rm = TRUE),
      median_before = median(PLE_before, na.rm = TRUE),
      median_after = median(PLE_after, na.rm = TRUE),
      median_delta = median(delta_after_minus_before, na.rm = TRUE),
      median_abs_delta = median(abs(delta_after_minus_before), na.rm = TRUE),
      median_fold_after_vs_before = median(fold_after_vs_before, na.rm = TRUE),
      n_up = sum(direction == "Up_after", na.rm = TRUE),
      n_down = sum(direction == "Down_after", na.rm = TRUE),
      n_no_change = sum(direction == "No_change", na.rm = TRUE),
      min_cells_before = suppressWarnings(min(n_cell_PLE_before, na.rm = TRUE)),
      min_cells_after = suppressWarnings(min(n_cell_PLE_after, na.rm = TRUE)),
      median_cells_before = median(n_cell_PLE_before, na.rm = TRUE),
      median_cells_after = median(n_cell_PLE_after, na.rm = TRUE),
      p_value = {
        ok <- !is.na(PLE_before) & !is.na(PLE_after)
        if(sum(ok) >= 3) wilcox.test(PLE_after[ok], PLE_before[ok], paired = TRUE, exact = FALSE)$p.value else NA_real_
      },
      .groups = "drop"
    ) %>%
    mutate(p_adj_BH = p.adjust(p_value, method = "BH"),
           direction_call = case_when(median_delta > 0 ~ "Up_after", median_delta < 0 ~ "Down_after", TRUE ~ "No_change"),
           direction_consistency = case_when(direction_call == "Up_after" ~ n_up,
                                             direction_call == "Down_after" ~ n_down,
                                             TRUE ~ n_no_change),
           direction_consistency_frac = direction_consistency / n_pair,
           abundance_ok = median_cells_before >= 10 & median_cells_after >= 10,
           stable_direction = direction_consistency_frac >= 0.80) %>%
    arrange(desc(stable_direction), desc(abs(median_delta)))

  list(summary = sum_df, paired = wide)
}

paired_summary_from_value <- function(df, feature_col = "feature", value_col = "value", fold_applicable = TRUE){
  # Keep the scalar function argument separate from the output column name.
  # Inside dplyr verbs, a column named fold_applicable would otherwise mask
  # the function argument and make if() receive a vector of length > 1.
  fold_flag <- isTRUE(fold_applicable)

  if(!feature_col %in% colnames(df)){
    stop("paired_summary_from_value: feature_col not found in input data: ", feature_col,
         "\nAvailable columns: ", paste(colnames(df), collapse = ", "))
  }
  if(!value_col %in% colnames(df)){
    stop("paired_summary_from_value: value_col not found in input data: ", value_col,
         "\nAvailable columns: ", paste(colnames(df), collapse = ", "))
  }
  df2 <- df %>%
    dplyr::mutate(feature = as.character(.data[[feature_col]]),
                  value = as.numeric(.data[[value_col]]),
                  group = as.character(group)) %>%
    dplyr::select(feature, patient, patient_id, group, value)
  wide <- df2 %>% pivot_wider(names_from = group, values_from = value)
  if(!"PLE_before" %in% colnames(wide)) wide$PLE_before <- NA_real_
  if(!"PLE_after" %in% colnames(wide)) wide$PLE_after <- NA_real_
  wide <- wide %>%
    mutate(
      delta_after_minus_before = PLE_after - PLE_before,
      fold_after_vs_before = if(.env$fold_flag) (PLE_after + 1e-4) / (PLE_before + 1e-4) else NA_real_,
      fold_applicable = .env$fold_flag,
      direction = case_when(
        is.na(PLE_before) | is.na(PLE_after) ~ NA_character_,
        delta_after_minus_before > 0 ~ "Up_after",
        delta_after_minus_before < 0 ~ "Down_after",
        TRUE ~ "No_change"
      )
    )
  summary <- wide %>%
    group_by(feature) %>%
    summarise(
      n_pair = sum(!is.na(PLE_before) & !is.na(PLE_after)),
      mean_before = mean(PLE_before, na.rm = TRUE),
      mean_after = mean(PLE_after, na.rm = TRUE),
      median_before = median(PLE_before, na.rm = TRUE),
      median_after = median(PLE_after, na.rm = TRUE),
      median_delta = median(delta_after_minus_before, na.rm = TRUE),
      median_fold_after_vs_before = if(.env$fold_flag) median(fold_after_vs_before, na.rm = TRUE) else NA_real_,
      fold_applicable = .env$fold_flag,
      n_up = sum(direction == "Up_after", na.rm = TRUE),
      n_down = sum(direction == "Down_after", na.rm = TRUE),
      n_no_change = sum(direction == "No_change", na.rm = TRUE),
      p_value = {
        ok <- !is.na(PLE_before) & !is.na(PLE_after)
        if(sum(ok) >= 3) wilcox.test(PLE_after[ok], PLE_before[ok], paired = TRUE, exact = FALSE)$p.value else NA_real_
      },
      .groups = "drop"
    ) %>%
    mutate(
      p_adj_BH = p.adjust(p_value, method = "BH"),
      direction_call = case_when(median_delta > 0 ~ "Up_after", median_delta < 0 ~ "Down_after", TRUE ~ "No_change"),
      direction_consistency = case_when(direction_call == "Up_after" ~ n_up,
                                        direction_call == "Down_after" ~ n_down,
                                        TRUE ~ n_no_change),
      direction_consistency_frac = direction_consistency / n_pair,
      stable_direction = direction_consistency_frac >= 0.80
    ) %>%
    arrange(desc(stable_direction), desc(abs(median_delta)))
  list(summary = summary, paired = wide)
}

get_data_matrix <- function(seu, assay = "RNA"){
  tryCatch(GetAssayData(seu, assay = assay, layer = "data"),
           error = function(e) GetAssayData(seu, assay = assay, slot = "data"))
}

calc_signature_sample <- function(seu, signature_list, state_col = NULL, assay = "RNA"){
  mat <- get_data_matrix(seu, assay = assay)
  meta <- seu@meta.data %>% rownames_to_column("cell")
  if(!"patient_id" %in% colnames(meta)) meta <- anonymise_patient_col(meta)
  score_df <- list()
  used <- tibble()
  for(sig in names(signature_list)){
    genes_use <- safe_genes(signature_list[[sig]], seu)
    used <- bind_rows(used, tibble(signature = sig, n_gene = length(genes_use), genes = paste(genes_use, collapse = ";")))
    if(length(genes_use) < 2) next
    score <- Matrix::colMeans(mat[genes_use, , drop = FALSE])
    tmp <- meta %>% select(cell, patient, patient_id, sample, group, any_of(state_col))
    tmp$signature <- sig
    tmp$score <- as.numeric(score[tmp$cell])
    score_df[[sig]] <- tmp
  }
  list(score_cell = bind_rows(score_df), used_gene = used)
}

summarise_signature_sample <- function(score_cell, state_col = NULL){
  group_cols <- c("patient", "patient_id", "sample", "group", "signature")
  if(!is.null(state_col) && state_col %in% colnames(score_cell)) group_cols <- c(group_cols, state_col)
  score_cell %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(value = mean(score, na.rm = TRUE), .groups = "drop")
}

get_assay_matrix_safe <- function(seu, assay = "RNA", layer = c("counts", "data")){
  layer <- match.arg(layer)
  assay_obj <- seu[[assay]]
  if(inherits(assay_obj, "Assay5")){
    SeuratObject::LayerData(assay_obj, layer = layer)
  } else {
    methods::slot(assay_obj, name = layer)
  }
}

aggregate_sparse_counts <- function(counts, group_labels){
  stopifnot(ncol(counts) == length(group_labels))
  group_labels <- factor(as.character(group_labels), levels = unique(as.character(group_labels)))
  indicator <- Matrix::sparse.model.matrix(~ 0 + group_labels)
  colnames(indicator) <- levels(group_labels)
  agg <- counts %*% indicator
  colnames(agg) <- levels(group_labels)
  agg
}

safe_wilcox_p <- function(before, after, min_pairs = 4L){
  ok <- is.finite(before) & is.finite(after)
  if(sum(ok) < min_pairs) return(NA_real_)
  tryCatch(
    stats::wilcox.test(after[ok], before[ok], paired = TRUE, exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
}

paired_metric_summary <- function(df, feature_cols, value_col){
  value_sym <- rlang::sym(value_col)
  df %>%
    mutate(group = as.character(group)) %>%
    group_by(across(all_of(feature_cols)), patient, patient_id, group) %>%
    summarise(value = mean(!!value_sym, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = group, values_from = value) %>%
    {
      x <- .
      if(!"PLE_before" %in% colnames(x)) x$PLE_before <- NA_real_
      if(!"PLE_after" %in% colnames(x)) x$PLE_after <- NA_real_
      x
    } %>%
    mutate(
      delta_after_minus_before = PLE_after - PLE_before,
      direction = case_when(
        delta_after_minus_before > 0 ~ "Up_after",
        delta_after_minus_before < 0 ~ "Down_after",
        TRUE ~ "No_change"
      )
    ) %>%
    group_by(across(all_of(feature_cols))) %>%
    summarise(
      n_pair = sum(is.finite(PLE_before) & is.finite(PLE_after)),
      median_before = median(PLE_before, na.rm = TRUE),
      median_after = median(PLE_after, na.rm = TRUE),
      median_delta = median(delta_after_minus_before, na.rm = TRUE),
      n_up = sum(direction == "Up_after", na.rm = TRUE),
      n_down = sum(direction == "Down_after", na.rm = TRUE),
      p_value = safe_wilcox_p(PLE_before, PLE_after),
      .groups = "drop"
    ) %>%
    mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
}

make_pseudobulk <- function(seu, cells, group_df){
  counts <- get_assay_matrix_safe(seu, assay = "RNA", layer = "counts")
  cells <- intersect(cells, colnames(counts))
  if(length(cells) == 0) stop("No cells overlap with the RNA counts matrix.")
  group_df <- group_df[match(cells, group_df$cell), , drop = FALSE]
  if(anyNA(group_df$library_id)) stop("Missing pseudobulk library IDs after cell matching.")
  agg <- aggregate_sparse_counts(counts[, cells, drop = FALSE], group_df$library_id)
  meta <- group_df %>%
    distinct(library_id, patient, patient_id, group, sample) %>%
    arrange(match(library_id, colnames(agg)))
  stopifnot(identical(as.character(meta$library_id), colnames(agg)))
  list(counts = agg, metadata = meta)
}

run_paired_edger <- function(counts, metadata){
  metadata <- metadata %>%
    mutate(
      patient = factor(as.character(patient), levels = PATIENT_LEVELS),
      group = factor(as.character(group), levels = GROUP_LEVELS)
    )
  design <- model.matrix(~ patient + group, data = metadata)
  coef_name <- "groupPLE_after"
  if(!coef_name %in% colnames(design)){
    stop("Could not find coefficient '", coef_name, "' in design: ", paste(colnames(design), collapse = ", "))
  }

  y_all <- edgeR::DGEList(counts = counts)
  y_all <- edgeR::calcNormFactors(y_all)
  keep <- edgeR::filterByExpr(y_all, design = design)
  if(sum(keep) < 100L) stop("Too few genes retained by filterByExpr: ", sum(keep))

  y <- y_all[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)
  y <- edgeR::estimateDisp(y, design = design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design = design, robust = TRUE)
  qlf <- edgeR::glmQLFTest(fit, coef = which(colnames(design) == coef_name))
  tab <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table %>%
    rownames_to_column("gene") %>%
    arrange(FDR, PValue)

  logcpm_all <- edgeR::cpm(y_all, log = TRUE, prior.count = 1)
  list(
    result = tab,
    logcpm_all = logcpm_all,
    keep_table = tibble(gene = rownames(y_all), retained_filterByExpr = keep),
    design = design,
    dge_all = y_all
  )
}

anonymise_patient_col <- function(df){
  df %>%
    mutate(patient = as.character(patient),
           patient_id = dplyr::recode(patient, !!!as.list(PATIENT_ID_MAP)),
           patient_id = factor(patient_id, levels = PATIENT_ID_LEVELS))
}
