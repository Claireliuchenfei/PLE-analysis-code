############################################################
# CoMMpass IA24 data access, signature definitions and statistical helpers
# CoMMpass IA24 re-analysis aligned to Rivera et al., Blood 2025
# "Deciphering neutrophil dynamics in the focal lesion tumor
# microenvironment to overcome immunosuppression in multiple myeloma"
#
# Analysis hierarchy:
#   A. Reproduce the published mature / immature neutrophil signatures
#      in the newer IA24 release.
#   B. Test a pre-specified PLE scRNA-derived NAMPT+MME/CD10 core.
#   C. Use OS as the primary survival endpoint and PFS as secondary.
#   D. Reproduce the paper's "optimal cutoff" approach, while also
#      requiring continuous Cox and fixed-cutoff sensitivity analyses.
############################################################

source("00_setup.R")

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(edgeR)
  library(survival)
})

set.seed(20260812)
options(stringsAsFactors = FALSE)

# Namespace safety: this series uses explicit dplyr:: prefixes for verbs that are
# commonly masked in Bioconductor-heavy interactive sessions (select/count/slice/etc.).
# This avoids S4Vectors/AnnotationDbi/plyr method-dispatch conflicts.

############################################################
# 0. Hard-coded IA24 input paths copied from the user's prior scripts
############################################################

clinical_dir <- Sys.getenv(
  "PLE_COMMPASS_CLINICAL_DIR",
  unset = file.path(PLE_PROJECT_ROOT, "data/external/CoMMpass_IA24/raw_download/clinical")
)

expr_file_counts <- file.path(
  clinical_dir,
  "MMRF_CoMMpass_IA24_star_geneUnstranded_counts.tsv"
)

survival_file <- file.path(clinical_dir, "survival_pfs_deid.csv")

# Survival columns previously confirmed in the user's IA24 files.
SURV_PATIENT_COL <- "public_id"
SURV_PFS_TIME_COL <- "survival_time_pfs"
SURV_PFS_EVENT_COL <- "censor_pfs"
SURV_OS_TIME_COL <- "surivival_time_os"  # original spelling in downloaded file
SURV_OS_EVENT_COL <- "censor_os"

# IMPORTANT: the user's prior data-dictionary QC established that 1 means
# progression/death event occurred and 0 means censored. The new 07 series
# therefore uses ONE primary event coding only and does not select between
# event/censor inversions post hoc.
EVENT_1_MEANS_EVENT <- TRUE

# Rivera et al. analyzed initial diagnostic biopsies only.
STRICT_INITIAL_BIOPSY <- TRUE
ALLOW_FIRST_SAMPLE_FALLBACK <- FALSE

# Minimum fraction of the signature genes that must be available in the
# expression matrix before a score is considered valid.
MIN_SIGNATURE_PRESENT_FRAC <- 0.70

# Optimal cutpoint implementation. The paper states "optimal cutoff" but does
# not provide the exact optimization code in the supplement. Here we use
# survminer::surv_cutpoint / maxstat and enforce at least 15% in each group.
OPTIMAL_CUT_MINPROP <- 0.15

############################################################
# 1. Pre-specified signature definitions
############################################################

signature_list <- list(
  # Exact mature-neutrophil signature listed in Rivera et al. supplementary methods.
  # AC092746.1 is retained even if unavailable in the IA24 annotation; availability
  # is always exported and the score uses only genes actually present.
  Rivera2025_mature_neutrophil = c(
    "IL18RAP", "IL1RAP", "LUCAT1", "AQP9", "CNTNAP3", "AC092746.1",
    "ALPL", "DAAM2", "IL1R1", "IL18R1", "CXCR2", "SULF2", "NAMPT",
    "NEAT1", "PHOSPHO1", "ZNF608"
  ),

  # Exact immature-neutrophil signature listed in Rivera et al. supplementary methods.
  Rivera2025_immature_neutrophil = c(
    "TFF3", "PLCG2", "CRISP3", "LTF", "LCN2", "RPL27", "RPL35A", "CAMP",
    "RPS14", "RPS8", "CD24", "ANXA1", "RAB27A", "ITGB2", "ANXA3"
  ),

  # Pre-specified project signature derived BEFORE looking at IA24 survival:
  # all five genes are significantly higher in the 9v9 scRNA NAMPT+MME state
  # versus other neutrophil states, and are biologically aligned with the
  # CD10/TREM1/CXCR2 mature-neutrophil literature.
  PLE_NAMPT_MME_core = c("MME", "NAMPT", "CXCR2", "FCGR3B", "TREM1"),

  # Sensitivity version including SELL, another mature-state marker from the
  # user's 05_2b identity analysis.
  PLE_NAMPT_MME_core_plus_SELL = c("MME", "NAMPT", "CXCR2", "FCGR3B", "TREM1", "SELL"),

  # Small marker sets are exploratory only; they should not replace the frozen
  # PLE_NAMPT_MME_core as the primary project signature.
  MME_TREM1_2gene = c("MME", "TREM1"),
  MME_TREM1_CXCR2_3gene = c("MME", "TREM1", "CXCR2"),

  # T-cell signatures used by Rivera et al. for downstream immune association.
  Tcell_activation_Rivera2025 = c(
    "ODC1", "WARS1", "PYCR1", "TNF", "NME1", "LGALS3", "GZMB", "IFNG", "XCL1", "XCL2"
  ),
  Tcell_exhaustion_Rivera2025 = c("CD8A", "GZMK", "TIGIT", "EOMES", "CD160")
)

published_signature_names <- c(
  "Rivera2025_mature_neutrophil",
  "Rivera2025_immature_neutrophil"
)

project_primary_signature <- "PLE_NAMPT_MME_core"

survival_primary_metrics <- c(
  "Rivera2025_mature_neutrophil",
  "Rivera2025_immature_neutrophil",
  "Rivera2025_mature_minus_immature",
  "PLE_NAMPT_MME_core"
)

survival_secondary_metrics <- c(
  "PLE_NAMPT_MME_core_plus_SELL",
  "PLE_NAMPT_MME_minus_Rivera_immature",
  "MME_TREM1_2gene",
  "MME_TREM1_CXCR2_3gene"
)

############################################################
# 2. Generic helpers
############################################################

`%||%` <- function(a, b) {
  if (!is.null(a) && length(a) > 0 && !all(is.na(a))) a else b
}

clean_gene_symbol <- function(x) {
  x <- as.character(x)
  # Remove version suffix ONLY for Ensembl IDs. Do NOT strip suffixes from
  # legitimate symbols such as AC092746.1 used in the Rivera mature signature.
  ens_versioned <- grepl("^ENSG[0-9]+\\.[0-9]+$", x, ignore.case = TRUE)
  x[ens_versioned] <- sub("\\.[0-9]+$", "", x[ens_versioned])
  x <- gsub("^.*\\|", "", x)      # ENSG|SYMBOL -> SYMBOL
  x <- trimws(x)
  toupper(x)
}

strip_ensembl_version <- function(x) {
  gsub("\\.\\d+$", "", as.character(x))
}

standardize_mmrf_id <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("-", "_", x)
  id <- stringr::str_extract(x, "MMRF[_ ]?[0-9]+")
  id <- gsub(" ", "_", id)
  id <- sub("^MMRF([0-9])", "MMRF_\\1", id)
  id
}

parse_patient_id <- function(x) {
  standardize_mmrf_id(x)
}

parse_visit_id <- function(x) {
  x <- toupper(as.character(x))
  # Typical CoMMpass sample IDs contain MMRF_####_<visit>_...
  m <- stringr::str_match(x, "MMRF[_-]?[0-9]{4,}[_-]([0-9]{1,2})([_-]|$)")
  suppressWarnings(as.integer(m[, 2]))
}

make_sample_mapping <- function(sample_ids) {
  tibble(sample_id = sample_ids) %>%
    dplyr::mutate(
      patient_id = parse_patient_id(sample_id),
      visit_id = parse_visit_id(sample_id),
      explicit_baseline_text = grepl("baseline|diagnos|initial", sample_id, ignore.case = TRUE),
      initial_biopsy_flag = dplyr::case_when(
        !is.na(visit_id) & visit_id == 1 ~ TRUE,
        explicit_baseline_text ~ TRUE,
        TRUE ~ FALSE
      )
    )
}

select_initial_biopsy_samples <- function(sample_map) {
  sm <- sample_map %>% dplyr::filter(!is.na(patient_id), patient_id != "")

  if (STRICT_INITIAL_BIOPSY) {
    initial <- sm %>% dplyr::filter(initial_biopsy_flag)

    if (nrow(initial) == 0 && ALLOW_FIRST_SAMPLE_FALLBACK) {
      warning("No explicit initial-biopsy samples were parsed; using first sample per patient because ALLOW_FIRST_SAMPLE_FALLBACK=TRUE.")
      initial <- sm %>%
        dplyr::arrange(patient_id, is.na(visit_id), visit_id, sample_id)
    }

    if (nrow(initial) == 0) {
      stop(
        "STRICT_INITIAL_BIOPSY=TRUE but no diagnostic/visit-1 samples were identified. ",
        "Inspect 07_1 baseline sample mapping before changing ALLOW_FIRST_SAMPLE_FALLBACK."
      )
    }

    initial %>%
      dplyr::arrange(patient_id, dplyr::desc(explicit_baseline_text), is.na(visit_id), visit_id, sample_id) %>%
      dplyr::distinct(patient_id, .keep_all = TRUE)
  } else {
    sm %>%
      dplyr::arrange(patient_id, dplyr::desc(initial_biopsy_flag), is.na(visit_id), visit_id, sample_id) %>%
      dplyr::distinct(patient_id, .keep_all = TRUE)
  }
}

parse_numeric_safely <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  y <- trimws(as.character(x))
  y[y %in% c("", "NA", "N/A", "NULL", "nan", "NaN", ".")] <- NA_character_
  suppressWarnings(as.numeric(stringr::str_extract(y, "-?[0-9]+\\.?[0-9]*")))
}

as_event01 <- function(x) {
  y <- parse_numeric_safely(x)
  y[!(y %in% c(0, 1))] <- NA_real_
  if (!EVENT_1_MEANS_EVENT) y <- ifelse(is.na(y), NA_real_, 1 - y)
  y
}

infer_time_unit <- function(x) {
  x <- x[is.finite(x) & !is.na(x) & x >= 0]
  if (length(x) == 0) return("unknown")
  mx <- max(x)
  med <- median(x)
  if (mx <= 20 && med <= 10) return("years")
  if (mx > 400) return("days")
  "months"
}

convert_to_months <- function(x, unit) {
  if (unit == "years") return(x * 12)
  if (unit == "days") return(x / 30.4375)
  x
}

############################################################
# 3. Gene-ID mapping helpers
############################################################

is_ensembl_like_vector <- function(x) {
  x0 <- strip_ensembl_version(x)
  mean(grepl("^ENSG[0-9]+$", x0), na.rm = TRUE) > 0.5
}

builtin_signature_ensembl_to_symbol <- function() {
  # Minimal fallback map; org.Hs.eg.db is preferred when available.
  c(
    ENSG00000196549 = "MME",
    ENSG00000162747 = "FCGR3B",
    ENSG00000180871 = "CXCR2",
    ENSG00000105835 = "NAMPT",
    ENSG00000124731 = "TREM1",
    ENSG00000188404 = "SELL",
    ENSG00000115607 = "IL18RAP",
    ENSG00000196083 = "IL1RAP",
    ENSG00000248323 = "LUCAT1",
    ENSG00000103569 = "AQP9",
    ENSG00000106714 = "CNTNAP3",
    ENSG00000162551 = "ALPL",
    ENSG00000146122 = "DAAM2",
    ENSG00000115594 = "IL1R1",
    ENSG00000115604 = "IL18R1",
    ENSG00000196562 = "SULF2",
    ENSG00000245532 = "NEAT1",
    ENSG00000173868 = "PHOSPHO1",
    ENSG00000168916 = "ZNF608",
    ENSG00000160180 = "TFF3",
    ENSG00000197943 = "PLCG2",
    ENSG00000096006 = "CRISP3",
    ENSG00000012223 = "LTF",
    ENSG00000148346 = "LCN2",
    ENSG00000131469 = "RPL27",
    ENSG00000182899 = "RPL35A",
    ENSG00000164047 = "CAMP",
    ENSG00000164587 = "RPS14",
    ENSG00000142937 = "RPS8",
    ENSG00000272398 = "CD24",
    ENSG00000135046 = "ANXA1",
    ENSG00000069974 = "RAB27A",
    ENSG00000160255 = "ITGB2",
    ENSG00000138772 = "ANXA3",
    ENSG00000115758 = "ODC1",
    ENSG00000140105 = "WARS1",
    ENSG00000183010 = "PYCR1",
    ENSG00000232810 = "TNF",
    ENSG00000239672 = "NME1",
    ENSG00000131981 = "LGALS3",
    ENSG00000100453 = "GZMB",
    ENSG00000111537 = "IFNG",
    ENSG00000143184 = "XCL1",
    ENSG00000143185 = "XCL2",
    ENSG00000153563 = "CD8A",
    ENSG00000113088 = "GZMK",
    ENSG00000181847 = "TIGIT",
    ENSG00000163508 = "EOMES",
    ENSG00000117281 = "CD160"
  )
}

read_bioconductor_gene_map <- function(ens_ids) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) return(NULL)

  ens_ids <- unique(strip_ensembl_version(ens_ids))
  mp <- tryCatch(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = ens_ids,
      keytype = "ENSEMBL",
      columns = "SYMBOL"
    ),
    error = function(e) NULL
  )
  if (is.null(mp) || nrow(mp) == 0) return(NULL)
  mp <- mp %>%
    dplyr::filter(!is.na(ENSEMBL), !is.na(SYMBOL), SYMBOL != "") %>%
    dplyr::distinct(ENSEMBL, .keep_all = TRUE)
  stats::setNames(toupper(mp$SYMBOL), mp$ENSEMBL)
}

map_gene_ids_to_symbols <- function(gene_raw) {
  initial <- clean_gene_symbol(gene_raw)
  all_sig <- unique(clean_gene_symbol(unlist(signature_list, use.names = FALSE)))

  # If the matrix already contains several target symbols, do not reinterpret it.
  if (sum(all_sig %in% initial) >= 3) return(initial)
  if (!is_ensembl_like_vector(gene_raw)) return(initial)

  ens <- strip_ensembl_version(gene_raw)
  mapped <- rep(NA_character_, length(ens))

  bio_map <- read_bioconductor_gene_map(ens)
  if (!is.null(bio_map)) mapped <- unname(bio_map[ens])

  need <- is.na(mapped) | mapped == ""
  if (any(need)) {
    builtin <- builtin_signature_ensembl_to_symbol()
    mapped[need] <- unname(builtin[ens[need]])
  }

  mapped <- ifelse(is.na(mapped) | mapped == "", ens, mapped)
  clean_gene_symbol(mapped)
}

############################################################
# 4. Expression reader and TMM/logCPM normalization
############################################################

read_count_matrix <- function(expr_file) {
  if (!file.exists(expr_file)) stop("Expression file not found: ", expr_file)
  message("Reading IA24 expression matrix: ", expr_file)
  dt <- data.table::fread(expr_file, data.table = TRUE, check.names = FALSE, showProgress = TRUE)
  if (nrow(dt) == 0 || ncol(dt) < 3) stop("Expression matrix is empty or malformed.")

  cn <- names(dt)
  cn_lower <- tolower(cn)

  gene_candidates <- which(cn_lower %in% c(
    "gene", "gene_name", "gene_symbol", "symbol", "hugo_symbol",
    "external_gene_name", "geneid", "gene_id", "id"
  ))
  gene_col <- if (length(gene_candidates) > 0) gene_candidates[1] else 1
  symbol_idx <- gene_candidates[grepl("symbol|gene_name|hugo|external", cn_lower[gene_candidates])]
  if (length(symbol_idx) > 0) gene_col <- symbol_idx[1]

  gene_raw <- dt[[gene_col]]
  gene_symbol <- map_gene_ids_to_symbols(gene_raw)

  annotation_patterns <- "gene|symbol|(^|_)id$|length|type|chrom|start|end|strand|description|biotype"
  anno_cols <- which(grepl(annotation_patterns, cn_lower))
  sample_cols <- setdiff(seq_along(cn), anno_cols)
  if (length(sample_cols) < 5) sample_cols <- setdiff(seq_along(cn), gene_col)

  expr_dt <- dt[, ..sample_cols]
  expr_dt <- expr_dt[, lapply(.SD, function(v) suppressWarnings(as.numeric(v)))]
  na_frac <- vapply(expr_dt, function(v) mean(is.na(v)), numeric(1))
  expr_dt <- expr_dt[, which(na_frac < 0.2), with = FALSE]

  mat <- as.matrix(expr_dt)
  rownames(mat) <- gene_symbol
  mat[is.na(mat)] <- 0

  keep_gene <- !is.na(rownames(mat)) & rownames(mat) != "" & rownames(mat) != "NA"
  mat <- mat[keep_gene, , drop = FALSE]
  mat <- rowsum(mat, group = rownames(mat), reorder = FALSE)

  list(
    counts = mat,
    gene_col = cn[gene_col],
    raw_n_genes = length(gene_raw),
    n_genes_after_symbol_aggregation = nrow(mat)
  )
}

normalize_counts_tmm_logcpm <- function(count_mat) {
  y <- edgeR::DGEList(counts = count_mat)
  keep <- edgeR::filterByExpr(y)

  # Always retain signature genes even when filterByExpr removes them, because the
  # purpose is predefined-signature projection rather than genome-wide DE.
  all_sig <- unique(clean_gene_symbol(unlist(signature_list, use.names = FALSE)))
  keep[rownames(y) %in% all_sig] <- TRUE
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y, method = "TMM")
  edgeR::cpm(y, log = TRUE, prior.count = 1)
}

############################################################
# 5. Signature scoring helpers
############################################################

signature_availability <- function(log_expr) {
  purrr::imap_dfr(signature_list, function(g, nm) {
    g <- clean_gene_symbol(g)
    present <- intersect(g, rownames(log_expr))
    tibble(
      signature = nm,
      n_defined = length(g),
      n_present = length(present),
      present_fraction = length(present) / length(g),
      score_allowed = (length(present) / length(g)) >= MIN_SIGNATURE_PRESENT_FRAC,
      present_genes = paste(present, collapse = ";"),
      missing_genes = paste(setdiff(g, rownames(log_expr)), collapse = ";")
    )
  })
}

score_signature_zmean <- function(log_expr, genes, min_frac = MIN_SIGNATURE_PRESENT_FRAC) {
  genes <- clean_gene_symbol(genes)
  present <- intersect(genes, rownames(log_expr))
  if (length(present) / length(genes) < min_frac) {
    return(rep(NA_real_, ncol(log_expr)))
  }
  sub <- log_expr[present, , drop = FALSE]
  z <- t(scale(t(sub)))
  z[!is.finite(z)] <- 0
  colMeans(z, na.rm = TRUE)
}

score_all_signatures <- function(log_expr) {
  sc <- purrr::map(signature_list, ~ score_signature_zmean(log_expr, .x))
  out <- as_tibble(sc)
  out$sample_id <- colnames(log_expr)
  out %>% relocate(sample_id)
}

############################################################
# 6. Survival helpers
############################################################

read_survival_table <- function() {
  if (!file.exists(survival_file)) stop("Survival file not found: ", survival_file)
  s <- readr::read_csv(survival_file, show_col_types = FALSE, guess_max = 100000)

  required <- c(
    SURV_PATIENT_COL,
    SURV_PFS_TIME_COL, SURV_PFS_EVENT_COL,
    SURV_OS_TIME_COL, SURV_OS_EVENT_COL
  )
  miss <- setdiff(required, names(s))
  if (length(miss) > 0) stop("Missing required survival columns: ", paste(miss, collapse = ", "))

  out <- s %>%
    dplyr::transmute(
      patient_id = standardize_mmrf_id(.data[[SURV_PATIENT_COL]]),
      PFS_time_raw = parse_numeric_safely(.data[[SURV_PFS_TIME_COL]]),
      PFS_event = as_event01(.data[[SURV_PFS_EVENT_COL]]),
      OS_time_raw = parse_numeric_safely(.data[[SURV_OS_TIME_COL]]),
      OS_event = as_event01(.data[[SURV_OS_EVENT_COL]])
    ) %>%
    dplyr::filter(!is.na(patient_id))

  pfs_unit <- infer_time_unit(out$PFS_time_raw)
  os_unit <- infer_time_unit(out$OS_time_raw)

  out <- out %>%
    dplyr::mutate(
      PFS_time_months = convert_to_months(PFS_time_raw, pfs_unit),
      OS_time_months = convert_to_months(OS_time_raw, os_unit)
    ) %>%
    dplyr::arrange(
      patient_id,
      dplyr::desc(!is.na(OS_time_months)), dplyr::desc(OS_time_months),
      dplyr::desc(!is.na(PFS_time_months)), dplyr::desc(PFS_time_months)
    ) %>%
    dplyr::distinct(patient_id, .keep_all = TRUE)

  attr(out, "PFS_time_unit") <- pfs_unit
  attr(out, "OS_time_unit") <- os_unit
  out
}

safe_logrank_p <- function(d) {
  if (nrow(d) < 20 || length(unique(d$event)) < 2 || length(unique(d$group)) < 2) return(NA_real_)
  fit <- survival::survdiff(survival::Surv(time_months, event) ~ group, data = d)
  stats::pchisq(fit$chisq, df = length(fit$n) - 1, lower.tail = FALSE)
}

cox_continuous_one <- function(dat, endpoint, metric) {
  time_col <- paste0(endpoint, "_time_months")
  event_col <- paste0(endpoint, "_event")
  empty <- tibble(
    endpoint = endpoint, metric = metric, n = NA_integer_, events = NA_integer_,
    HR_per_SD = NA_real_, lower95 = NA_real_, upper95 = NA_real_, p = NA_real_, note = NA_character_
  )
  if (!metric %in% names(dat)) return(empty %>% dplyr::mutate(note = "metric_missing"))

  d <- dat %>%
    dplyr::transmute(
      time_months = .data[[time_col]],
      event = .data[[event_col]],
      score = suppressWarnings(as.numeric(.data[[metric]]))
    ) %>%
    dplyr::filter(is.finite(time_months), time_months >= 0, !is.na(event), is.finite(score))

  if (nrow(d) < 20) return(empty %>% dplyr::mutate(n = nrow(d), events = sum(d$event == 1), note = "too_few_rows"))
  if (length(unique(d$event)) < 2) return(empty %>% dplyr::mutate(n = nrow(d), events = sum(d$event == 1), note = "no_event_variation"))
  if (!is.finite(sd(d$score)) || sd(d$score) == 0) return(empty %>% dplyr::mutate(n = nrow(d), events = sum(d$event == 1), note = "constant_score"))

  d <- d %>% dplyr::mutate(score_z = as.numeric(scale(score)))
  fit <- tryCatch(coxph(Surv(time_months, event) ~ score_z, data = d), error = function(e) e)
  if (inherits(fit, "error")) return(empty %>% dplyr::mutate(n = nrow(d), events = sum(d$event == 1), note = paste0("cox_error: ", fit$message)))

  sm <- summary(fit)
  tibble(
    endpoint = endpoint,
    metric = metric,
    n = nrow(d),
    events = sum(d$event == 1),
    HR_per_SD = unname(sm$coefficients[1, "exp(coef)"]),
    lower95 = unname(sm$conf.int[1, "lower .95"]),
    upper95 = unname(sm$conf.int[1, "upper .95"]),
    p = unname(sm$coefficients[1, "Pr(>|z|)"]),
    note = "ok"
  )
}

############################################################
# End common setup
############################################################
