# Configuration of the pipeline. Every step starts with
#   source(file.path(getwd(), "R/config.R")); cfg <- load_config()
# and reads paths, metadata and parameters only from `cfg`; values live in config/*.yaml and
# data/*.tsv, never in the scripts. Run from the repository root (getwd() = folder with config/).
#
#   cfg$paths            base, data, out, fig, rds, tab (base = HGG_BASE_DIR, else the working directory)
#   cfg$samples          one row per ROI: sample_id, patient_id, roi_id          (data/sample_metadata.tsv)
#   cfg$csv_files        named list sample_id -> path of the instrument export   (data/sample_metadata.tsv)
#   cfg$clinical         one row per patient, + pfs_group, os_group              (data/clinical.tsv)
#   cfg$pfs_cutoff_months, cfg$signatures, cfg$params                            (config/pipeline.yaml)
#   cfg$markers          raw_name_corrections, control_patterns                  (config/markers.yaml)
#   cfg$qc_flags         markers excluded per ROI                                (config/qc_flags.yaml)
#   cfg$cluster_scoring  marker sets of the 05 cluster annotation                (config/cluster_scoring.yaml)
#   cfg$manual_annotation  clusters (cluster -> label), labels (order -> colour)   (config/manual_annotation.yaml)
#   cfg$colors           patient, pfs_group, mgmt_status, celltype_auto          (config/plot.yaml)
#   cfg$figure_markers   markers of the per-marker figures of 03, 04, 05b        (config/plot.yaml)

# Reads config/pipeline.yaml and checks that the keys the code needs are there.
read_pipeline_config <- function(path = file.path(getwd(), "config", "pipeline.yaml")) {
  cfg <- yaml::read_yaml(path)
  need_sig <- c("exhaustion", "m1", "m2", "hla", "checkpoint_ligand", "ki67", "tumor_antigens")
  stopifnot(is.numeric(cfg$pfs_cutoff_months), length(cfg$pfs_cutoff_months) == 1,
            all(need_sig %in% names(cfg$signatures)),
            all(vapply(cfg$signatures[need_sig], function(x) is.character(x) && length(x) > 0, logical(1))))
  cfg$signatures <- lapply(cfg$signatures, as.character)
  # params of steps 02-06: numbers as double (as when they were written in R), resolutions as a vector
  need_par <- c("cofactor_quantile", "min_total_mfi_pct", "n_pcs", "harmony_group", "umap_neighbors",
                "umap_mindist", "louvain_resolutions", "working_resolution", "louvain_seed", "point_size", "dpi")
  miss <- setdiff(need_par, names(cfg$params))
  if (length(miss) > 0) stop("config/pipeline.yaml: params missing: ", paste(miss, collapse = ", "))
  cfg$params <- lapply(cfg$params[need_par], function(x) if (is.numeric(unlist(x))) as.numeric(unlist(x)) else as.character(x))
  stopifnot(length(cfg$params$harmony_group) == 1, all(lengths(cfg$params[setdiff(need_par, "louvain_resolutions")]) == 1))
  if (!cfg$params$working_resolution %in% cfg$params$louvain_resolutions)
    stop("config/pipeline.yaml: working_resolution must be one of louvain_resolutions")
  cfg
}

# Reads one YAML file of config/; stops with the file name if it or one of the keys is missing.
read_config_yaml <- function(path, need = character()) {
  if (!file.exists(path)) stop("Missing config file: ", path)
  x <- yaml::read_yaml(path)
  miss <- setdiff(need, names(x))
  if (length(miss) > 0) stop(path, ": keys missing: ", paste(miss, collapse = ", "))
  x
}

# YAML map of strings -> named character vector (as written in R before: c(a = "x", ...)).
as_named_chr <- function(x, what) {
  if (!length(x) || is.null(names(x)) || !all(vapply(x, function(v) is.character(v) && length(v) == 1, logical(1))))
    stop(what, ": expected a map of name: \"string\"")
  unlist(x)
}

# Reads a tab-separated metadata file of data/ (schema: docs/data.md; synthetic example: example/).
# Never put names or other identifiers in these files: patient_id only.
read_metadata <- function(data_dir, file, numeric_cols = character()) {
  path <- file.path(data_dir, file)
  if (!file.exists(path)) {
    stop("Missing ", path, ": see docs/data.md (format) and example/ (synthetic example)")
  }
  df <- read.delim(path, colClasses = "character", check.names = FALSE)
  for (col in numeric_cols) df[[col]] <- as.numeric(df[[col]])
  df
}

# Builds `cfg`. root = folder with config/ (the repository); base_dir = folder with data/ and output/.
load_config <- function(root = getwd(), base_dir = Sys.getenv("HGG_BASE_DIR", unset = root)) {
  conf <- function(f) file.path(root, "config", f)
  cfg <- list()

  # ── Paths ──
  out <- file.path(base_dir, "output")
  cfg$paths <- list(base = base_dir, data = file.path(base_dir, "data"), out = out,
                    fig = file.path(out, "figures"), rds = file.path(out, "data"), tab = file.path(out, "tables"))

  # ── Sample metadata: one row per ROI; csv_file = instrument export ("none" = raw MFI), relative to data/ ──
  sm <- read_metadata(cfg$paths$data, "sample_metadata.tsv")
  stopifnot(!anyDuplicated(sm$sample_id))
  cfg$samples   <- sm[, c("sample_id", "patient_id", "roi_id")]
  cfg$csv_files <- setNames(as.list(file.path(cfg$paths$data, sm$csv_file)), sm$sample_id)

  # ── Analysis parameters, signatures, PFS cut-off ──
  pipe <- read_pipeline_config(conf("pipeline.yaml"))
  cfg$pfs_cutoff_months <- pipe$pfs_cutoff_months
  cfg$signatures        <- pipe$signatures
  cfg$params            <- pipe$params

  # ── Clinical data: one row per patient; OS and PFS in months from surgery ──
  cl <- read_metadata(cfg$paths$data, "clinical.tsv", numeric_cols = c("os_months", "pfs_months"))
  cl <- cl[, c("patient_id", "os_months", "pfs_months", "mgmt_status", "histology", "cohort")]
  stopifnot(!anyDuplicated(cl$patient_id), all(cfg$samples$patient_id %in% cl$patient_id))
  cl$pfs_group <- ifelse(cl$pfs_months >= cfg$pfs_cutoff_months, "responder", "non_responder")
  cl$os_group  <- ifelse(cl$os_months >= median(cl$os_months), "OS_high", "OS_low")  # median split (secondary)
  cfg$clinical <- cl

  # ── Marker names and QC flags ──
  mk <- read_config_yaml(conf("markers.yaml"), c("raw_name_corrections", "control_patterns"))
  cfg$markers <- list(raw_name_corrections = as_named_chr(mk$raw_name_corrections, "markers.yaml raw_name_corrections"),
                      control_patterns     = as.character(mk$control_patterns))
  qc <- read_config_yaml(conf("qc_flags.yaml"))
  if (!all(vapply(qc, is.character, logical(1)))) stop("qc_flags.yaml: each ROI needs a list of marker names")
  unknown <- setdiff(names(qc), cfg$samples$sample_id)
  if (length(unknown) > 0) warning("qc_flags.yaml: ROIs not in sample_metadata.tsv: ", paste(unknown, collapse = ", "), immediate. = TRUE)
  cfg$qc_flags <- qc

  # ── Cluster scoring of step 05 ──
  cs <- read_config_yaml(conf("cluster_scoring.yaml"))
  cfg$cluster_scoring <- lapply(cs, function(r) {
    if (!length(r$gate)) stop("cluster_scoring.yaml: every cell type needs `gate`")
    list(gate = as.character(r$gate), measured = if (length(r$measured)) as.character(unlist(r$measured)) else NULL)
  })

  # ── Colours ──
  pl <- read_config_yaml(conf("plot.yaml"), c("patient", "pfs_group", "mgmt_status", "celltype_auto", "figure_markers"))
  pat <- as_named_chr(pl$patient, "plot.yaml patient")
  new_pat <- setdiff(unique(cfg$samples$patient_id), names(pat))
  if (length(new_pat) > 0) {
    warning("plot.yaml: no colour for ", paste(new_pat, collapse = ", "), ": fallback palette used", immediate. = TRUE)
    pat <- c(pat, setNames(grDevices::hcl.colors(length(new_pat), "Dark 3"), new_pat))
  }
  cfg$colors <- list(patient = pat,
                     pfs_group = as_named_chr(pl$pfs_group, "plot.yaml pfs_group"),
                     mgmt_status = as_named_chr(pl$mgmt_status, "plot.yaml mgmt_status"),
                     celltype_auto = as_named_chr(pl$celltype_auto, "plot.yaml celltype_auto"))
  need_fm <- c("normalization_03", "umap_04", "umap_05b")
  if (length(setdiff(need_fm, names(pl$figure_markers))))
    stop("plot.yaml figure_markers: keys missing: ", paste(setdiff(need_fm, names(pl$figure_markers)), collapse = ", "))
  cfg$figure_markers <- lapply(pl$figure_markers[need_fm], as.character)

  # ── Manual cluster annotation of step 05b ──
  ma <- read_config_yaml(conf("manual_annotation.yaml"), c("clusters", "labels"))
  ma <- list(clusters = as_named_chr(ma$clusters, "manual_annotation.yaml clusters"),
             labels   = as_named_chr(ma$labels, "manual_annotation.yaml labels"))
  bad <- setdiff(ma$clusters, names(ma$labels))
  if (length(bad) > 0) stop("manual_annotation.yaml: labels without a colour: ", paste(bad, collapse = ", "))
  cfg$manual_annotation <- ma
  cfg
}
