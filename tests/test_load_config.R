# Tests of load_config() (R/config.R) on the synthetic metadata of example/ (no patient data).
# Run from the project root:  Rscript tests/test_load_config.R
n_fail <- 0
check <- function(ok, what) { cat(if (ok) "PASS " else "FAIL ", what, "\n", sep = ""); if (!ok) n_fail <<- n_fail + 1 }
source("R/config.R")

# a project folder with data/ = example/
base <- tempfile("hgg_"); dir.create(file.path(base, "data"), recursive = TRUE)
invisible(file.copy(list.files("example", "\\.tsv$", full.names = TRUE), file.path(base, "data")))
warns <- character()
cfg <- withCallingHandlers(load_config(root = getwd(), base_dir = base),
                           warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })

need <- c("paths", "samples", "csv_files", "pfs_cutoff_months", "signatures", "params", "clinical",
          "markers", "qc_flags", "cluster_scoring", "colors", "figure_markers", "manual_annotation")
check(all(need %in% names(cfg)), "cfg has every section")
check(identical(cfg$paths$rds, file.path(base, "output", "data")) && identical(cfg$paths$fig, file.path(base, "output", "figures")),
      "paths under base_dir")
check(identical(names(cfg$csv_files), cfg$samples$sample_id) && all(startsWith(unlist(cfg$csv_files), file.path(base, "data"))),
      "csv_files named by sample_id, under data/")
check(identical(cfg$clinical$pfs_group, ifelse(cfg$clinical$pfs_months >= cfg$pfs_cutoff_months, "responder", "non_responder")),
      "pfs_group from the cut-off of config/pipeline.yaml")
check(is.character(cfg$markers$raw_name_corrections) && !is.null(names(cfg$markers$raw_name_corrections)) &&
      identical(cfg$markers$control_patterns, c("^DAPI", "^IgG$")), "marker corrections (named) and control patterns")
check(all(vapply(cfg$qc_flags, is.character, logical(1))) && !is.null(names(cfg$qc_flags)), "QC flags: ROI -> markers")
check(all(vapply(cfg$cluster_scoring, function(r) is.character(r$gate) && length(r$gate) > 0, logical(1))) &&
      is.null(cfg$cluster_scoring$Endothelial$measured), "cluster scoring: gate required, empty measured = NULL")
ma <- cfg$manual_annotation
check(all(ma$clusters %in% names(ma$labels)) && !anyDuplicated(names(ma$clusters)), "manual annotation: every cluster label has a colour")
check(all(vapply(cfg$figure_markers, function(x) is.character(x) && length(x) > 0, logical(1))) &&
      !any(grepl("-", unlist(cfg$figure_markers), fixed = TRUE)), "figure markers: canonical names")
check(all(c("methyliert", "nicht_methyliert", "unknown") %in% names(cfg$colors$mgmt_status)), "MGMT colours")
# example patients (P01...) have no colour in config/plot.yaml: fallback palette, with a warning
check(all(cfg$samples$patient_id %in% names(cfg$colors$patient)) && any(grepl("no colour for", warns)),
      "patients without a colour get the fallback palette and a warning")
check(any(grepl("qc_flags.yaml: ROIs not in sample_metadata", warns)), "QC flags of unknown ROIs: warning")

# errors that name what is missing
empty <- tempfile("hgg_"); dir.create(file.path(empty, "data"), recursive = TRUE)
e <- tryCatch(load_config(root = getwd(), base_dir = empty), error = conditionMessage)
check(grepl("sample_metadata.tsv", e) && grepl("docs/data.md", e), "missing metadata: clear error")
root2 <- tempfile("root_"); dir.create(file.path(root2, "config"), recursive = TRUE)
invisible(file.copy(list.files("config", full.names = TRUE), file.path(root2, "config")))
invisible(file.remove(file.path(root2, "config", "qc_flags.yaml")))
e <- tryCatch(suppressWarnings(load_config(root = root2, base_dir = base)), error = conditionMessage)
check(grepl("Missing config file: .*qc_flags.yaml", e), "missing config file: clear error")
writeLines("patient: {A: '#000000'}", file.path(root2, "config", "plot.yaml")); invisible(file.copy("config/qc_flags.yaml", file.path(root2, "config")))
e <- tryCatch(suppressWarnings(load_config(root = root2, base_dir = base)), error = conditionMessage)
check(grepl("keys missing: pfs_group, mgmt_status", e), "missing config key: clear error")

writeLines(c("clusters: {'0': Tumor, '1': Foo}", "labels: {Tumor: '#000000'}"), file.path(root2, "config", "manual_annotation.yaml"))
invisible(file.copy("config/plot.yaml", file.path(root2, "config"), overwrite = TRUE))
e <- tryCatch(suppressWarnings(load_config(root = root2, base_dir = base)), error = conditionMessage)
check(grepl("labels without a colour: Foo", e), "manual annotation: label without a colour stops")

# no script reads the old constants file
src <- list.files(c("code", "R", "tests"), "\\.R$", recursive = TRUE, full.names = TRUE)
check(!file.exists("code/utils/constants.R"), "code/utils/constants.R is gone")
check(!any(grepl("source\\(.*constants", unlist(lapply(setdiff(src, "tests/test_load_config.R"), readLines)))),
      "no script sources constants.R")
steps <- list.files("code", "^0.*\\.R$", full.names = TRUE)
check(all(vapply(steps, function(f) any(grepl("cfg <- load_config()", readLines(f), fixed = TRUE)), logical(1))),
      "every step builds cfg with load_config()")
old <- "\\b(FIG_DIR|TAB_DIR|OUT_DIR|RDS_DIR|DATA_DIR|BASE_DIR|CSV_FILES|SAMPLE_META|CLINICAL|SIGNATURES|PARAMS|QC_FLAGS|PATIENT_COLORS|PFS_GROUP_COLORS|CELLTYPE_COLORS|CELLTYPE_RULES|RAW_NAME_CORRECTIONS|CONTROL_MARKER_PATTERNS)\\b"
check(!any(grepl(old, unlist(lapply(c(steps, list.files(c("R", "code/utils"), "\\.R$", full.names = TRUE)), readLines)), perl = TRUE)),
      "no step or helper uses the old global names")

if (n_fail > 0) stop(n_fail, " test(s) failed")
cat("all tests passed\n")
