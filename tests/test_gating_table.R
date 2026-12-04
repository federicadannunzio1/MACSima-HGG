# =============================================================================
# Tests of tools/gating_table.R (gating tree <-> table). Run from the project root:
#   Rscript tests/test_gating_table.R
# Needs only the yaml package (no data).
# =============================================================================

source("tools/gating_table.R")

n_fail <- 0
check <- function(ok, what, detail = character()) {
  cat(if (ok) "PASS " else "FAIL ", what, "\n", sep = "")
  if (!ok) { n_fail <<- n_fail + 1; if (length(detail)) cat("     ", paste(detail, collapse = "\n      "), "\n") }
}
fails_with <- function(expr, pattern) {
  msg <- tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
  grepl(pattern, msg)
}

yaml_path <- "config/gating_tree.yaml"
gt  <- read_gating_tree(yaml_path)
tab <- gating_tree_to_table(gt)
nodes <- gating_nodes(gt)

# 1. Export: one row per node, in tree order, one column per marker.
check(identical(tab$id, nodes$id) && identical(tab$parent, nodes$parent),
      sprintf("export: %d rows = the nodes of the tree, same order and parents", nrow(tab)))
check(identical(setdiff(names(tab), c(TABLE_FIXED, TABLE_TAIL)), names(gt$markers)),
      "export: marker columns = `markers:` of the YAML, same order")

# 2. Round trip: export -> TSV file -> import into a copy of the YAML.
dir <- tempfile(); dir.create(dir)
tsv <- file.path(dir, "table.tsv"); yml <- file.path(dir, "gating_tree.yaml")
write_gating_table(tab, tsv)
invisible(file.copy(yaml_path, yml))
import_gating_table(tsv, yml)
gt2 <- read_gating_tree(yml)
nodes2 <- gating_nodes(gt2)
norm <- function(n) { n$gate <- NULL; n$markers <- NULL; n }   # marker order inside a gate may change
check(identical(norm(nodes), norm(nodes2)), "round trip: same nodes, parents, labels, png, MFI, deviations")
same_gate <- mapply(function(a, b) setequal(strsplit(a, ",")[[1]], strsplit(b, ",")[[1]]), nodes$markers, nodes2$markers)
check(all(same_gate), "round trip: same gate markers")
check(identical(gating_tree_to_table(gt2), tab), "round trip: the table exported again is identical")
cases <- read.delim("tests/fixtures/gating_cases.tsv", colClasses = "character")
pos <- lapply(setNames(names(gt$markers), names(gt$markers)), function(m)
  vapply(strsplit(cases$positive, ","), function(p) m %in% p, TRUE))
lab1 <- suppressMessages(apply_gating_tree(gt,  pos, nrow(cases)))
lab2 <- suppressMessages(apply_gating_tree(gt2, pos, nrow(cases)))
check(identical(lab1, lab2), sprintf("round trip: same labels on the %d cell profiles of gating_cases.tsv", nrow(cases)))
gt$tree <- NULL; gt2$tree <- NULL
check(identical(gt, gt2), "import: every section other than `tree` unchanged")
l1 <- readLines(yaml_path); l2 <- readLines(yml)
check(identical(l1[seq_len(which(l1 == "tree:"))], l2[seq_len(which(l2 == "tree:"))]),
      "import: the file before `tree:` unchanged, comments included")

# 3. Errors the import must catch, each with a message that names the row.
bad <- function(f) { t <- tab; t <- f(t); write_gating_table(t, tsv); file.copy(yaml_path, yml, overwrite = TRUE)
                     tryCatch({ import_gating_table(tsv, yml); "" }, error = function(e) conditionMessage(e)) }
check(grepl("not in `markers:`", bad(function(t) { t$OLIG2 <- ""; t })), "error: marker column not in `markers:`")
check(grepl("CD3 = 'pos'", bad(function(t) { t$CD3[t$id == "T"] <- "pos"; t })), "error: symbol other than + - o")
check(grepl("parent 'nowhere'", bad(function(t) { t$parent[2] <- "nowhere"; t })), "error: unknown parent")
check(grepl("not an earlier row", bad(function(t) t[c(2, 1, seq(3, nrow(t))), ])), "error: child before its parent")
check(grepl("duplicated id", bad(function(t) { t$id[3] <- t$id[2]; t })), "error: duplicated id")
check(grepl("rest = yes with markers", bad(function(t) { t$CD45[t$id == "nonimmune"] <- "-"; t })),
      "error: rest together with markers")
check(grepl("no marker and rest empty", bad(function(t) { t$CD45[t$id == "immune"] <- ""; t })),
      "error: row without gate")
check(grepl("label without colour", bad(function(t) { t$label[t$id == "NKT"] <- "NKT_new"; t })),
      "error: new label without a colour in `labels:`")
check(grepl("used by the pipeline missing.*: T_CD8$", bad(function(t) { t$parent[t$parent == "T_CD8"] <- "T_CD8x"; t$id[t$id == "T_CD8"] <- "T_CD8x"; t })),
      "error: node id read by the code renamed")
check(identical(readLines(yml), l1), "a failed import leaves the YAML unchanged")

# 4. CODE_NODE_IDS covers every node id the code passes to gating_labels_under().
src  <- unlist(lapply(list.files(c("code", "R"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE), readLines))
used <- unique(unlist(regmatches(src, gregexpr('gating_labels_under\\(GATING, "[^"]+"', src))))
used <- sub('.*"([^"]+)"$', "\\1", used)
check(length(used) > 0 && all(used %in% CODE_NODE_IDS), "CODE_NODE_IDS covers the ids read by the code",
      setdiff(used, CODE_NODE_IDS))

if (n_fail) { cat(n_fail, "check(s) failed\n"); quit(status = 1) }
cat("all gating table checks passed\n")
