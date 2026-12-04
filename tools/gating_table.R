# =============================================================================
# gating_table.R — the gating tree as a table, and back
#
# A table is easier to read and edit than the YAML for someone who does not write code: one row
# per population, one column per gating marker. config/gating_tree.yaml stays the single source;
# the table goes out, comes back edited, and is imported into the YAML (the diff is reviewed).
#
# Usage, from the project root:
#   Rscript tools/gating_table.R export config/gating_tree.yaml gating_table.tsv
#   Rscript tools/gating_table.R import gating_table.tsv config/gating_tree.yaml
#
# Table (tab-separated; Excel: "Text (Tab delimited)"), one row per node, parents before children:
#   id        unique name of the population (no spaces)
#   parent    id of an earlier row, or "root"
#   label     cell type given to the cells of this node (empty: no label of its own)
#   png       population of the reference diagram (empty: none)
#   rest      "yes": all cells of the parent not taken by the earlier rows with the same parent
#   <marker>  one column per marker of `markers:` in the YAML:
#               +  must be positive     -  must be negative
#               o  at least one of the "o" markers of the row must be positive
#               empty: not used
#   mfi                 markers read as MFI in this population, comma-separated
#   deviation_diagram   what the diagram says, when the node differs from it
#   deviation_reason    why
# Rows with the same parent are applied in the order written: where they overlap, the later one wins.
# A marker column that is not in `markers:` stops the import: add it there first, with its feature name.
# Import replaces only the `tree:` section (its comments are lost); every other section is kept.
# =============================================================================

source("code/utils/gating_tree.R")

TABLE_FIXED <- c("id", "parent", "label", "png", "rest")
TABLE_TAIL  <- c("mfi", "deviation_diagram", "deviation_reason")
SYMBOL      <- c(pos = "+", neg = "-", any = "o")
# Node ids the steps read by name (gating_labels_under() in 06, 07 and 07b); tests/test_gating_table.R
# checks that this list covers every id written in the code. Plus `immune_fallback: node` of the YAML.
CODE_NODE_IDS <- c("immune", "T_CD8", "myeloid", "Neutrophil", "CD31neg_CD34neg")

# Tree -> data frame (one row per node, depth-first, siblings in order).
gating_tree_to_table <- function(gt) {
  mk <- names(gt$markers)
  rows <- list()
  walk <- function(nodes, parent) {
    for (nd in nodes) {
      r <- c(id = nd$id, parent = parent, label = nd$label %||% "", png = nd$png %||% "",
             rest = if (isTRUE(nd$gate$rest)) "yes" else "")
      cells <- setNames(rep("", length(mk)), mk)
      for (k in names(SYMBOL)) for (m in nd$gate[[k]]) {
        if (!m %in% mk) stop("node ", nd$id, ": gate marker ", m, " not in `markers`")
        if (cells[m] != "") stop("node ", nd$id, ": marker ", m, " in two gate keys")
        cells[m] <- SYMBOL[[k]]
      }
      tail <- c(mfi = paste(nd$mfi, collapse = ","),
                deviation_diagram = nd$deviation$diagram %||% "",
                deviation_reason  = nd$deviation$reason %||% "")
      rows[[length(rows) + 1]] <<- c(r, cells, tail)
      walk(nd$children, nd$id)
    }
  }
  walk(gt$tree, "root")
  as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
}

# Data frame -> list of nodes (the `tree` of the YAML). Stops with every problem found.
gating_table_to_tree <- function(tab, markers) {
  tab[] <- lapply(tab, function(x) { x <- trimws(as.character(x)); x[is.na(x)] <- ""; x })
  errs <- character()
  miss <- setdiff(c(TABLE_FIXED, TABLE_TAIL), names(tab))
  if (length(miss)) stop("table: missing column ", paste(miss, collapse = ", "))
  mk <- setdiff(names(tab), c(TABLE_FIXED, TABLE_TAIL))
  unknown <- setdiff(mk, markers)
  if (length(unknown)) errs <- c(errs, paste0("marker column not in `markers:` of the YAML (add it there first): ",
                                              paste(unknown, collapse = ", ")))
  ids <- tab$id
  if (any(ids == "")) errs <- c(errs, paste("row", which(ids == ""), ": empty id"))
  if (any(grepl("[^A-Za-z0-9_]", ids))) errs <- c(errs, paste("id with characters other than letters, digits, _:",
                                                              ids[grepl("[^A-Za-z0-9_]", ids)]))
  if (anyDuplicated(ids)) errs <- c(errs, paste("duplicated id:", unique(ids[duplicated(ids)])))
  for (i in seq_len(nrow(tab))) {
    p <- tab$parent[i]
    if (p != "root" && !p %in% ids[seq_len(i - 1)]) {
      errs <- c(errs, sprintf("row %d (%s): parent '%s' is not an earlier row", i, ids[i], p))
    }
    v <- unlist(tab[i, mk, drop = TRUE], use.names = TRUE)
    bad <- v[!v %in% c("", SYMBOL)]
    if (length(bad)) errs <- c(errs, sprintf("row %d (%s): %s = '%s' (use +, -, o or empty)",
                                             i, ids[i], names(bad), bad))
    if (!tab$rest[i] %in% c("", "yes")) errs <- c(errs, sprintf("row %d (%s): rest = '%s' (use yes or empty)",
                                                                i, ids[i], tab$rest[i]))
    if (tab$rest[i] == "yes" && any(v != "")) errs <- c(errs, sprintf("row %d (%s): rest = yes with markers", i, ids[i]))
    if (tab$rest[i] == "" && all(v == "")) errs <- c(errs, sprintf("row %d (%s): no marker and rest empty", i, ids[i]))
  }
  if (length(errs)) stop("gating table:\n  ", paste(errs, collapse = "\n  "))

  node <- function(i) {
    nd <- list(id = tab$id[i])
    if (tab$png[i] != "") nd$png <- tab$png[i]
    if (tab$rest[i] == "yes") {
      nd$gate <- list(rest = TRUE)
    } else {
      v <- unlist(tab[i, mk, drop = TRUE], use.names = TRUE)
      g <- lapply(SYMBOL, function(s) as.list(names(v)[v == s]))   # lists: written as YAML sequences
      nd$gate <- g[lengths(g) > 0]
    }
    if (tab$label[i] != "") nd$label <- tab$label[i]
    if (tab$mfi[i] != "") nd$mfi <- as.list(trimws(strsplit(tab$mfi[i], ",")[[1]]))
    if (tab$deviation_diagram[i] != "" || tab$deviation_reason[i] != "") {
      nd$deviation <- list(diagram = tab$deviation_diagram[i], reason = tab$deviation_reason[i])
    }
    kids <- which(tab$parent == tab$id[i])
    if (length(kids)) nd$children <- lapply(kids, node)
    nd
  }
  lapply(which(tab$parent == "root"), node)
}

read_gating_table <- function(path) {
  read.delim(path, colClasses = "character", check.names = FALSE, na.strings = character(), quote = "")
}

write_gating_table <- function(tab, path) {
  write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
}

# Replace the `tree:` section of the YAML file (from the line "tree:" to the next line that starts
# at column 0) with `tree`, keep the rest of the file as it is, and check the result.
import_gating_table <- function(table_path, yaml_path) {
  lines <- readLines(yaml_path)
  gt    <- yaml::read_yaml(yaml_path)
  tree  <- gating_table_to_tree(read_gating_table(table_path), names(gt$markers))
  start <- which(lines == "tree:")
  if (length(start) != 1) stop(yaml_path, ": expected one line 'tree:'")
  after <- which(seq_along(lines) > start & grepl("^[^ ]", lines))
  end   <- if (length(after)) after[1] - 1 else length(lines)
  while (end > start && lines[end] == "") end <- end - 1
  block <- yaml::as.yaml(list(tree = tree), indent.mapping.sequence = TRUE, line.sep = "\n")
  block <- strsplit(sub("\n$", "", block), "\n")[[1]]
  out <- c(lines[seq_len(start - 1)], block, lines[seq_along(lines) > end])
  tmp <- tempfile(fileext = ".yaml")
  writeLines(out, tmp)
  gt_new <- read_gating_tree(tmp)  # stops if the new tree is not valid (labels, markers, ids)
  miss <- setdiff(c(CODE_NODE_IDS, gt$immune_fallback$node), gating_nodes(gt_new)$id)
  if (length(miss)) stop("gating table: node id used by the pipeline missing (keep it or change the code): ",
                         paste(miss, collapse = ", "))
  invisible(file.copy(tmp, yaml_path, overwrite = TRUE))
  invisible(tree)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 3 || !args[1] %in% c("export", "import")) {
    stop("usage: Rscript tools/gating_table.R export <gating_tree.yaml> <table.tsv>\n",
         "       Rscript tools/gating_table.R import <table.tsv> <gating_tree.yaml>")
  }
  if (args[1] == "export") {
    tab <- gating_tree_to_table(read_gating_tree(args[2]))
    write_gating_table(tab, args[3])
    message("written ", args[3], ": ", nrow(tab), " populations, ", ncol(tab) - 8, " markers")
  } else {
    tree <- import_gating_table(args[2], args[3])
    message("tree of ", args[3], " replaced from ", args[2], "; review the diff (git diff ", args[3], ")")
  }
}
