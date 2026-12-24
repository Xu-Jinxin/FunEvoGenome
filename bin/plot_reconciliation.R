#!/usr/bin/env Rscript
# Rscript --vanilla bin/plot_alerax.R \
#   --tree data/starting_species_tree.newick --events data/totalSpeciesEventCounts.txt \
#   --data data/halo_family.tsv --top-n 10 \
#   --out figure/fig4_alerax.pdf --table figure/fig4_alerax.tsv
# 树和事件表来自同一次 ALErax 分析，根和内部节点的原始标签也要匹配。
# 非根内部节点按每个事件分别取前 --top-n 名（默认10），取并集作为高亮和柱状图节点。
# --min-tips 仅为兼容旧命令保留、不再参与筛选；--table 可选，导出所有分支及根节点。
# 也可在 R 中 source 本文件，调用 plot_alerax()，返回按 PDF 行序排列的分支表。

# 1. 两页共用的事件及配色。迁入次数取接收分支的 transfers_to。
event_titles <- c(origination = "Family origin", duplications = "Duplication",
                  transfers_to = "Transfer in", losses = "Loss")
event_colors <- c(origination = "#13756D", duplications = "#644BC1",
                  transfers_to = "#BD5B15", losses = "#AF3457")
# 第1页整合布局：树占左侧宽栏；Genome 与末端事件列做紧凑化。
# 非根内部节点的四联正向分组柱直接画在树上，四类事件共用同一个线性计数尺度。
focus_tree_left <- 28
focus_tree_width <- 460
focus_bar_height <- 28
focus_bar_width <- 3.0
focus_bar_step <- 3.3
tip_event_step <- 110
tip_event_bar_width <- 54
tip_value_gap <- 14
ink <- "#17364A"
muted <- "#506579"
accent <- "#10685F"
row_step <- 15.9  # 页面坐标和字号的单位均为 pt
row_y <- function(i) 151 + (i - 0.5) * row_step
count_text <- function(x) formatC(x, digits = 2, format = "f", big.mark = ",")

# 2. 读取 ALErax 事件表和可选的 GENOME_SUMMARY 表。保留标签中的前导零。
read_columns <- function(path, fields, sep) {
  dat <- read.table(path, header = TRUE, sep = sep, quote = if (sep == ",") '"' else "",
                    comment.char = "", colClasses = "character", row.names = NULL,
                    check.names = FALSE, strip.white = TRUE, na.strings = "",
                    fileEncoding = "UTF-8-BOM")
  names(dat) <- trimws(names(dat))
  if (anyDuplicated(names(dat))) stop("Repeated column names in ", path)
  missing <- setdiff(fields, names(dat))
  if (length(missing)) stop("Missing columns in ", path, " - ", paste(missing, collapse = ", "))
  dat[fields]
}

read_events <- function(path, labels) {
  fields <- c("species_label", "copies", names(event_titles))
  ev <- read_columns(path, fields, ",")
  ids <- trimws(ev$species_label)
  if (anyNA(ids) || any(!nzchar(ids))) stop("Empty species_label in ", path)
  if (anyDuplicated(ids)) stop("Repeated species_label in events - ", ids[anyDuplicated(ids)])
  missing <- setdiff(labels, ids)
  extra <- setdiff(ids, labels)
  if (length(missing) || length(extra)) {
    stop("Use the labelled species tree and events from the same ALErax run.",
         if (length(missing)) paste0("\nMissing from events - ", paste(head(missing), collapse = ", ")),
         if (length(extra)) paste0("\nMissing from tree - ", paste(head(extra), collapse = ", ")))
  }
  ev <- ev[match(labels, ids), -1, drop = FALSE]
  for (field in names(ev)) {
    value <- suppressWarnings(as.numeric(ev[[field]]))
    bad <- !is.finite(value) | value < 0
    if (any(bad)) stop("Missing or invalid ", field, " for ", labels[which(bad)[1]])
    ev[[field]] <- value
  }
  ev
}

genome_names <- function(path, tips, duplicates) {
  if (is.null(path)) return(tips)
  dat <- read_columns(path, c("accession", "ncbi_organism_name"), "\t")
  ids <- trimws(dat$accession)
  if (anyNA(ids) || any(!nzchar(ids))) stop("Empty accession in ", path)
  repeated <- intersect(ids[duplicated(ids)], tips)
  if (length(repeated)) {
    msg <- paste("Repeated accessions", paste(head(repeated), collapse = ", "))
    if (duplicates == "error") stop(msg)
    warning(msg, ". Using the ", duplicates, " record.", call. = FALSE)
  }
  rows <- seq_along(ids)
  if (duplicates == "last") rows <- rev(rows)
  idx <- rows[match(tips, ids[rows])]
  if (anyNA(idx)) warning(sum(is.na(idx)), " tips missing from metadata. Using accessions.",
                          call. = FALSE)
  label <- trimws(dat$ncbi_organism_name[idx])
  label[tolower(label) %in% c("", "-", "na", "n/a", "nan", "none", "null", "unknown")] <- NA_character_
  # NCBI organism name 相同时不再追加完整 accession；相邻的 Tip 编号已可区分行，
  # 不能识别的名称才回退到 accession。这同时缩短了 Genome 列。
  label[is.na(label)] <- tips[is.na(label)]
  label
}

# 3. 树、事件表和坐标均按 ape 的节点号索引。分支用其子节点标识，根单列。
prepare_branches <- function(tree, events, data, min_tips = 16L,
                             duplicates = "first", top_n = 10L) {
  if (!inherits(tree, "phylo") || length(tree$tip.label) < 2L || !ape::is.rooted(tree))
    stop("Expected a single rooted ALErax species tree with at least two tips.")
  n <- length(tree$tip.label)
  labels <- trimws(c(tree$tip.label, tree$node.label))
  quoted <- !is.na(labels) & startsWith(labels, "'") & endsWith(labels, "'")
  labels[quoted] <- gsub("''", "'", sub("^'(.*)'$", "\\1", labels[quoted]), fixed = TRUE)
  if (length(labels) != n + tree$Nnode || anyNA(labels) || any(!nzchar(labels)) ||
      anyDuplicated(labels))
    stop("Each tip and internal node, including the root, needs a unique ALErax label.")
  if (any(!is.finite(tree$edge.length) | tree$edge.length < 0))
    stop("Branch lengths must be finite and nonnegative.")
  scaled <- any(tree$edge.length > 0)
  if (!scaled) tree$edge.length <- rep(1, nrow(tree$edge))
  x <- ape::node.depth.edgelength(tree)
  y <- ape::node.height(tree)

  # 按图中从上到下的顺序编号，不翻转分支。B 编号稳定，不受 top-n 选择影响。
  tips <- order(y[seq_len(n)])
  root_candidates <- setdiff(seq.int(n + 1L, length(labels)), tree$edge[, 2])
  if (length(root_candidates) != 1L) stop("Could not identify one tree root.")
  root <- root_candidates[[1L]]
  internal <- setdiff(seq.int(n + 1L, length(labels)), root)
  internal <- internal[order(y[internal], internal)]
  id <- character(length(labels))
  id[tips] <- sprintf("%02d", seq_len(n))
  if (length(internal)) id[internal] <- sprintf("B%02d", seq_along(internal))
  id[root] <- "ROOT"

  # 后序遍历汇总每个子树覆盖的末端编号范围。
  edge <- ape::reorder.phylo(tree, "postorder")$edge
  parent <- rep(NA_integer_, length(labels))
  parent[edge[, 2]] <- edge[, 1]
  first <- last <- integer(length(labels))
  first[tips] <- last[tips] <- seq_len(n)
  children <- split(edge[, 2], edge[, 1])
  for (p in unique(edge[, 1])) {
    kids <- children[[as.character(p)]]
    first[p] <- min(first[kids])
    last[p] <- max(last[kids])
  }
  size <- last - first + 1L
  display <- rep(NA_character_, length(labels))
  display[seq_len(n)] <- genome_names(data, labels[seq_len(n)], duplicates)

  ev <- read_events(events, labels)
  delta <- with(ev, copies - copies[parent] - origination - duplications - transfers_to + losses)
  delta[abs(delta) <= 1e-6] <- 0  # 忽略浮点舍入误差，根没有父节点，保留 NA
  bad <- sum(delta != 0, na.rm = TRUE)
  if (bad) warning("Copy balance differs on ", bad, " of ", nrow(edge),
                   " branches. Check filtering and rounding in the events table.", call. = FALSE)

  type <- rep("internal", length(labels))
  type[seq_len(n)] <- "terminal"
  type[root] <- "root"
  branches <- data.frame(node_id = seq_along(labels), branch_id = id, type = type, species_label = labels,
                         parent_label = labels[parent], first_tip = first, last_tip = last,
                         tip_count = size, display_name = display, highlighted = FALSE,
                         ev, balance_error = delta, row.names = NULL, stringsAsFactors = FALSE)
  # 新筛选规则：只在非根内部枝中排名；每个事件独立取前 top_n 名后取并集。
  # 根没有入枝，不参与；tip_count 仅作为表格信息保留，不再参与高亮/画柱筛选。
  branch_fields <- names(event_titles)
  internal_rows <- which(branches$type == "internal")
  take <- min(as.integer(top_n), length(internal_rows))
  top_rows <- lapply(branch_fields, function(field) {
    ord <- order(-branches[[field]][internal_rows],
                 branches$branch_id[internal_rows])
    internal_rows[ord[seq_len(take)]]
  })
  names(top_rows) <- branch_fields
  union_rows <- sort(unique(unlist(top_rows, use.names = FALSE)))
  branches$highlighted <- seq_len(nrow(branches)) %in% union_rows
  branches$top_events <- vapply(seq_len(nrow(branches)), function(i) {
    hit <- branch_fields[vapply(top_rows, function(rows) i %in% rows, logical(1))]
    paste(hit, collapse = ";")
  }, character(1))
  list(branches = branches, tips = tips, internal = internal, root = root, edge = tree$edge,
       x = 30 + 233 * x / max(x), y = row_y(y), scaled = scaled, bad = bad,
       top_n = as.integer(top_n), selected = branches$branch_id[branches$highlighted])
}

# 4. 图形组件。所有元素共用同一套坐标，左上角为原点。
put_text <- function(x, y, label, size = 9, color = ink, font = 1, align = 0) {
  text(x, y, label, adj = c(align, 0.5), cex = size / 10, col = color, font = font)
}

badge <- function(x, y, id) {
  half <- pmax(13, strwidth(id, font = 2, cex = 0.83) / 2 + 4)
  rect(x - half, y - 6, x + half, y + 6, col = ink, border = NA)
  put_text(x, y, id, 8.3, "white", 2, 0.5)
}

# 同类事件两页用同一数值范围。根节点没有对应入枝，不参与定标。
draw_events <- function(dat, columns, limits, left, step, bar_width, label_right = NULL) {
  y <- row_y(seq_len(nrow(dat)))
  for (i in seq_along(columns)) {
    field <- columns[i]
    color <- event_colors[[field]]
    upper <- limits[[field]]
    x <- left + (i - 1) * step
    put_text(x, 117, event_titles[[field]], 11, color, 2)
    put_text(x, 132, paste("0 to", format(upper, big.mark = ",", scientific = FALSE)), 9, muted)
    if (!length(y)) next
    values <- dat[[field]]
    rect(x, y - 3.3, x + bar_width, y + 3.3, col = "#E0E9EF", border = NA)
    rect(x, y - 3.3, x + bar_width * values / upper, y + 3.3, col = color, border = NA)
    label_x <- if (is.null(label_right)) x + bar_width + 53 else x + label_right
    put_text(label_x, y, count_text(values), align = 1)
  }
}

# 第1页左栏：树和内部节点四联柱共同绘制；不在第1页标注 B 编号，右侧仍按行对齐末端数据。
draw_tree_with_internal_bars <- function(layout) {
  b <- layout$branches
  fields <- names(event_titles)
  focus <- b[b$type == "internal" & b$highlighted, , drop = FALSE]
  n_focus <- nrow(focus)

  x <- focus_tree_left +
    (layout$x - min(layout$x)) * focus_tree_width / diff(range(layout$x))
  y <- layout$y
  parent <- layout$edge[, 1]
  child <- layout$edge[, 2]
  segments(x[parent], y[parent], x[parent], y[child],
           col = "#45677A", lwd = 1.2)
  segments(x[parent], y[child], x[child], y[child],
           col = "#45677A", lwd = 1.2)

  tip_nodes <- which(b$type == "terminal")
  points(x[tip_nodes], y[tip_nodes], pch = 16, cex = 0.47, col = "#45677A")
  segments(x[tip_nodes] + 3, y[tip_nodes],
           focus_tree_left + focus_tree_width + 5, y[tip_nodes],
           col = "#849EAD", lty = "13", lwd = 0.6)

  # 四类事件都按正向计数从节点基线向上画，左右并排，使用同一个线性尺度。
  values <- as.matrix(focus[, fields, drop = FALSE])
  max_count <- if (n_focus) max(values) else 0
  if (is.finite(max_count) && max_count > 0) {
    for (i in seq_len(n_focus)) {
      node <- focus$node_id[i]
      xx <- x[node]
      yy <- y[node]
      for (j in seq_along(fields)) {
        value <- values[i, j]
        if (value <= 0) next
        h <- focus_bar_height * value / max_count
        centre <- xx + (j - (length(fields) + 1) / 2) * focus_bar_step
        rect(centre - focus_bar_width / 2, yy - h,
             centre + focus_bar_width / 2, yy,
             col = event_colors[[fields[j]]], border = NA)
      }
    }
  }

  invisible(max_count)
}

# 5. 两页 PDF。第一页左栏对齐树梢并整合内部节点分组柱，右栏是末端分支；第二页按内部分支的纵坐标排序。
draw_alerax <- function(layout, min_tips, sources, out) {
  b <- layout$branches
  top_n <- layout$top_n
  total_pages <- 2L
  tips <- b[layout$tips, ]
  inner <- b[layout$internal, ]
  root <- b[layout$root, ]
  n <- nrow(tips)
  m <- nrow(inner)
  fields <- names(event_titles)
  show_origin <- any(tips$origination > 0)
  tip_fields <- if (show_origin) fields else setdiff(fields, "origination")
  limits <- vapply(fields, function(field) {
    high <- max(b[[field]][-layout$root])
    if (high == 0) 1 else max(pretty(c(0, high), n = 5))
  }, numeric(1))

  # 紧凑第1页：树从233 pt加宽到460 pt；Genome列取自实际名称而非accession后缀；
  # 末端事件列每列由148 pt收窄到110 pt（柱轨81→54 pt），页面总宽保持1080 pt。
  tip_id_x <- focus_tree_left + focus_tree_width + 10
  genome_left <- tip_id_x + 28
  name_width <- 202 + 5 * max(0, max(nchar(tips$display_name, type = "width")) - 44)
  bar_left <- genome_left + name_width + 8
  width <- max(1080, bar_left + tip_event_step * length(tip_fields) + 14)
  height <- ceiling(max(247 + row_step * n, 278 + row_step * max(1, m)))
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(out, width / 72, height / 72, pointsize = 10, family = "sans",
                         onefile = TRUE, bg = "white")
  } else {
    grDevices::pdf(out, width / 72, height / 72, pointsize = 10, family = "Helvetica",
                   onefile = TRUE, useDingbats = FALSE)
  }
  on.exit(grDevices::dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "butt")

  rule <- function(y) segments(28, y, width - 28, y, col = "#D5E1E6", lwd = 0.7)
  stripes <- function(left, y, color = "#F2F6F8") {
    if (length(y)) rect(left, y - row_step / 2, width - 28, y + row_step / 2,
                        col = color, border = NA)
  }
  page <- function(number, title, subtitle, rows, left) {
    plot.new()
    plot.window(c(0, width), c(height, 0))
    put_text(28, 23, "ALERAX     /     GENE FAMILY RECONCILIATION", 10, accent, 2)
    put_text(width - 28, 23, sprintf("%02d   /   %02d", number, total_pages), 10, muted, 2, 1)
    put_text(28, 52, title, 23, ink, 2)
    put_text(28, 80, subtitle, 12, muted)
    rule(97)
    rule(144)
    stripes(left, row_y(2 * seq_len(rows %/% 2)))
  }

  # 第 1 页
  page(1, sprintf("Terminal branches  /  %d genomes", n),
       sprintf(paste("One row per terminal branch. Tree bars mark the union of the top %d branches",
                     "per event among non-root internal nodes. Page 2 lists all internal branches."),
               top_n), n, tip_id_x - 8)
  put_text(28, 118, "Species tree", 11, ink, 2)
  put_text(28, 132, if (layout$scaled) "Input branch lengths" else "Topology only", 9, muted)
  # 树内部分组柱的图例放在 Species tree 与 Tip 之间，颜色与第2页事件一致。
  legend_x <- 126
  for (field in fields) {
    rect(legend_x, 114, legend_x + 9, 123, col = event_colors[[field]], border = NA)
    put_text(legend_x + 13, 119, event_titles[[field]], 9.2, event_colors[[field]], 2)
    legend_x <- legend_x + 13 + strwidth(event_titles[[field]], font = 2, cex = 0.92) + 15
  }
  put_text(tip_id_x, 118, "Tip", 11, ink, 2)
  put_text(genome_left, 118, "Genome", 11, ink, 2)
  put_text(genome_left, 132, "NCBI name; accession only if missing", 9, muted)
  max_internal <- draw_tree_with_internal_bars(layout)
  y <- row_y(seq_len(n))
  put_text(tip_id_x, y, tips$branch_id, 9, muted)
  label_width <- strwidth(tips$display_name, font = 3, cex = 0.935)
  put_text(genome_left, y, tips$display_name, 9.35 * pmin(1, name_width / label_width), font = 3)
  draw_events(tips, tip_fields, limits, bar_left, tip_event_step, tip_event_bar_width,
              label_right = tip_event_step - tip_value_gap)

  rule(height - 84)
  note <- if (show_origin) {
    sprintf("Family origins are shown for all %d terminal branches.", n)
  } else {
    sprintf(paste("All %d terminal branches have zero inferred family origins in this table.",
                  "The origin column is shown on page 2."), n)
  }
  put_text(28, height - 66, note, 11, accent, 2)
  put_text(28, height - 45,
           sprintf(paste("Tree bars: four positive counts grouped side by side on one common linear scale (0 to %s events; not stacked).",
                         "Right: separate linear scale per terminal event, shared across pages."),
                   format(max_internal, big.mark = ",", scientific = FALSE)),
           10.2, muted)
  source_line <- paste0("Source    ", paste(basename(sources), collapse = "   /   "))
  put_text(28, height - 23, source_line,
           9.8 * min(1, (width - 56) / strwidth(source_line, cex = 0.98)), muted)

  # 第 2 页
  page(2, sprintf("Internal branches  /  %d %s", m, if (m == 1) "lineage" else "lineages"),
       paste("Tip ranges refer to page 1. B IDs label branches entering the indicated clade.",
             "The root is listed separately below."), m, 28)
  put_text(29, 119, "ID", 11, ink, 2)
  put_text(80, 119, "Tip range", 11, ink, 2)
  put_text(194, 119, "Count", 10, ink, 2, 1)
  put_text(304, 119, "Copies", 11, ink, 2, 1)
  put_text(304, 132, "At child node", 9, muted, align = 1)
  if (m) {
    y <- row_y(seq_len(m))
    mark <- inner$highlighted
    stripes(28, y[mark], "#E4F4F1")
    if (any(!mark)) put_text(43, y[!mark], inner$branch_id[!mark], 9.1, ink, 2, 0.5)
    if (any(mark)) badge(43, y[mark], inner$branch_id[mark])
    put_text(81, y, sprintf("%02d - %02d", inner$first_tip, inner$last_tip), 9.1)
    put_text(194, y, inner$tip_count, 9.1, muted, align = 1)
    put_text(304, y, count_text(inner$copies), 9.1, align = 1)
  } else {
    put_text(28, row_y(1), "This tree has no non-root internal branches.", 10, muted)
  }
  step <- (width - 352) / 4
  draw_events(inner, fields, limits, 340, step, step - 77)

  rule(height - 119)
  rect(28, height - 108, width - 28, height - 71, col = "#F2F6F8", border = NA)
  put_text(40, height - 90, "Root", 12, ink, 2)
  summary <- paste0("Tips 01 - ", sprintf("%02d", n), "      |      Copies   ", count_text(root$copies),
                    "      |      Family origins   ", count_text(root$origination),
                    "      |      Duplications   ", count_text(root$duplications))
  put_text(104, height - 90, summary, 11, ink, 2)
  put_text(28, height - 52, paste("Copies at child node = copies at parent node + origins",
                                 "+ duplications + transfers in - losses."), 11, accent, 2)
  status <- if (layout$bad) {
    sprintf("The identity fails on %d of %d branches.", layout$bad, n + m)
  } else {
    sprintf("The identity holds on all %d branches.", n + m)
  }
  put_text(28, height - 30, paste(status, "Incoming transfers use transfers_to.",
                                 "Displayed values are rounded to two decimals."),
           10.5, if (layout$bad) event_colors[["losses"]] else muted)

}

# 6. 主函数和命令行入口。只读原始结果，不重新计算协调事件。
plot_alerax <- function(tree, events, data = NULL, out = "figure/fig4_alerax.pdf",
                        table = NULL, min_tips = 16L, duplicates = "first",
                        top_n = 10L) {
  if (!requireNamespace("ape", quietly = TRUE)) stop("Install the R package 'ape'.")
  # min_tips 仍被接受以兼容旧命令，但不再限制任何节点。
  if (!grepl("^[0-9]+$", min_tips)) stop("--min-tips must be a positive integer.")
  min_tips <- suppressWarnings(as.integer(min_tips))
  if (is.na(min_tips) || min_tips < 1L) stop("--min-tips must be a positive integer.")
  if (!grepl("^[0-9]+$", top_n)) stop("--top-n must be a positive integer.")
  top_n <- suppressWarnings(as.integer(top_n))
  if (is.na(top_n) || top_n < 1L) stop("--top-n must be a positive integer.")
  if (!duplicates %in% c("first", "last", "error")) stop("--duplicates must be first, last or error.")
  if (!grepl("\\.pdf$", out, ignore.case = TRUE)) stop("--out should name a PDF file.")
  inputs <- c(tree, events, data)
  outputs <- c(out, table)
  for (path in inputs) if (!file.exists(path)) stop("File not found - ", path)
  for (path in outputs) {
    if (!nzchar(path) || dir.exists(path)) stop("Invalid output path - ", path)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  }
  paths <- file.path(normalizePath(dirname(outputs), mustWork = TRUE), basename(outputs))
  paths[file.exists(outputs)] <- normalizePath(outputs[file.exists(outputs)])
  if (anyDuplicated(paths) || any(paths %in% normalizePath(inputs)))
    stop("Use different paths for input files, PDF and TSV.")

  layout <- prepare_branches(ape::read.tree(tree), events, data, min_tips, duplicates, top_n)
  draw_alerax(layout, min_tips, inputs, out)
  mapping <- layout$branches[c(layout$tips, layout$internal, layout$root), ]
  message("Saved ", out, " (", length(layout$tips), " terminal branches, ",
          length(layout$internal), " internal branches, ", sum(mapping$highlighted), " highlighted)")
  if (!is.null(table)) {
    write.table(mapping, file = table, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
    message("Saved ", table)
  }
  invisible(mapping)
}

main <- function(args) {
  usage <- paste(
    "Usage: Rscript --vanilla bin/plot_alerax.R --tree starting_species_tree.newick",
    "       --events totalSpeciesEventCounts.txt [--data genome.feature.summary.tsv]",
    "       [--out figure/fig4_alerax.pdf] [--table branches.tsv]",
    "       [--top-n 10] [--duplicates first|last|error]",
    "Use the labelled tree and comma-separated table from the same ALErax run.",
    "The optional metadata TSV needs accession and ncbi_organism_name.",
    "Omit --data to display accessions. Duplicate accessions default to the first record.",
    "Non-root internal branches are ranked separately for each of the four events;",
    "the union of the top --top-n (default 10) receives numbered badges and grouped bars.",
    "--min-tips is accepted only for compatibility and is ignored.",
    "--table optionally saves the full ID, count and top-events mapping.",
    sep = "\n")
  if (any(args %in% c("--help", "-h"))) {
    cat(usage, "\n")
    return(invisible(NULL))
  }
  if (!length(args) || length(args) %% 2) stop(usage, call. = FALSE)
  keys <- args[seq(1, length(args), 2)]
  values <- args[seq(2, length(args), 2)]
  valid <- c("--tree", "--events", "--data", "--out", "--table", "--min-tips",
             "--duplicates", "--top-n")
  if (!all(c("--tree", "--events") %in% keys) || anyDuplicated(keys) ||
      any(!keys %in% valid) || any(startsWith(values, "--")) || any(!nzchar(values)))
    stop(usage, call. = FALSE)
  names(values) <- chartr("-", "_", substring(keys, 3))
  do.call(plot_alerax, as.list(values))
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
