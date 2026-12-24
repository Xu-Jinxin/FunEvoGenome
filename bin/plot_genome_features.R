#!/usr/bin/env Rscript
# Rscript bin/plot_genome_features.R --tree species_rooted.nwk \
#   --data summary/genome.feature.summary.tsv --level family --out figure/fig3_genome_feature.pdf
# 在 R 中可直接 source 本文件，再调用下方的 plot_genome_features()。

# 1. 绘图设置。宽度和间距的单位都是 pt。
heat_width <- 34
heat_gap <- 6
heat_angle <- 45
rank_prefix <- c(phylum = "p__", class = "c__", order = "o__",
                 family = "f__", genus = "g__", species = "s__")

# 每行对应一列热图，依次指定含单位的表头、小数位、低值色和高值色。
feature <- function(title, digits, low, high) {
  list(title = title, digits = digits, colors = c(low, high))
}
heat_columns <- list(
  genome_size          = feature("Genome size (Mb)",   2, "#E2F0FC", "#205A92"),
  checkm2_completeness = feature("Completeness (%)",   1, "#EFE6F9", "#67418E"),
  gc_percentage        = feature("GC content (%)",     1, "#FCE7E1", "#A33833"),
  coding_density       = feature("Coding density (%)", 1, "#DDF3E9", "#12654C")
)
feature_names <- names(heat_columns)

# 2. 主流程。返回按树梢顺序排列的特征表和分类色块，方便核对。
plot_genome_features <- function(tree, dat, level, out = "figure/fig3_genome_feature.pdf",
                                 duplicates = "first", title = NULL) {
  level <- tolower(trimws(level))
  data <- align_features(tree, dat, level, duplicates)
  layout <- tree_layout(tree, data$taxon)
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  draw_features(data, level, layout, out, title)
  message("Saved ", out, " (", nrow(data), " tips, ", sum(data$matched), " matched)")
  invisible(list(data = data, blocks = layout$blocks))
}

# 3. 按 accession 匹配树梢，提取 GTDB 分类和数值。
clean_field <- function(x, extra = NULL) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("", "-", "na", "n/a", "nan", "null", "none", extra)] <- NA_character_
  x
}

extract_rank <- function(taxonomy, level) {
  prefix <- rank_prefix[[level]]
  parts <- strsplit(as.character(taxonomy), ";", fixed = TRUE)
  rank <- vapply(parts, function(lineage) {
    fields <- trimws(lineage)
    hit <- match(TRUE, startsWith(fields, prefix))
    substring(fields[hit], nchar(prefix) + 1L)
  }, character(1), USE.NAMES = FALSE)
  clean_field(rank, c("unclassified", "unknown"))
}

tip_labels <- function(organisms, tips) {
  labels <- gsub("[\r\n\t]+", " ", clean_field(organisms))
  shared <- !is.na(labels) & (duplicated(labels) | duplicated(labels, fromLast = TRUE))
  labels[shared] <- paste0(labels[shared], " [", tips[shared], "]")
  labels[is.na(labels)] <- tips[is.na(labels)]
  labels
}

align_features <- function(tree, dat, level, duplicates = "first") {
  if (!inherits(tree, "phylo") || length(tree$tip.label) < 2L)
    stop("Expected one Newick tree with at least two tips.")
  if (!level %in% names(rank_prefix))
    stop("Choose --level from ", paste(names(rank_prefix), collapse = ", "))
  if (!duplicates %in% c("first", "last", "error"))
    stop("--duplicates must be first, last or error.")

  # ape 读入的 Newick 标签可能仍带单引号。
  tips <- trimws(tree$tip.label)
  quoted <- startsWith(tips, "'") & endsWith(tips, "'") & !is.na(tips)
  tips[quoted] <- gsub("''", "'", sub("^'(.*)'$", "\\1", tips[quoted]), fixed = TRUE)
  if (anyNA(tips) || any(!nzchar(tips)) || anyDuplicated(tips))
    stop("Tree tips must have unique, nonempty accession labels.")

  required <- c("accession", "ncbi_organism_name", "gtdb_taxonomy", feature_names)
  if (anyDuplicated(names(dat))) stop("Repeated column names in the feature table.")
  missing <- setdiff(required, names(dat))
  if (length(missing)) stop("Missing feature columns: ", paste(missing, collapse = ", "))

  ids <- trimws(as.character(dat$accession))
  if (anyNA(ids) || any(!nzchar(ids))) stop("Empty accession in the feature table.")

  # GENOME_SUMMARY 先写 GTDB，再写 CheckM2。绘图时按策略选取一行完整记录。
  repeated <- intersect(ids[duplicated(ids)], tips)
  if (length(repeated)) {
    msg <- paste("Repeated accessions:", paste(head(repeated, 8L), collapse = ", "))
    if (duplicates == "error") stop(msg)
    warning(msg, ". Using the ", duplicates, " row per accession for this plot.", call. = FALSE)
  }
  rows <- seq_along(ids)
  if (duplicates == "last") rows <- rev(rows)
  idx <- rows[match(tips, ids[rows])]
  matched <- !is.na(idx)
  if (!any(matched)) stop("No tree tip matches the accession column. Check ID prefixes and versions.")
  if (any(!matched))
    warning("Missing table rows for ", sum(!matched), " tips: ",
            paste(head(tips[!matched], 8L), collapse = ", "), call. = FALSE)
  extra <- setdiff(ids, tips)
  if (length(extra)) message("Table accessions outside the tree: ", length(extra))

  # 未匹配的树梢保留空行，防止热图与树错位。
  plot_data <- as.data.frame(dat)[idx, required, drop = FALSE]
  plot_data$accession <- tips
  plot_data$matched <- matched
  plot_data$taxon <- extract_rank(plot_data$gtdb_taxonomy, level)
  plot_data$label <- tip_labels(plot_data$ncbi_organism_name, tips)

  for (field in feature_names) {
    raw <- clean_field(plot_data[[field]])
    values <- suppressWarnings(as.numeric(raw))
    bad <- !is.na(raw) & !is.finite(values)
    if (any(bad)) stop("Invalid ", field, " for ", tips[which(bad)[1]], ".")
    plot_data[[field]] <- values
  }
  plot_data$genome_size <- plot_data$genome_size / 1e6  # bp 转为 Mb
  plot_data
}

# 4. 计算树坐标和色块范围。同一分类若分散在不同分支，分别画块。
tree_layout <- function(tree, taxon) {
  lengths <- tree$edge.length
  if (any(!is.finite(lengths) | lengths < 0))
    stop("Branch lengths must be finite and nonnegative.")
  scaled <- any(lengths > 0)
  if (!scaled) tree$edge.length <- rep(1, nrow(tree$edge))
  x <- ape::node.depth.edgelength(tree)
  y <- ape::node.height(tree)

  # 从树梢向根遍历。只有全部子分支同属一个分类，才向上合并。
  edge <- ape::reorder.phylo(tree, "postorder")$edge
  parent <- rep(NA_integer_, length(x))
  parent[edge[, 2]] <- edge[, 1]
  children <- split(edge[, 2], edge[, 1])
  group <- c(taxon, rep(NA_character_, tree$Nnode))
  top <- bottom <- y
  for (node in unique(edge[, 1])) {
    kids <- children[[as.character(node)]]
    shared <- unique(group[kids])
    if (length(shared) == 1L) group[node] <- shared
    top[node] <- min(top[kids])
    bottom[node] <- max(bottom[kids])
  }

  # 取每个同类子树的最高节点，缺少分类的树梢各自成块。
  roots <- which(!is.na(group) & is.na(group[parent]))
  roots <- c(roots, which(is.na(taxon)))
  roots <- roots[order(top[roots])]
  start <- x[parent[roots]]
  start[is.na(start)] <- 0
  blocks <- data.frame(node = roots, taxon = group[roots], start = start,
                       top = top[roots], bottom = bottom[roots])
  list(x = x, y = y, parent = parent, blocks = blocks, scaled = scaled)
}

# 5. 用输出时的字体测量标签，按最长的名称决定页面宽度。
pdf_device <- function(path, width, height) {
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(path, width = width / 72, height = height / 72,
                         family = "sans", pointsize = 10, onefile = TRUE)
  } else {
    grDevices::pdf(path, width = width / 72, height = height / 72,
                   family = "Helvetica", pointsize = 10, useDingbats = FALSE)
  }
}

label_widths <- function(labels, taxa) {
  tmp <- tempfile(fileext = ".pdf")
  pdf_device(tmp, 600, 400)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  headers <- vapply(heat_columns, function(spec) spec$title, character(1))
  c(organism = max(strwidth(labels, units = "inches", cex = 0.85)),
    taxon = max(strwidth(taxa, units = "inches", cex = 0.8)),
    header = max(strwidth(headers, units = "inches", cex = 0.8, font = 2))) * 72
}

# 6. 绘制单列热图。每列按自己的有效值范围着色，缺失值显示为灰色短横线。
heat_column <- function(values, spec, x, y, step, top) {
  mid <- x + heat_width / 2
  right <- x + heat_width
  text(x + heat_width / 4, top - 11, spec$title, srt = heat_angle, adj = c(0, 0.5),
       cex = 0.8, font = 2, col = spec$colors[2])

  valid <- !is.na(values)
  present <- values[valid]
  labels <- rep("-", length(values))
  fill <- rep("#EDF0F2", length(values))
  if (length(present)) {
    labels[valid] <- formatC(present, digits = spec$digits, format = "f")
    shades <- grDevices::colorRampPalette(spec$colors, space = "Lab")(101)
    limits <- range(present)
    # 整列只有一个有效取值时使用色阶中点。
    index <- if (diff(limits) == 0) 51 else 1 + round(100 * (present - limits[1]) / diff(limits))
    fill[valid] <- shades[index]
  }

  # 深色单元格使用白字，浅色单元格使用深色字。
  rgb <- grDevices::col2rgb(fill) / 255
  luminance <- as.vector(c(0.2126, 0.7152, 0.0722) %*% (rgb ^ 2.2))
  ink <- ifelse(luminance < 0.205, "white", "#0F1D2B")
  ink[!valid] <- "#798491"
  rect(x, y - step / 2 + 0.25, right, y + step / 2 - 0.25, col = fill, border = NA)
  text(mid, y, labels, cex = 0.8, col = ink)
}

# 7. 组合进化树、分类背景和热图，所有图层共用同一组纵坐标。
draw_features <- function(dat, level, layout, out, title) {
  n <- nrow(dat)
  blocks <- layout$blocks
  taxa <- unique(blocks$taxon[!is.na(blocks$taxon)])
  block_labels <- blocks$taxon
  missing <- is.na(block_labels)
  block_labels[missing] <- ifelse(dat$matched[blocks$node[missing]], "Unclassified", "Unmatched")
  # 按分类取色，同一分类在不同分支上也使用相同的颜色。
  hue <- (198 + (match(blocks$taxon, taxa) - 1) * 137.508) %% 360
  accent <- grDevices::hcl(hue, c = 53, l = 55)
  shade <- grDevices::hcl(hue, c = 12, l = 94)
  accent[missing] <- "#AFBAC4"
  shade[missing] <- "#F1F3F5"

  # 从左到右依次排布树、名称、分类和四列热图。
  widths <- label_widths(dat$label, block_labels)
  left <- 22
  tree_w <- 204
  label_x <- left + tree_w + 12
  rank_x <- label_x + max(136, ceiling(widths[["organism"]])) + 19
  heat_x <- rank_x + max(91, ceiling(widths[["taxon"]])) + 16
  column_x <- seq(heat_x, by = heat_width + heat_gap, length.out = length(feature_names))
  names(column_x) <- feature_names
  step <- if (n < 25) 17 else 13.5
  # 根据最长表头旋转后的高度、宽度留白。
  angle <- heat_angle * pi / 180
  top <- ceiling(widths[["header"]] * sin(angle)) + 27
  header_right <- max(column_x) + heat_width / 4 + widths[["header"]] * cos(angle)
  bottom <- top + n * step
  width <- ceiling(max(max(column_x) + heat_width, header_right) + left)
  height <- ceiling(bottom + 32)

  pdf_device(out, width, height)
  on.exit(grDevices::dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "butt", col = "#1A3043")
  plot.new()
  plot.window(c(0, width), c(height, 0))
  if (!is.null(title)) text(left, 23, title, adj = 0, cex = 1.67, font = 2)
  text(c(left, label_x, rank_x), top - 13,
       c("Phylogeny", "NCBI organism name", paste("GTDB", level)), adj = 0, font = 2, cex = 0.94)

  x_scale <- tree_w / max(layout$x)
  x <- left + layout$x * x_scale
  row_y <- function(i) top + (i - 0.5) * step
  y <- row_y(layout$y)
  tip_y <- y[seq_len(n)]
  y0 <- row_y(blocks$top) - step / 2 + 0.5
  y1 <- row_y(blocks$bottom) + step / 2 - 0.5
  rect(left + blocks$start * x_scale, y0, heat_x - 5, y1, col = shade, border = NA)
  rect(rank_x - 8, y0, rank_x - 6, y1, col = accent, border = NA)
  text(rank_x, (y0 + y1) / 2, block_labels, adj = 0, cex = 0.8, col = "#263F50")

  # 圆点表示实际枝长的终点，虚线将树梢引向左对齐的名称。
  child <- which(!is.na(layout$parent))
  from <- layout$parent[child]
  segments(x[from], y[from], x[from], y[child], col = "#283F50", lwd = 0.98)
  segments(x[from], y[child], x[child], y[child], col = "#283F50", lwd = 0.98)
  tip_x <- x[seq_len(n)]
  segments(tip_x + 2, tip_y, label_x - 5, tip_y, lty = "13", lwd = 0.7, col = "#8395A0")
  points(tip_x, tip_y, pch = 16, cex = 0.43, col = "#243D4F")
  text(label_x, tip_y, dat$label, adj = 0, cex = 0.85)

  for (field in feature_names) {
    heat_column(dat[[field]], heat_columns[[field]], column_x[[field]], tip_y, step, top)
  }
  if (anyNA(dat[feature_names])) {
    text(label_x, bottom + 16, "Missing value  (-)", adj = 0, cex = 0.77, col = "#506174")
  }
  draw_scale_bar(layout, x_scale, left, bottom)
}

draw_scale_bar <- function(layout, x_scale, left, bottom) {
  if (layout$scaled) {
    tick <- max(layout$x) / 4
    magnitude <- 10 ^ floor(log10(tick))
    sizes <- c(1, 2, 5) * magnitude
    bar <- max(sizes[sizes <= tick * (1 + 1e-12)])
    xx <- left + c(0, bar * x_scale)
    segments(xx[1], bottom + 16, xx[2], bottom + 16, lwd = 1.1)
    segments(xx, bottom + 13, xx, bottom + 19, lwd = 1.1)
    text(xx[2] + 5, bottom + 16, paste(format(bar, digits = 3), "substitutions/site"),
         adj = 0, cex = 0.75, col = "#506174")
  } else {
    text(left, bottom + 16, "Topology only", adj = 0, cex = 0.78, col = "#506174")
  }
}

# 8. 命令行入口。
main <- function(args) {
  usage <- paste(
    "Usage: Rscript plot_genome_features.R --tree TREE.nwk --data TABLE.tsv --level RANK",
    "       [--out figure/fig3_genome_feature.pdf] [--duplicates first|last|error]",
    paste("Ranks:", paste(names(rank_prefix), collapse = ", ")), sep = "\n")
  if (any(args %in% c("-h", "--help"))) {
    cat(usage, "\n")
    return(invisible(NULL))
  }
  if (!length(args) || length(args) %% 2L) stop(usage, call. = FALSE)
  keys <- args[seq(1, length(args), 2)]
  required <- c("--tree", "--data", "--level")
  if (anyDuplicated(keys) || !all(required %in% keys) ||
      !all(keys %in% c(required, "--out", "--duplicates"))) stop(usage, call. = FALSE)
  opts <- list("--out" = "figure/fig3_genome_feature.pdf", "--duplicates" = "first")
  opts[keys] <- args[seq(2, length(args), 2)]
  if (!grepl("\\.pdf$", opts[["--out"]], ignore.case = TRUE)) stop("--out should name a PDF file.")
  if (!requireNamespace("ape", quietly = TRUE)) stop("Install the R package 'ape' to read Newick trees.")
  tree <- ape::read.tree(opts[["--tree"]])
  dat <- read.delim(opts[["--data"]], colClasses = "character", row.names = NULL,
                    quote = "", comment.char = "", check.names = FALSE, na.strings = "",
                    fileEncoding = "UTF-8-BOM")
  plot_genome_features(tree, dat, opts[["--level"]], opts[["--out"]], opts[["--duplicates"]])
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
