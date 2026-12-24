#!/usr/bin/env Rscript
# Rscript bin/plot_continuous_trait.R --tree data/halo_family.nwk \
#   --data data/halo_family.tsv --trait temperature_optimum --level family
# R 中可用 result <- plot_continuous_trait(tree, dat, trait = "gc_percentage")。

# 1. 默认性状和图例。其他连续变量也可按 TSV 列名指定，保留输入单位。
continuous_labels <- c(
  gc_percentage = "GC content (%)", genome_size = "Genome size (bp)",
  coding_density = "Coding density (%)",
  checkm2_completeness = "Completeness (%)", checkm2_contamination = "Contamination (%)",
  temperature_optimum = "Optimum temperature (°C)",
  temperature_min = "Minimum temperature (°C)", temperature_max = "Maximum temperature (°C)",
  salinity_optimum = "Optimum salinity (%)",
  salinity_min = "Minimum salinity (%)", salinity_max = "Maximum salinity (%)",
  ph_optimum = "Optimum pH", ph_min = "Minimum pH", ph_max = "Maximum pH"
)
# 蓝—紫—橙红渐变，降低中间数值的灰感。
continuous_colors <- c("#0067C5", "#8B2BE2", "#E64A19")
continuous_ranks <- c(phylum = "p__", class = "c__", order = "o__",
                      family = "f__", genus = "g__", species = "s__")

# 2. 主流程。返回按树梢排序的数据、各祖先节点估计值和 95% 置信区间。
plot_continuous_trait <- function(tree, dat, trait = "gc_percentage", level = "family",
                                  out = NULL, duplicates = "first", colors = continuous_colors) {
  if (!requireNamespace("ape", quietly = TRUE)) stop("Please install the R package 'ape'.")
  level <- tolower(trimws(level))
  if (!level %in% names(continuous_ranks))
    stop("Choose --level from ", paste(names(continuous_ranks), collapse = ", "))
  if (trait %in% c("accession", "gtdb_taxonomy", "ncbi_organism_name", "oxygen"))
    stop("--trait must name a numeric column, not ", trait, ".")
  if (is.null(out)) {
    file_trait <- gsub("[^[:alnum:]_.-]", "_", trait)
    out <- sprintf("figure/fig3_tree_%s_%s.pdf", file_trait, level)
  }
  if (!grepl("\\.pdf$", out, ignore.case = TRUE)) stop("--out should name a PDF file.")

  tree <- check_continuous_tree(tree)
  tips <- match_continuous(tree$tip.label, dat, trait, duplicates, level)
  fit <- estimate_continuous(tree, tips)
  blocks <- continuous_blocks(tree, tips)
  label <- if (trait %in% names(continuous_labels)) continuous_labels[[trait]] else trait
  draw_continuous_tree(tree, tips, fit$nodes, label, colors, out, blocks, level)
  message("Saved ", out, " (", sum(!is.na(tips$value)), "/", nrow(tips),
          " tips with ", trait, ", ", tree$Nnode, " internal nodes, ", fit$method, ")")
  invisible(list(tips = tips, nodes = fit$nodes, method = fit$method, blocks = blocks))
}

# 3. 检查树结构。布朗运动模型按枝长加权。
check_continuous_tree <- function(tree) {
  if (!inherits(tree, "phylo") || length(tree$tip.label) < 2L)
    stop("Expected one Newick tree with at least two tips.")
  if (!ape::is.rooted(tree) || !ape::is.binary(tree) || tree$Nnode != length(tree$tip.label) - 1L)
    stop("Continuous reconstruction requires a rooted, fully bifurcating tree.")
  lengths <- tree$edge.length
  if (length(lengths) != nrow(tree$edge) || any(!is.finite(lengths) | lengths <= 0))
    stop("Continuous reconstruction needs finite, positive branch lengths.")

  # ape 可能保留 Newick 标签外围的单引号。
  ids <- trimws(tree$tip.label)
  quoted <- !is.na(ids) & startsWith(ids, "'") & endsWith(ids, "'")
  ids[quoted] <- gsub("''", "'", sub("^'(.*)'$", "\\1", ids[quoted]), fixed = TRUE)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Tree tip accessions must be nonempty and unique.")
  tree$tip.label <- ids
  tree
}

continuous_text <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("", "-", "na", "n/a", "nan", "null", "none")] <- NA_character_
  x
}

# 4. 以树梢为准匹配整行。支持 GENOME_SUMMARY 的 accession 列和旧脚本读取的行名。
match_continuous <- function(ids, dat, trait, duplicates, level = "family") {
  if (!duplicates %in% c("first", "last", "error")) stop("Use --duplicates first, last or error.")
  if (anyDuplicated(names(dat))) stop("Repeated column names in the trait table.")
  if (!"accession" %in% names(dat) && !is.null(rownames(dat)) &&
      !identical(rownames(dat), as.character(seq_len(nrow(dat))))) dat$accession <- rownames(dat)
  required <- c("accession", "ncbi_organism_name", trait)
  missing <- setdiff(required, names(dat))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

  key <- trimws(as.character(dat$accession))
  if (anyNA(key) || any(!nzchar(key))) stop("Empty accession in the trait table.")
  repeated <- intersect(key[duplicated(key)], ids)
  if (length(repeated)) {
    msg <- paste("Repeated accessions:", paste(head(repeated, 8), collapse = ", "))
    if (duplicates == "error") stop(msg)
    warning(msg, ". Using the ", duplicates, " row per accession.", call. = FALSE)
  }
  rows <- seq_along(key)
  if (duplicates == "last") rows <- rev(rows)
  idx <- rows[match(ids, key[rows])]
  if (all(is.na(idx))) stop("No tree tip matches the accession column.")
  if (anyNA(idx)) warning("Unmatched tips: ", paste(head(ids[is.na(idx)], 8), collapse = ", "),
                          ". Keeping their values missing.", call. = FALSE)
  extra <- setdiff(key, ids)
  if (length(extra)) message("Table accessions outside the tree: ", length(extra))

  raw <- continuous_text(dat[[trait]][idx])
  value <- suppressWarnings(as.numeric(raw))
  bad <- !is.na(raw) & !is.finite(value)
  if (any(bad)) {
    i <- which(bad)[1]
    stop("Invalid numeric value for ", trait, " at ", ids[i], ": ", raw[i])
  }
  if (sum(!is.na(value)) < 2L) stop("At least two tips must have a numeric value for ", trait, ".")
  if (anyNA(value)) message("Tips with missing ", trait, ": ", sum(is.na(value)))
  label <- continuous_text(dat$ncbi_organism_name[idx])
  shared <- !is.na(label) & (duplicated(label) | duplicated(label, fromLast = TRUE))
  label[shared] <- paste0(label[shared], " [", ids[shared], "]")
  label[is.na(label)] <- ids[is.na(label)]

  # 分类、物种名和性状取自同一行，保留未匹配的树梢。
  if (!"gtdb_taxonomy" %in% names(dat)) {
    warning("No gtdb_taxonomy column. Matched tips will be unclassified.", call. = FALSE)
    dat$gtdb_taxonomy <- NA_character_
  }
  prefix <- continuous_ranks[[level]]
  lineage <- strsplit(as.character(dat$gtdb_taxonomy[idx]), ";", fixed = TRUE)
  taxon <- vapply(lineage, function(parts) {
    fields <- trimws(parts)
    hit <- match(TRUE, startsWith(fields, prefix))
    substring(fields[hit], nchar(prefix) + 1L)
  }, character(1), USE.NAMES = FALSE)
  taxon <- continuous_text(taxon)
  taxon[tolower(taxon) %in% c("unclassified", "unknown")] <- NA_character_
  data.frame(node = seq_along(ids), accession = ids, label = label, value = value,
             matched = !is.na(idx), taxon = taxon, stringsAsFactors = FALSE)
}

# 5. 布朗运动模型。优先沿用 fastAnc，显式核对返回的内部节点编号。
estimate_continuous <- function(tree, tips) {
  x <- setNames(tips$value, tips$accession)
  ids <- length(x) + seq_len(tree$Nnode)
  # 常量性状的估计为同一个值，避免舍入误差产生非零方差。
  observed <- unique(x[!is.na(x)])
  if (length(observed) == 1L) {
    nodes <- data.frame(node = ids, estimate = observed, variance = 0,
                        lower = observed, upper = observed)
    return(list(nodes = nodes, method = "Constant trait"))
  }
  tree$node.label <- NULL
  if (!anyNA(x) && requireNamespace("phytools", quietly = TRUE)) {
    fit <- phytools::fastAnc(tree, x, vars = TRUE, CI = TRUE)
    i <- match(as.character(ids), names(fit$ace))
    if (anyNA(i) || length(fit$ace) != length(ids))
      stop("fastAnc returned unexpected node IDs.")
    nodes <- data.frame(node = ids, estimate = unname(fit$ace[i]), variance = unname(fit$var[i]),
                        lower = unname(fit$CI95[i, 1]), upper = unname(fit$CI95[i, 2]))
    method <- "phytools::fastAnc"
  } else {
    reason <- if (anyNA(x)) "Missing tip values" else "phytools unavailable"
    message(reason, ". Fitting Brownian motion using the observed tips.")
    nodes <- brownian_nodes(tree, x)
    method <- "Brownian motion (two passes)"
  }
  if (any(!is.finite(as.matrix(nodes))) || any(nodes$variance < 0))
    stop("Invalid ancestral estimates. Check trait values and branch lengths.")
  list(nodes = nodes, method = method)
}

# 缺失树梢不提供观测信息。保留原树，避免删枝后节点重新编号。
brownian_nodes <- function(tree, x) {
  n <- length(x)
  ids <- n + seq_len(tree$Nnode)
  root <- ids[1]
  tree <- ape::reorder.phylo(tree, "postorder")
  parent <- tree$edge[, 1]
  child <- tree$edge[, 2]
  lengths <- tree$edge.length

  # 自下而上，按方差倒数累加子树提供的信息。精度为零表示该子树没有观测值。
  precision <- total <- numeric(n + tree$Nnode)
  for (i in seq_along(child)) {
    p <- parent[i]
    k <- child[i]
    if (k <= n) {
      if (is.na(x[k])) next
      value <- x[k]
      weight <- 1 / lengths[i]
    } else {
      if (precision[k] == 0) next
      value <- total[k] / precision[k]
      weight <- 1 / (lengths[i] + 1 / precision[k])
    }
    precision[p] <- precision[p] + weight
    total[p] <- total[p] + weight * value
  }

  # 自根向下，将来自父节点的信息合入各节点，并传播估计方差。
  estimate <- c(unname(x), rep(NA_real_, tree$Nnode))
  variance <- numeric(length(estimate))
  estimate[root] <- total[root] / precision[root]
  variance[root] <- 1 / precision[root]
  for (i in rev(seq_along(child))) {
    p <- parent[i]
    k <- child[i]
    if (k <= n && !is.na(x[k])) next
    a <- 1 / (1 + lengths[i] * precision[k])
    estimate[k] <- a * (estimate[p] + lengths[i] * total[k])
    variance[k] <- a * lengths[i] + a^2 * variance[p]
  }

  # 按枝长加权的残差平方和估计进化速率，置信区间使用正态近似。
  delta <- estimate[child] - estimate[parent]
  rate <- sum(delta^2 / lengths) / (sum(!is.na(x)) - 1)
  variance <- variance[ids] * rate
  estimate <- estimate[ids]
  half <- 1.96 * sqrt(variance)
  data.frame(node = ids, estimate = estimate, variance = variance,
             lower = estimate - half, upper = estimate + half)
}

# 6. 与 plot_genome_features.R 一致，从树梢向根合并同一分类的完整子树。
continuous_blocks <- function(tree, tips) {
  depth <- ape::node.depth.edgelength(tree)
  top <- bottom <- ape::node.height(tree)
  edge <- ape::reorder.phylo(tree, "postorder")$edge
  parent <- rep(NA_integer_, length(depth))
  parent[edge[, 2]] <- edge[, 1]
  children <- split(edge[, 2], edge[, 1])
  group <- c(tips$taxon, rep(NA_character_, tree$Nnode))
  for (node in unique(edge[, 1])) {
    kids <- children[[as.character(node)]]
    shared <- unique(group[kids])
    if (length(shared) == 1L) group[node] <- shared
    top[node] <- min(top[kids])
    bottom[node] <- max(bottom[kids])
  }

  roots <- which(!is.na(group) & is.na(group[parent]))
  roots <- c(roots, which(is.na(tips$taxon)))
  roots <- roots[order(top[roots])]
  start <- depth[parent[roots]]
  start[is.na(start)] <- 0
  blocks <- data.frame(node = roots, taxon = group[roots], start = start,
                       top = top[roots], bottom = bottom[roots], stringsAsFactors = FALSE)

  # 按图中首次出现的顺序取色，分散在多个分支的同一分类共享颜色。
  missing <- is.na(blocks$taxon)
  taxa <- unique(blocks$taxon[!missing])
  hue <- (198 + (match(blocks$taxon, taxa) - 1) * 137.508) %% 360
  blocks$accent <- grDevices::hcl(hue, c = 53, l = 55)
  blocks$shade <- grDevices::hcl(hue, c = 12, l = 94)
  blocks$accent[missing] <- "#AFBAC4"
  blocks$shade[missing] <- "#F1F3F5"
  blocks$label <- blocks$taxon
  blocks$label[missing] <- ifelse(tips$matched[roots[missing]], "Unclassified", "Unmatched")
  blocks
}

# 7. 横枝按子节点取值，竖线按父节点取值。颜色表示节点估计，不代表枝内变化轨迹。
draw_continuous_tree <- function(tree, tips, nodes, label, colors, out, blocks, level) {
  tip <- tips$node
  values <- c(tips$value, nodes$estimate)
  limits <- range(tips$value, na.rm = TRUE)
  shades <- grDevices::colorRampPalette(colors, space = "Lab")(201)
  ink <- rep("#87929F", length(values))
  known <- !is.na(values)
  if (diff(limits) == 0) {
    ink[known] <- shades[101]
  } else {
    fraction <- (values[known] - limits[1]) / diff(limits)
    ink[known] <- shades[1 + round(200 * pmin(1, pmax(0, fraction)))]
  }

  # 使用与输出相同的字体测量物种名，避免长名称被截断。
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  open_pdf <- function(path, width, height) {
    device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    device(path, width = width / 72, height = height / 72, pointsize = 10)
  }
  tmp <- tempfile(fileext = ".pdf")
  open_pdf(tmp, 600, 400)
  label_width <- max(strwidth(tips$label, units = "inches", font = 3, cex = 0.82)) * 72
  rank_width <- max(strwidth(blocks$label, units = "inches", cex = 0.8)) * 72
  key_start <- strwidth(label, units = "inches", font = 2) * 72 + 44
  dev.off()
  unlink(tmp)

  step <- if (nrow(tips) < 25) 17 else 13.5
  label_x <- max(336, 556 - label_width)
  rank_x <- max(label_x + ceiling(label_width) + 19, key_start + 330)
  width <- ceiling(rank_x + max(91, rank_width) + 31)
  height <- ceiling(55 + nrow(tips) * step)
  open_pdf(out, width, height)
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "butt", col = "#20354A")
  plot.new()
  plot.window(c(0, width), c(height, 0))

  # 在树上方画连续色标。常量列只显示单个色块，避免伪造取值范围。
  text(20, 20, label, adj = 0, font = 2)
  if (diff(limits) == 0) {
    rect(key_start, 16, key_start + 18, 24, col = shades[101], border = NA)
    text(key_start + 24, 20, format(limits[1], trim = TRUE), adj = 0, cex = 0.9)
  } else {
    # 一整条色带可避免相邻矩形在 PDF 中出现白缝。
    rasterImage(as.raster(matrix(shades, nrow = 1)), key_start, 19, key_start + 212, 12)
    marks <- c(limits[1], mean(limits), limits[2])
    text(key_start + c(0, 106, 212), 26, format(marks, trim = TRUE, digits = 4), cex = 0.8)
  }
  if (anyNA(tips$value)) {
    segments(key_start + 248, 20, key_start + 263, 20, col = "#87929F", lwd = 2.4)
    text(key_start + 268, 20, "Missing", adj = 0, cex = 0.85)
  }
  text(rank_x, 20, paste("GTDB", level), adj = 0, font = 2, cex = 0.94)

  # 背景先画，枝条后画。三个区域使用相同的树梢坐标。
  depth <- ape::node.depth.edgelength(tree)
  x_scale <- (label_x - 36) / max(depth)
  x <- 20 + depth * x_scale
  row_y <- function(i) 38 + (i - 0.5) * step
  y <- row_y(ape::node.height(tree))
  y0 <- row_y(blocks$top) - step / 2 + 0.5
  y1 <- row_y(blocks$bottom) + step / 2 - 0.5
  rect(20 + blocks$start * x_scale, y0, width - 20, y1, col = blocks$shade, border = NA)
  rect(rank_x - 8, y0, rank_x - 6, y1, col = blocks$accent, border = NA)
  text(rank_x, (y0 + y1) / 2, blocks$label, adj = 0, cex = 0.8, col = "#263F50")

  parent <- tree$edge[, 1]
  child <- tree$edge[, 2]
  segments(x[parent], y[parent], x[parent], y[child], col = ink[parent], lwd = 2)
  segments(x[parent], y[child], x[child], y[child], col = ink[child], lwd = 2)
  segments(x[tip] + 2, y[tip], label_x - 5, y[tip], col = "#93A5B4", lty = "13", lwd = 0.7)
  points(x[tip], y[tip], col = ink[tip], pch = 16, cex = 0.6)
  text(label_x, y[tip], tips$label, adj = 0, font = 3, cex = 0.82)
}

# 8. 命令行入口。--trait 使用 TSV 的列名。
continuous_main <- function(args) {
  usage <- paste(
    "Rscript bin/plot_continuous_trait.R --tree TREE.nwk --data TABLE.tsv",
    "    [--trait COLUMN] [--level RANK] [--out FILE.pdf] [--duplicates first|last|error]",
    "Defaults: --trait gc_percentage --level family --duplicates first",
    paste("Ranks:", paste(names(continuous_ranks), collapse = ", ")),
    paste("Numeric traits:", paste(names(continuous_labels), collapse = ", ")), sep = "\n")
  if (any(args %in% c("-h", "--help"))) return(cat(usage, "\n"))
  if (!length(args) || length(args) %% 2L) stop(usage, call. = FALSE)
  keys <- args[seq(1, length(args), 2)]
  required <- c("--tree", "--data")
  opts <- list("--out" = NULL, "--duplicates" = "first", "--level" = "family",
               "--trait" = "gc_percentage")
  if (anyDuplicated(keys) || !all(required %in% keys) || !all(keys %in% c(required, names(opts))))
    stop(usage, call. = FALSE)
  opts[keys] <- args[seq(2, length(args), 2)]
  tree <- ape::read.tree(opts[["--tree"]])
  dat <- read.delim(opts[["--data"]], colClasses = "character", row.names = NULL,
                    quote = "", comment.char = "", check.names = FALSE, fileEncoding = "UTF-8-BOM")
  plot_continuous_trait(tree, dat, trait = opts[["--trait"]], level = opts[["--level"]],
                        out = opts[["--out"]], duplicates = opts[["--duplicates"]])
}

if (sys.nframe() == 0L) continuous_main(commandArgs(trailingOnly = TRUE))
