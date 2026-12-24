#!/usr/bin/env Rscript
# Rscript bin/plot_discrete_trait.R --tree data/halo_family.nwk \
#   --data data/halo_family.tsv --level family --out figure/fig3_tree_oxygen_family.pdf
# 在 R 中也可 source 本文件，再运行 result <- plot_discrete_trait(tree, dat)。

# 1. 性状设置。颜色名称必须与表中的状态一致。
target_trait <- "oxygen"
trait_label <- "Oxygen tolerance"
trait_colors <- c("not tolerant" = "#004F54", "tolerant" = "#B54708")
default_level <- "family"
gtdb_prefix <- c(phylum = "p__", class = "c__", order = "o__",
                 family = "f__", genus = "g__", species = "s__")

# 2. 主流程。保留每个内部节点的相对似然，便于人工复核。
plot_discrete_trait <- function(tree, dat, out = NULL, duplicates = "first",
                                trait = target_trait, label = trait_label, colors = trait_colors,
                                level = default_level) {
  if (!requireNamespace("ape", quietly = TRUE)) stop("Please install the R package 'ape'.")
  level <- tolower(trimws(level))
  if (!level %in% names(gtdb_prefix)) stop("Choose --level from ", paste(names(gtdb_prefix), collapse = ", "))
  if (is.null(out)) out <- sprintf("figure/fig3_tree_%s_%s.pdf", trait, level)
  tree <- check_tree(tree)
  tips <- match_traits(tree$tip.label, dat, trait, duplicates, level)
  unknown <- setdiff(unique(na.omit(tips$state)), names(colors))
  if (length(unknown)) stop("Unrecognised ", trait, " states: ", paste(unknown, collapse = ", "))

  fit <- reconstruct_states(tree, tips)
  blocks <- taxon_blocks(tree, tips)
  draw_trait_tree(tree, tips, fit$nodes, label, colors, out, blocks, level)
  message("Saved ", out, " (", sum(!is.na(tips$state)), "/", nrow(tips),
          " tips with ", trait, ", ", tree$Nnode, " internal nodes)")
  invisible(list(tips = tips, nodes = fit$nodes, ace = fit$ace, blocks = blocks))
}

# 3. 离散 ER 模型需要有根的二叉树和真实枝长。
check_tree <- function(tree) {
  if (!inherits(tree, "phylo") || length(tree$tip.label) < 2L)
    stop("Expected one Newick tree with at least two tips.")
  if (!ape::is.rooted(tree) || !ape::is.binary(tree) || tree$Nnode != length(tree$tip.label) - 1L)
    stop("ape::ace() requires a rooted, fully bifurcating tree.")
  lengths <- tree$edge.length
  if (length(lengths) != nrow(tree$edge) || any(!is.finite(lengths) | lengths < 0) || !any(lengths > 0))
    stop("Supply finite, nonnegative branch lengths with at least one positive length.")

  # ape 可能保留 Newick 标签外围的单引号。
  ids <- trimws(tree$tip.label)
  quoted <- !is.na(ids) & startsWith(ids, "'") & endsWith(ids, "'")
  ids[quoted] <- gsub("''", "'", sub("^'(.*)'$", "\\1", ids[quoted]), fixed = TRUE)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    stop("Tree tip accessions must be nonempty and unique.")
  tree$tip.label <- ids
  tree
}

clean_text <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("", "-", "na", "n/a", "nan", "null", "none")] <- NA_character_
  x
}

# 4. 以树梢为准匹配整行。支持 GENOME_SUMMARY 的 accession 列和旧脚本读取的行名。
match_traits <- function(ids, dat, trait, duplicates, level = default_level) {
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
                          ". Keeping their states unknown.", call. = FALSE)
  extra <- setdiff(key, ids)
  if (length(extra)) message("Table accessions outside the tree: ", length(extra))

  state <- clean_text(dat[[trait]][idx])
  if (anyNA(state)) message("Tips with unknown ", trait, ": ", sum(is.na(state)))
  label <- clean_text(dat$ncbi_organism_name[idx])
  shared <- !is.na(label) & (duplicated(label) | duplicated(label, fromLast = TRUE))
  label[shared] <- paste0(label[shared], " [", ids[shared], "]")
  label[is.na(label)] <- ids[is.na(label)]

  # 分类、物种名和性状取自同一行，保留未匹配的树梢。
  if (!"gtdb_taxonomy" %in% names(dat)) {
    warning("No gtdb_taxonomy column. Matched tips will be unclassified.", call. = FALSE)
    dat$gtdb_taxonomy <- NA_character_
  }
  prefix <- gtdb_prefix[[level]]
  lineage <- strsplit(as.character(dat$gtdb_taxonomy[idx]), ";", fixed = TRUE)
  taxon <- vapply(lineage, function(parts) {
    fields <- trimws(parts)
    hit <- match(TRUE, startsWith(fields, prefix))
    substring(fields[hit], nchar(prefix) + 1L)
  }, character(1), USE.NAMES = FALSE)
  taxon <- clean_text(taxon)
  taxon[tolower(taxon) %in% c("unclassified", "unknown")] <- NA_character_
  data.frame(node = seq_along(ids), accession = ids, label = label, state = state,
             matched = !is.na(idx), taxon = taxon, stringsAsFactors = FALSE)
}

# 5. 等速率模型。NA 表示未知状态，保留在树上，不参与定义状态类别。
reconstruct_states <- function(tree, tips) {
  x <- setNames(tips$state, tips$accession)
  if (length(unique(na.omit(x))) < 2L)
    stop("ER reconstruction requires at least two observed states among matched tips.")

  # GTDB 的内部标签可能重复。只清除拟合副本的标签，让 ace 返回节点编号。
  tree$node.label <- NULL
  fit <- ape::ace(x, tree, type = "discrete", model = "ER")
  ids <- length(x) + seq_len(tree$Nnode)
  likelihood <- fit$lik.anc[as.character(ids), , drop = FALSE]
  if (!is.finite(fit$loglik) || any(!is.finite(fit$rates)) || any(!is.finite(likelihood)) ||
      any(likelihood < -1e-8) || any(abs(rowSums(likelihood) - 1) > 1e-6))
    stop("Invalid ER model fit. Check branch lengths and tip states.")

  # 最高相对似然并列时不强行指定第一类。首行对应根节点。
  best <- apply(likelihood, 1, max)
  tied <- rowSums(abs(likelihood - best) < 1e-8) > 1L
  state <- colnames(likelihood)[max.col(likelihood, ties.method = "first")]
  state[tied] <- NA_character_
  nodes <- data.frame(node = ids, state = state, support = best, likelihood,
                      check.names = FALSE, row.names = NULL, stringsAsFactors = FALSE)
  list(nodes = nodes, ace = fit)
}

# 6. 与 plot_genome_features.R 一致，从树梢向根合并同一分类的完整子树。
taxon_blocks <- function(tree, tips) {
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

# 7. 枝长决定横坐标。横枝按子节点着色，竖线按父节点着色。
# 颜色表示节点状态，不推断性状在枝条上的具体转变位置。
draw_trait_tree <- function(tree, tips, nodes, label, colors, out, blocks, level) {
  tip <- tips$node
  state <- c(tips$state, nodes$state)
  ink <- unname(colors[state])
  ink[is.na(state)] <- "#87929F"
  key <- colors[names(colors) %in% tips$state]
  if (anyNA(state)) key <- c(key, "Missing / tied" = "#87929F")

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
  key_width <- strwidth(names(key), units = "inches", cex = 0.9) * 72 + 40
  key_start <- strwidth(label, units = "inches", font = 2) * 72 + 44
  dev.off()
  unlink(tmp)

  step <- if (nrow(tips) < 25) 17 else 13.5
  label_x <- max(336, 556 - label_width)
  rank_x <- max(label_x + ceiling(label_width) + 19, key_start + sum(key_width))
  width <- ceiling(rank_x + max(91, rank_width) + 31)
  height <- ceiling(55 + nrow(tips) * step)
  open_pdf(out, width, height)
  on.exit(dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i", lend = "butt", col = "#20354A")
  plot.new()
  plot.window(c(0, width), c(height, 0))

  # 图例单独占一行，避免覆盖树枝。
  text(20, 20, label, adj = 0, font = 2)
  key_x <- key_start + c(0, cumsum(head(key_width, -1)))
  segments(key_x, 20, key_x + 15, 20, col = key, lwd = 2.4)
  text(key_x + 20, 20, names(key), adj = 0, cex = 0.9)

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
  segments(x[parent], y[parent], x[parent], y[child], col = ink[parent], lwd = 1.6)
  segments(x[parent], y[child], x[child], y[child], col = ink[child], lwd = 1.6)
  segments(x[tip] + 2, y[tip], label_x - 5, y[tip], col = "#93A5B4", lty = "13", lwd = 0.7)
  points(x[tip], y[tip], col = ink[tip], pch = 16, cex = 0.5)
  text(label_x, y[tip], tips$label, adj = 0, font = 3, cex = 0.82)
}

# 8. 命令行入口。
main <- function(args) {
  usage <- paste(
    "Rscript bin/plot_discrete_trait.R --tree TREE.nwk --data TABLE.tsv",
    "    [--level RANK] [--out FILE.pdf] [--duplicates first|last|error]",
    paste("Ranks:", paste(names(gtdb_prefix), collapse = ", "), "(default:", default_level, ")"),
    sep = "\n")
  if (any(args %in% c("-h", "--help"))) return(cat(usage, "\n"))
  if (!length(args) || length(args) %% 2L) stop(usage, call. = FALSE)
  keys <- args[seq(1, length(args), 2)]
  required <- c("--tree", "--data")
  opts <- list("--out" = NULL, "--duplicates" = "first", "--level" = default_level)
  if (anyDuplicated(keys) || !all(required %in% keys) || !all(keys %in% c(required, names(opts))))
    stop(usage, call. = FALSE)
  opts[keys] <- args[seq(2, length(args), 2)]
  if (!is.null(opts[["--out"]]) && !grepl("\\.pdf$", opts[["--out"]], ignore.case = TRUE))
    stop("--out should name a PDF file.")
  tree <- ape::read.tree(opts[["--tree"]])
  dat <- read.delim(opts[["--data"]], colClasses = "character", row.names = NULL,
                    quote = "", comment.char = "", check.names = FALSE, fileEncoding = "UTF-8-BOM")
  plot_discrete_trait(tree, dat, out = opts[["--out"]], duplicates = opts[["--duplicates"]],
                      level = opts[["--level"]])
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
