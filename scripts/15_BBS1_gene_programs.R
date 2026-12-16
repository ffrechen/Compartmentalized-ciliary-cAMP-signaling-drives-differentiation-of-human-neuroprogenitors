#!/usr/bin/env Rscript
# BBS1 and WT differentiation responses, panel e.
# Run from the repository root with Rscript scripts/15_BBS1_gene_programs.R
# Optional argument: path to the November 2026 rerun dds.rds or vsd.rds.
# The archived counts in data/counts correspond to an earlier sequencing run.
# The default path uses only base R and the supplied gene-level VST values.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Supply at most one DESeq2 RDS path.")
root <- Sys.getenv("RNA_SEQ_REPOSITORY", unset = ".")
input <- file.path(root, "data", "figure_data", "BBS1_programs")
output <- file.path(root, "results", "BBS1_programs")
read_input <- function(name, folder = input) {
  path <- file.path(folder, name)
  if (!file.exists(path)) stop("Missing ", path, ". Run from the repository root with the supplied data.")
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "")
}
meta <- read_input("sample_metadata.tsv", file.path(root, "data", "metadata"))
members <- read_input("BBS1_program_gene_membership.tsv", file.path(root, "data", "annotations"))
reference <- read_input("Program_changes.tsv")
meta$timepoint <- sub("^T", "", meta$timepoint)
genes <- unique(members$gene)
sets <- split(members$gene, members$program)
stopifnot(nrow(meta) == 75L, !anyDuplicated(meta$sample), !anyDuplicated(members),
          length(sets) == 25L, length(genes) == 3455L, !anyNA(members))

# Fixed gene sets from the original BBS1 analysis, evaluated on the rerun.
# The z-score denominator includes all four conditions and all four time points.
if (length(args)) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) stop("The RDS option requires DESeq2.")
  obj <- readRDS(args[1])
  if (inherits(obj, "DESeqDataSet")) obj <- DESeq2::vst(obj, blind = FALSE)
  if (!inherits(obj, "DESeqTransform")) stop("Use a DESeqDataSet or a DESeqTransform.")
  vst <- SummarizedExperiment::assay(obj)
  ids <- match(meta$sample, colnames(vst))
  stopifnot(!anyNA(ids), all(as.character(obj$condition)[ids] == meta$condition),
            all(sub("^T", "", as.character(obj$timepoint)[ids]) == meta$timepoint))
} else {
  tab <- read_input("program_vst.tsv")
  vst <- as.matrix(tab[, -1L, drop = FALSE])
  rownames(vst) <- tab$gene
}
stopifnot(!anyDuplicated(colnames(vst)), !anyDuplicated(rownames(vst)),
          setequal(colnames(vst), meta$sample), all(genes %in% rownames(vst)))
vst <- vst[genes, meta$sample, drop = FALSE]
z <- t(scale(t(vst)))
if (!all(is.finite(z))) stop("Missing values or zero variance in program genes.")
scores <- vapply(sets, function(g) colMeans(z[g, , drop = FALSE]), numeric(nrow(meta)))
rownames(scores) <- meta$sample

# Each independent sample contributes one score per program. The three
# post-baseline time points receive equal weight regardless of sample count.
times <- c("0", "8", "24", "72")
groups <- split(seq_len(nrow(meta)), paste(meta$condition, meta$timepoint, sep = "_"))
stopifnot(length(groups) == 16L, all(lengths(groups) >= 2L))
means <- vapply(groups, function(i) colMeans(scores[i, , drop = FALSE]), numeric(length(sets)))
var_mean <- vapply(groups, function(i) {
  apply(scores[i, , drop = FALSE], 2L, var) / length(i)
}, numeric(length(sets)))
weight <- function(condition) {
  w <- setNames(numeric(length(groups)), names(groups))
  keys <- paste(condition, times, sep = "_")
  stopifnot(all(keys %in% names(groups)))
  w[keys] <- c(-1, 1/3, 1/3, 1/3)
  w
}
weights <- list(WT_change = weight("WT"), BBS1_change = weight("BBS1"),
                BBS1_vs_WT = weight("BBS1") - weight("WT"))

# Independent-sample Welch-Satterthwaite intervals. BH correction is performed
# separately for each contrast across all 25 programs before display selection.
contrast <- function(key) {
  w <- weights[[key]]
  estimate <- drop(means %*% w)
  parts <- sweep(var_mean, 2L, w^2, "*")
  variance <- rowSums(parts)
  df <- variance^2 / rowSums(sweep(parts^2, 2L, lengths(groups) - 1, "/"))
  se <- sqrt(variance)
  p <- 2 * pt(-abs(estimate / se), df)
  half_width <- qt(0.975, df) * se
  data.frame(feature = names(sets), contrast = key, estimate, se, df, pvalue = p,
             lower = estimate - half_width, upper = estimate + half_width,
             q = p.adjust(p, method = "BH"), row.names = NULL)
}
stats <- do.call(rbind, lapply(names(weights), contrast))

# Guard against accidental substitution of an earlier sequencing run.
key <- function(x) paste(x$feature, x$contrast, sep = "|")
stopifnot(nrow(reference) == 75L, !anyDuplicated(key(reference)),
          setequal(key(reference), key(stats)))
ref <- reference[match(key(stats), key(reference)), ]
fields <- c("estimate", "se", "df", "pvalue", "lower", "upper", "q")
error <- vapply(fields, function(k) max(abs(stats[[k]] - ref[[k]])), numeric(1L))
if (any(!is.finite(error)) || max(error) > 1e-8) {
  stop("The data do not reproduce the November rerun. Check samples, gene sets and input run.")
}
message("All 75 program contrasts verified. Maximum absolute error: ", signif(max(error), 3L))

focus <- c("cell cycle", "Neural precursor proliferation", "Established NPC markers",
           "Neural stem-cell maintenance", "Core neurogenic markers",
           "Neuronal differentiation", "Neuron maturation", "Dendrite development",
           "Axon development", "Synapse organization", "Synaptic function",
           "Neuronal adhesion", "Neuronal migration", "Cell polarity (general)")
shown <- stats[stats$feature %in% focus, ]
shown <- shown[order(match(shown$feature, focus), match(shown$contrast, names(weights))), ]
shown$n_genes <- unname(lengths(sets)[shown$feature])
stopifnot(nrow(shown) == 42L)
dir.create(output, recursive = TRUE, showWarnings = FALSE)
save_table <- function(x, file) {
  write.table(x, file.path(output, file), sep = "\t", quote = FALSE, row.names = FALSE)
}
save_table(shown, "BBS1_panel_e.tsv")
save_table(stats, "all_program_contrasts.tsv")
save_table(cbind(meta, as.data.frame(scores, optional = TRUE)), "program_sample_scores.tsv")

# Recreate the manuscript layout. Only the x-axis scales differ between panels.
colors <- c(BBS1_change = "#FFDC83", WT_change = "#939393", BBS1_vs_WT = "#FFDC83")
draw_panel <- function(right = FALSE) {
  limits <- if (right) c(-0.385, 0.455) else c(-0.75, 1.48)
  ticks <- if (right) seq(-0.2, 0.4, 0.2) else seq(-0.5, 1, 0.5)
  heading <- if (right) "BBS1 minus WT gene-program change" else
    "BBS1 vs WT gene-program score (mean gene z-score)"
  offsets <- if (right) c(BBS1_vs_WT = 0) else c(WT_change = 0.135, BBS1_change = -0.135)
  y <- rev(seq_along(focus))
  plot.new()
  plot.window(xlim = limits, ylim = c(0.4, length(focus) + 0.6), xaxs = "i", yaxs = "i")
  abline(h = y, v = ticks, col = "#E6E6E6", lwd = 1)
  abline(v = 0, lty = 2, lwd = 1, col = "#777777")
  axis(1, at = ticks, labels = sprintf("%.1f", ticks), tick = FALSE, line = -0.5)
  axis(2, at = y, labels = focus, las = 1, tick = FALSE, line = -0.5)
  title(main = heading, line = 1.0, cex.main = 1.18)
  for (k in names(offsets)) {
    a <- shown[shown$contrast == k, ]
    yy <- y + offsets[[k]]
    stopifnot(identical(a$feature, focus), all(a$lower > limits[1]), all(a$upper < limits[2]))
    segments(a$lower, yy, a$upper, yy, lwd = 1.25)
    for (x in list(a$lower, a$upper)) segments(x, yy - 0.062, x, yy + 0.062, lwd = 1.25)
    points(a$estimate, yy, pch = 21, bg = colors[[k]], cex = 1.25, lwd = 1)
  }
  if (!right) {
    text(grconvertX(0.01, "ndc", "user"), grconvertY(0.955, "ndc", "user"),
         "e", xpd = NA, adj = 0, cex = 2.2)
    legend(mean(limits), -0.35, legend = c("Group", "BBS1", "WT"), horiz = TRUE,
           xjust = 0.5, yjust = 1, bty = "n", xpd = NA, pch = c(NA, 21, 21), pt.bg = c(NA, colors[1:2]),
           lty = c(0, 1, 1), seg.len = 1.3, pt.cex = 1.25)
  }
}
figures <- file.path(root, "figures")
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
pdf(file.path(figures, "BBS1_gene_programs.pdf"), width = 16, height = 8, pointsize = 10,
    family = "Helvetica", useDingbats = FALSE, title = "BBS1 and WT gene-program changes")
layout(matrix(1:2, nrow = 1L), widths = c(1.25, 1))
par(mai = c(0.80, 2.03, 0.62, 0.15), mgp = c(1.8, 0.9, 0), cex = 1)
draw_panel()
draw_panel(TRUE)
invisible(dev.off())
message("Wrote figures/BBS1_gene_programs.pdf and three source tables under ", output)
