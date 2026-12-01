#!/usr/bin/env Rscript
# Step 26: presentation figures / table.
#   MODE=table : de_celltype_tags_logfc.csv, one row per DE-tested cell type (default: step 21b, DEG = FDR < 0.1 and
#                |logFC| >= 0.25; DE_NAME=de_celltype for the step-21 FDR < 0.05 version): DEG counts, tag fractions
#                (technical / ambient / shared / clean, up / down) and logFC of the DEGs (median, range, per tag),
#                plus the top clean DEGs with their logFC. Reads only step-21 tables (login node is fine).
#   MODE=umap  : UMAPs of the nuclei used for the cell-type DE (final object, flag not in DE_EXCLUDE_FLAGS,
#                cell types tested in step 21): umap_DE_nuclei_by_cluster.png (step-15 Leiden cb_cluster, labelled,
#                legend = cluster : majority cell type) and umap_DE_nuclei_by_sample.png. Needs the rds (sbatch).
#   MODE=subumap: umap_DE_nuclei_by_subcluster.png: the same nuclei on the step-19 compartment UMAPs (one panel per
#                compartment: CM, EC, Fib, Mural, Immune; Schwann is not subclustered), coloured by subcluster with
#                state labels; label-override nuclei (Epicardial / Lymphocyte) shown as their own group. Needs the
#                step-19 <SUB_DIR>/<comp>/<comp>_subcluster.rds (sbatch).
#   MODE=all   : table + umap + subumap (default).
# Output: <OUT_DIR> ($SCRATCH/FSU_seq/results/presentation)
# Env: MODE, FINAL_RDS, SUB_DIR ($SCRATCH/FSU_seq/work_dir/subcluster), ANNOT_CSV, DE_NAME (de_celltype_fdr0.1_lfc0.25), DE21_DIR, DE_TABLE_DIR, OUT_DIR, DE_EXCLUDE_FLAGS (low_quality), TOP_GENES (5)
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
scratch  <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
mode     <- Sys.getenv("MODE", "all")
rds      <- Sys.getenv("FINAL_RDS", file.path(scratch, "FSU_seq/work_dir/merged/final_annotated.rds"))
annot    <- Sys.getenv("ANNOT_CSV", file.path(scratch, "FSU_seq/work_dir/merged/final_annotation_per_cell.csv.gz"))
de_name  <- Sys.getenv("DE_NAME", "de_celltype_fdr0.1_lfc0.25")
de21_dir <- Sys.getenv("DE21_DIR", file.path(scratch, "FSU_seq/work_dir", de_name))
de_tab   <- Sys.getenv("DE_TABLE_DIR", file.path(scratch, "FSU_seq/results/tables", de_name))
out_dir  <- Sys.getenv("OUT_DIR", file.path(scratch, "FSU_seq/results/presentation"))
excl     <- setdiff(strsplit(Sys.getenv("DE_EXCLUDE_FLAGS", "low_quality"), ",")[[1]], "none")
top_g    <- as.integer(Sys.getenv("TOP_GENES", "5"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
summ <- fread(file.path(de_tab, "de_summary.csv"))
tested <- summ[status == "tested", cell_type]

if (mode %in% c("table", "all")) {
  de <- fread(file.path(de21_dir, "de_all_celltypes.csv.gz"))[is_DEG == TRUE & cell_type %in% tested]
  r2 <- function(x) if (length(x)) round(x, 2) else NA_real_
  top <- function(d, s) { d <- d[clean == TRUE & sign(logFC) == s][order(PValue)][seq_len(min(.N, top_g))]
                          if (nrow(d)) paste(sprintf("%s (%.2f)", d$gene, d$logFC), collapse = "; ") else "" }
  tb <- de[, .(n_DEG = .N, n_up = sum(logFC > 0), n_down = sum(logFC < 0),
               frac_up = round(mean(logFC > 0), 3), frac_down = round(mean(logFC < 0), 3),
               frac_technical = round(mean(technical), 3), frac_ambient = round(mean(ambient), 3),
               frac_shared = round(mean(shared), 3), frac_clean = round(mean(clean), 3),
               frac_up_clean = round(mean(logFC[clean] > 0), 3),
               frac_down_technical_ambient = if (any(technical | ambient)) round(mean(logFC[technical | ambient] < 0), 3) else NA_real_,
               median_abs_logFC = r2(median(abs(logFC))),
               median_logFC_up = r2(median(logFC[logFC > 0])), max_logFC_up = r2(max(logFC[logFC > 0], -Inf)),
               median_logFC_down = r2(median(logFC[logFC < 0])), min_logFC_down = r2(min(logFC[logFC < 0], Inf)),
               median_abs_logFC_clean = r2(median(abs(logFC[clean]))),
               median_abs_logFC_technical = r2(median(abs(logFC[technical]))),
               median_abs_logFC_ambient = r2(median(abs(logFC[ambient]))),
               median_abs_logFC_shared = r2(median(abs(logFC[shared]))),
               top_clean_up = top(.SD, 1), top_clean_down = top(.SD, -1)), by = cell_type]
  for (j in names(tb)) if (is.numeric(tb[[j]])) set(tb, which(is.infinite(tb[[j]]) | is.nan(tb[[j]])), j, NA)
  tb <- merge(summ[status == "tested", .(cell_type, n_nuclei, n_genes_tested, fdr_cut,
                                         lfc_cut = if (any(de$is_DEG != de$is_DEG_lfc)) NA_real_ else lfc_cut)],
              tb, by = "cell_type", all.x = TRUE)
  tb[is.na(n_DEG), n_DEG := 0L]
  tb <- tb[order(-n_DEG, -n_nuclei)]
  fwrite(tb, file.path(out_dir, "de_celltype_tags_logfc.csv"))
  print(tb[, 1:12])
}

base <- function(p) p + coord_equal() + theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold"), legend.key.size = unit(0.35, "cm"))
de_nuclei <- function() {
  an <- fread(annot)[in_final == TRUE, .(cell, sample, flag, cell_type = cell_type_final, compartment, subcluster, state, label_override)]
  an[!flag %in% excl & cell_type %in% tested]
}

if (mode %in% c("umap", "all")) {
  suppressPackageStartupMessages(library(Seurat))
  obj <- readRDS(rds)
  md <- data.table(cell = colnames(obj), cb_cluster = as.character(obj$cb_cluster))
  md <- cbind(md, as.data.table(Embeddings(obj, "umap")[, 1:2]))
  setnames(md, 3:4, c("UMAP_1", "UMAP_2"))
  rm(obj); invisible(gc())
  md <- merge(md, de_nuclei()[, .(cell, sample, flag, cell_type)], by = "cell")
  message(sprintf("%d nuclei used for DE (flags excluded: %s; %d cell types)", nrow(md), paste(excl, collapse = ","), length(tested)))
  maj <- md[, .N, by = .(cb_cluster, cell_type)][order(-N)][, .SD[1], by = cb_cluster]
  lv <- maj[order(as.integer(cb_cluster)), cb_cluster]
  md[, cluster := factor(cb_cluster, levels = lv)]
  leg <- setNames(sprintf("%s: %s", lv, maj[match(lv, cb_cluster), cell_type]), lv)
  cen <- md[, .(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)), by = cluster]
  set.seed(1); md <- md[sample(.N)]
  pal_cl <- grDevices::hcl.colors(length(lv), "Dark 3")
  p1 <- ggplot(md, aes(UMAP_1, UMAP_2, colour = cluster)) + geom_point(size = 0.05, alpha = 0.5, stroke = 0) +
    geom_text(data = cen, aes(label = cluster), colour = "black", size = 3, fontface = "bold") +
    scale_colour_manual(values = pal_cl, labels = leg, name = "cluster: cell type") +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1), ncol = 2)) +
    labs(title = sprintf("Nuclei used for cell-type DE (n = %s), by cluster", format(nrow(md), big.mark = ",")))
  ggsave(file.path(out_dir, "umap_DE_nuclei_by_cluster.png"), base(p1), width = 12, height = 8, dpi = 200, bg = "white")
  sl <- data.table(sample = LETTERS[1:8], lab = sprintf("%s (%s, %s)", LETTERS[1:8], rep(c("WT", "I4M"), each = 4), rep(c("M", "M", "F", "F"), 2)))
  pal_s <- c("#08519c", "#3182bd", "#6baed6", "#9ecae1", "#a50f15", "#de2d26", "#fb6a4a", "#fcae91")
  p2 <- ggplot(md, aes(UMAP_1, UMAP_2, colour = sample)) + geom_point(size = 0.05, alpha = 0.5, stroke = 0) +
    scale_colour_manual(values = setNames(pal_s, sl$sample), labels = setNames(sl$lab, sl$sample), name = "sample") +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(title = sprintf("Nuclei used for cell-type DE (n = %s), by sample", format(nrow(md), big.mark = ",")))
  ggsave(file.path(out_dir, "umap_DE_nuclei_by_sample.png"), base(p2), width = 10, height = 8, dpi = 200, bg = "white")
}
if (mode %in% c("subumap", "all")) {
  suppressPackageStartupMessages({ library(Seurat); library(patchwork) })
  sub_dir <- Sys.getenv("SUB_DIR", file.path(scratch, "FSU_seq/work_dir/subcluster"))
  dn <- de_nuclei()
  dn[, grp := fifelse(label_override, paste0(cell_type, " (label override)"), subcluster)]
  dn[, lab := fifelse(label_override, grp, paste0(subcluster, ": ", state))]
  plots <- list()
  for (cp in c("CM", "EC", "Fib", "Mural", "Immune")) {
    o <- readRDS(file.path(sub_dir, cp, paste0(cp, "_subcluster.rds")))
    e <- as.data.table(Embeddings(o, "umap")[, 1:2], keep.rownames = "cell"); setnames(e, 2:3, c("UMAP_1", "UMAP_2"))
    rm(o); invisible(gc())
    x <- merge(e, dn[compartment == cp], by = "cell")
    message(sprintf("%s: %d DE nuclei on the subcluster UMAP (%d in the compartment table)", cp, nrow(x), dn[compartment == cp, .N]))
    lv <- unique(x[, .(grp, lab, n = suppressWarnings(as.integer(sub(".*_", "", grp))))][order(is.na(n), n, grp)])
    x[, grp := factor(grp, levels = lv$grp)]
    cen <- x[, .(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)), by = grp]
    cen[, txt := sub("^[^_]+_", "", sub(" \\(label override\\)", "*", grp))]
    set.seed(1); x <- x[sample(.N)]
    pal <- grDevices::hcl.colors(nrow(lv), "Dark 3")
    plots[[cp]] <- base(ggplot(x, aes(UMAP_1, UMAP_2, colour = grp)) + geom_point(size = 0.08, alpha = 0.5, stroke = 0) +
      geom_text(data = cen, aes(label = txt), colour = "black", size = 3, fontface = "bold") +
      scale_colour_manual(values = pal, labels = setNames(lv$lab, lv$grp), name = NULL) +
      guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1), ncol = 1)) +
      labs(title = sprintf("%s (n = %s)", cp, format(nrow(x), big.mark = ","))))
  }
  p <- wrap_plots(plots, ncol = 3) + plot_annotation(
    title = sprintf("Nuclei used for cell-type DE, by subcluster (step-19 compartment UMAPs; n = %s)", format(nrow(dn[compartment != "Schwann"]), big.mark = ",")),
    subtitle = "label = subcluster number; * = Epicardial / Lymphocyte nuclei kept by label override; low_quality subclusters excluded; Schwann not subclustered",
    theme = theme(plot.title = element_text(face = "bold", size = 14)))
  ggsave(file.path(out_dir, "umap_DE_nuclei_by_subcluster.png"), p, width = 24, height = 14, dpi = 170, bg = "white")
}
message("done")
