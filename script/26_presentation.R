#!/usr/bin/env Rscript
# Step 26: presentation figures / table.
#   MODE=table : de_celltype_tags_logfc.csv, one row per DE-tested cell type (default: step 21b, DEG = FDR < 0.1 and
#                |logFC| >= 0.25; DE_NAME=de_celltype for the step-21 FDR < 0.05 version): DEG counts, tag fractions
#                (technical / ambient / shared / clean, up / down) and logFC of the DEGs (median, range, per tag),
#                plus the top clean DEGs with their logFC. Reads only step-21 tables (login node is fine).
#   MODE=umap  : final refined nuclei (step 20; suspected doublets removed; flag not in UMAP_EXCLUDE_FLAGS, default
#                low_quality), UMAP recomputed on the step-17 Harmony embedding (PCs 1-30, k = 20, seed 42):
#                umap_by_cluster.png (final cell types) and umap_by_sample.png. Needs the rds (sbatch).
#   MODE=subumap: umap_by_subcluster.png: the same nuclei per compartment (CM, EC, Fib, Mural, Immune; Schwann not
#                subclustered), UMAP recomputed on the step-19 compartment Harmony embedding, coloured by refined
#                subcluster (state); label-override nuclei (Epicardial / Lymphocyte) shown as their own group.
#                Coordinates: <COORD_DIR> (work_dir/presentation) umap_final_{global,subcluster}.csv.gz
#   MODE=subplot: redraw umap_by_subcluster.png from the saved coordinates (no rds; login node).
#   MODE=all   : table + umap + subumap (default).
# Output: <OUT_DIR> ($SCRATCH/FSU_seq/results/presentation)
# Env: MODE, FINAL_RDS, SUB_DIR ($SCRATCH/FSU_seq/work_dir/subcluster), COORD_DIR, UMAP_EXCLUDE_FLAGS (low_quality), ANNOT_CSV, DE_NAME (de_celltype_fdr0.1_lfc0.25), DE21_DIR, DE_TABLE_DIR, OUT_DIR, DE_EXCLUDE_FLAGS (low_quality), TOP_GENES (5)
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
# final refined nuclei (step 20: suspected doublets removed), flag not in UMAP_EXCLUDE_FLAGS (default low_quality)
final_nuclei <- function() {
  an <- fread(annot)[in_final == TRUE, .(cell, sample, flag, cell_type = cell_type_final, compartment, subcluster, state, label_override)]
  an[!flag %in% umap_excl]
}
umap_excl <- setdiff(strsplit(Sys.getenv("UMAP_EXCLUDE_FLAGS", "low_quality"), ",")[[1]], "none")
coord_dir <- Sys.getenv("COORD_DIR", file.path(scratch, "FSU_seq/work_dir/presentation"))
dir.create(coord_dir, showWarnings = FALSE, recursive = TRUE)
SEED <- 42; n_pcs <- 30L; n_nb <- 20L   # same as steps 17 / 19
excl_txt <- if (length(umap_excl)) paste(umap_excl, collapse = ", ") else "none"

if (mode %in% c("umap", "all")) {
  suppressPackageStartupMessages(library(Seurat))
  fn <- final_nuclei()
  obj <- readRDS(rds)
  obj <- subset(obj, cells = intersect(colnames(obj), fn$cell))
  obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_pcs, n.neighbors = n_nb, seed.use = SEED,
                 reduction.name = "umap_final", reduction.key = "umapfinal_", verbose = FALSE)
  md <- as.data.table(Embeddings(obj, "umap_final")[, 1:2], keep.rownames = "cell"); setnames(md, 2:3, c("UMAP_1", "UMAP_2"))
  rm(obj); invisible(gc())
  md <- merge(md, fn, by = "cell")
  fwrite(md[, .(cell, UMAP_1, UMAP_2)], file.path(coord_dir, "umap_final_global.csv.gz"))
  message(sprintf("%d final nuclei re-embedded (flags excluded: %s)", nrow(md), excl_txt))
  lv <- md[, .N, by = cell_type][order(-N)]
  md[, cell_type := factor(cell_type, levels = lv$cell_type)]
  leg <- setNames(sprintf("%s (%s)", lv$cell_type, format(lv$N, big.mark = ",")), lv$cell_type)
  cen <- md[, .(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)), by = cell_type]
  set.seed(1); md <- md[sample(.N)]
  pal_ct <- grDevices::hcl.colors(nrow(lv), "Dark 3")
  ttl <- sprintf("Final annotated nuclei (n = %s)", format(nrow(md), big.mark = ","))
  subt <- sprintf("UMAP recomputed on the refined object (Harmony PCs 1-%d, k = %d); suspected doublets removed; excluded flags: %s", n_pcs, n_nb, excl_txt)
  p1 <- ggplot(md, aes(UMAP_1, UMAP_2, colour = cell_type)) + geom_point(size = 0.05, alpha = 0.5, stroke = 0) +
    ggrepel::geom_text_repel(data = cen, aes(label = cell_type), colour = "black", size = 3.2, fontface = "bold", seed = 1,
                             min.segment.length = 0.2, segment.size = 0.2) +
    scale_colour_manual(values = pal_ct, labels = leg, name = "cell type (n)") +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(title = paste0(ttl, ", by cell type"), subtitle = subt)
  ggsave(file.path(out_dir, "umap_by_cluster.png"), base(p1), width = 12, height = 8, dpi = 200, bg = "white")
  sl <- data.table(sample = LETTERS[1:8], lab = sprintf("%s (%s, %s)", LETTERS[1:8], rep(c("WT", "I4M"), each = 4), rep(c("M", "M", "F", "F"), 2)))
  pal_s <- c("#08519c", "#3182bd", "#6baed6", "#9ecae1", "#a50f15", "#de2d26", "#fb6a4a", "#fcae91")
  p2 <- ggplot(md, aes(UMAP_1, UMAP_2, colour = sample)) + geom_point(size = 0.05, alpha = 0.5, stroke = 0) +
    scale_colour_manual(values = setNames(pal_s, sl$sample), labels = setNames(sl$lab, sl$sample), name = "sample") +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    labs(title = paste0(ttl, ", by sample"), subtitle = subt)
  ggsave(file.path(out_dir, "umap_by_sample.png"), base(p2), width = 11, height = 8, dpi = 200, bg = "white")
}
sub_label <- function(fn) {
  fn[, grp := fifelse(label_override, paste0(cell_type, " (label override)"), subcluster)]
  fn[, lab := fifelse(label_override, grp, paste0(subcluster, ": ", state))]
  fn
}
plot_sub <- function(cr, fn) {
  suppressPackageStartupMessages(library(patchwork))
  plots <- list()
  for (cp in unique(cr$compartment)) {
    x <- merge(cr[compartment == cp, .(cell, UMAP_1, UMAP_2)], fn[compartment == cp], by = "cell")
    lv <- unique(x[, .(grp, lab, n = suppressWarnings(as.integer(sub(".*_", "", grp))))][order(is.na(n), n, grp)])
    x[, grp := factor(grp, levels = lv$grp)]
    cen <- x[, .(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2)), by = grp]
    cen[, txt := sub("^[^_]+_", "", sub(" \\(label override\\)", "*", grp))]
    set.seed(1); x <- x[sample(.N)]
    pt <- min(1.2, max(0.12, 4000 / nrow(x)))          # larger points for smaller compartments
    pal <- grDevices::hcl.colors(nrow(lv), "Dark 3")
    plots[[cp]] <- ggplot(x, aes(UMAP_1, UMAP_2, colour = grp)) + geom_point(size = pt, alpha = 0.7, stroke = 0) +
      ggrepel::geom_text_repel(data = cen, aes(label = txt), colour = "black", size = 3.2, fontface = "bold", seed = 1,
                               min.segment.length = 0.2, segment.size = 0.2, box.padding = 0.3) +
      scale_colour_manual(values = pal, labels = setNames(lv$lab, lv$grp), name = NULL) +
      guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1), ncol = 1)) +
      labs(title = sprintf("%s (n = %s)", cp, format(nrow(x), big.mark = ","))) +
      theme_void(base_size = 10) + theme(aspect.ratio = 1, plot.title = element_text(face = "bold"), legend.key.size = unit(0.35, "cm"))
  }
  p <- wrap_plots(plots, ncol = 3) + plot_annotation(
    title = sprintf("Final annotated nuclei by subcluster (n = %s)", format(nrow(cr), big.mark = ",")),
    subtitle = sprintf(paste("UMAP recomputed per compartment on the refined nuclei (compartment Harmony PCs 1-%d, k = %d); label = subcluster number;",
                             "* = Epicardial / Lymphocyte nuclei kept by label override; suspected doublets removed; excluded flags: %s; Schwann not subclustered"),
                       n_pcs, n_nb, excl_txt),
    theme = theme(plot.title = element_text(face = "bold", size = 14)))
  ggsave(file.path(out_dir, "umap_by_subcluster.png"), p, width = 22, height = 12, dpi = 170, bg = "white")
}
if (mode %in% c("subumap", "all")) {
  suppressPackageStartupMessages(library(Seurat))
  sub_dir <- Sys.getenv("SUB_DIR", file.path(scratch, "FSU_seq/work_dir/subcluster"))
  fn <- sub_label(final_nuclei())
  crd <- list()
  for (cp in c("CM", "EC", "Fib", "Mural", "Immune")) {
    o <- readRDS(file.path(sub_dir, cp, paste0(cp, "_subcluster.rds")))
    o <- subset(o, cells = intersect(colnames(o), fn[compartment == cp, cell]))
    o <- RunUMAP(o, reduction = "harmony", dims = 1:n_pcs, n.neighbors = n_nb, seed.use = SEED,
                 reduction.name = "umap_final", reduction.key = "umapfinal_", verbose = FALSE)
    e <- as.data.table(Embeddings(o, "umap_final")[, 1:2], keep.rownames = "cell"); setnames(e, 2:3, c("UMAP_1", "UMAP_2"))
    rm(o); invisible(gc())
    crd[[cp]] <- e[, .(compartment = cp, cell, UMAP_1, UMAP_2)]
    message(sprintf("%s: %d final nuclei re-embedded (%d in the annotation table)", cp, nrow(e), fn[compartment == cp, .N]))
  }
  cr <- rbindlist(crd)
  fwrite(cr, file.path(coord_dir, "umap_final_subcluster.csv.gz"))
  plot_sub(cr, fn)
}
# re-plot from saved coordinates only (no rds; login node is fine)
if (mode == "subplot") plot_sub(fread(file.path(coord_dir, "umap_final_subcluster.csv.gz")), sub_label(final_nuclei()))
message("done")
