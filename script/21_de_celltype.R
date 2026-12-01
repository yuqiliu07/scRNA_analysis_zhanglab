#!/usr/bin/env Rscript
# Step 21: pseudobulk DE per cell type, I4M vs WT (edgeR quasi-likelihood), with technical / ambient /
# shared tags, de_summary.csv and volcano plots.
#
# Pseudobulk: CellBender counts of the final object (step 20) summed per cell_type_final x mouse.
#   Nuclei with flag in DE_EXCLUDE_FLAGS (default low_quality; "none" = keep all) are left out:
#   those subclusters are dominated by ambient / technical genes. review nuclei are kept.
#   A mouse enters a cell type only with >= MIN_NUCLEI (10) nuclei; a cell type is tested only with
#   >= MIN_REPS (3) mice per genotype (otherwise listed as skipped in de_summary.csv).
# edgeR: filterByExpr(group = genotype), TMM, design ~ sex + genotype (WT reference),
#   estimateDisp, glmQLFit (robust), glmQLFTest on genotypeI4M. logFC = log2(I4M / WT). BH FDR per
#   cell type. DEG = FDR < FDR_CUT (0.05); is_DEG_lfc additionally |logFC| >= LFC_CUT (0.5).
#   DEG_REQUIRE_LFC=1: DEG = FDR < FDR_CUT AND |logFC| >= LFC_CUT (tags, summary and volcano then use it).
#   DE_NAME (default de_celltype): name of the table / figure subfolders and of the pipeline-state entry, so
#   a run with other cut-offs (e.g. 21b) does not overwrite the default one.
# Tags (per gene, per cell type):
#   technical  ^mt-, ^Rp[ls], Gm42418, Cmss1, Lars2, Malat1, AY036118 (same list as step 19), ^Hb[ab]-
#   ambient    in the top AMBIENT_TOP (200) genes of the CellBender ambient profile (mean of the 8
#              samples) AND most highly expressed (pseudobulk CPM over all mice) in another cell type
#              AND that cell type's CPM >= AMBIENT_RATIO (5) x this cell type's CPM
#   shared     DEG (FDR < FDR_CUT) with the same sign in >= SHARED_MIN (3) cell types
#   clean      DEG and not technical and not ambient
# Outputs
#   <DE_DIR> ($SCRATCH/FSU_seq/work_dir/de_celltype): pseudobulk_de.rds (counts used), de_<ct>.csv (all
#            tested genes), de_all_celltypes.csv.gz
#   <TABLE_DIR>/<DE_NAME>: de_summary.csv, de_deg_all.csv (DEGs, all cell types)
#   <FIG_DIR>/<DE_NAME>: volcano_all.png (one panel per cell type), volcano_<ct>.png, volcano.pdf
# Env: FINAL_RDS, CB_ROOT, DE_DIR, TABLE_DIR, FIG_DIR, STATE_JSON, DE_EXCLUDE_FLAGS, MIN_NUCLEI,
#      MIN_REPS, FDR_CUT, LFC_CUT, DEG_REQUIRE_LFC (0), DE_NAME, AMBIENT_TOP, AMBIENT_RATIO, SHARED_MIN
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table); library(edgeR)
  library(ggplot2); library(ggrepel); library(rhdf5); library(jsonlite)
})
scratch    <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
final_rds  <- Sys.getenv("FINAL_RDS", file.path(scratch, "FSU_seq/work_dir/merged/final_annotated.rds"))
cb_root    <- Sys.getenv("CB_ROOT", file.path(scratch, "FSU_seq/work_dir/cellbender_mm10"))
de_dir     <- Sys.getenv("DE_DIR", file.path(scratch, "FSU_seq/work_dir/de_celltype"))
de_name    <- Sys.getenv("DE_NAME", "de_celltype")
table_dir  <- file.path(Sys.getenv("TABLE_DIR", file.path(scratch, "FSU_seq/results/tables")), de_name)
fig_dir    <- file.path(Sys.getenv("FIG_DIR", file.path(scratch, "FSU_seq/results/figures")), de_name)
state_json <- Sys.getenv("STATE_JSON", file.path(scratch, "FSU_seq/pipeline_state.json"))
excl_flags <- setdiff(strsplit(Sys.getenv("DE_EXCLUDE_FLAGS", "low_quality"), ",")[[1]], "none")
min_nuc    <- as.integer(Sys.getenv("MIN_NUCLEI", "10"))
min_reps   <- as.integer(Sys.getenv("MIN_REPS", "3"))
fdr_cut    <- as.numeric(Sys.getenv("FDR_CUT", "0.05"))
lfc_cut    <- as.numeric(Sys.getenv("LFC_CUT", "0.5"))
req_lfc    <- Sys.getenv("DEG_REQUIRE_LFC", "0") == "1"
amb_top    <- as.integer(Sys.getenv("AMBIENT_TOP", "200"))
amb_ratio  <- as.numeric(Sys.getenv("AMBIENT_RATIO", "5"))
shared_min <- as.integer(Sys.getenv("SHARED_MIN", "3"))
for (d in c(de_dir, table_dir, fig_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

SAMPLES <- data.table(sample = LETTERS[1:8],
                      genotype = factor(rep(c("WT", "I4M"), each = 4), levels = c("WT", "I4M")),
                      sex = factor(rep(c("M", "M", "F", "F"), 2), levels = c("M", "F")))
TECH_FIXED <- c("Gm42418", "Cmss1", "Lars2", "Malat1", "AY036118")
is_technical <- function(g) grepl("^mt-|^Rp[ls]|^Hb[ab]-", g) | g %in% TECH_FIXED

# ---- pseudobulk per cell type x mouse ----
o <- readRDS(final_rds)
md <- data.table(cell = colnames(o), sample = as.character(o$orig.ident), ct = as.character(o$cell_type_final),
                 flag = if ("flag" %in% colnames(o@meta.data)) as.character(o$flag) else "ok")
ct_levels <- intersect(levels(o$cell_type_final), unique(md$ct))
use <- !md$flag %in% excl_flags
message(sprintf("%d nuclei; excluded flags: %s (%d nuclei); %d used", nrow(md),
                if (length(excl_flags)) paste(excl_flags, collapse = ",") else "none", sum(!use), sum(use)))
genes <- rownames(o)
grp <- setNames(ifelse(use, paste(md$ct, md$sample, sep = "__"), NA), md$cell)
lv <- sort(unique(na.omit(grp)))
pb <- matrix(0, length(genes), length(lv), dimnames = list(genes, lv))
for (l in Layers(o[["RNA"]], search = "counts")) {
  m <- LayerData(o, assay = "RNA", layer = l)
  g <- grp[colnames(m)]; k <- !is.na(g)
  if (!any(k)) next
  ind <- sparseMatrix(i = which(k), j = match(g[k], lv), x = 1, dims = c(ncol(m), length(lv)))
  pb[rownames(m), ] <- pb[rownames(m), ] + as.matrix(m %*% ind)
}
storage.mode(pb) <- "integer"
n_nuc <- md[use, .N, by = .(cell_type = ct, sample)]
rm(o); invisible(gc())
saveRDS(list(counts = pb, n_nuclei = n_nuc, exclude_flags = excl_flags), file.path(de_dir, "pseudobulk_de.rds"))

# ---- ambient profile and expression source ----
amb <- sapply(LETTERS[1:8], function(s) {
  f <- file.path(cb_root, s, paste0(s, "_cellbender.h5"))
  x <- as.numeric(h5read(f, "global_latents/ambient_expression"))
  names(x) <- as.character(h5read(f, "matrix/features/name")); x[!duplicated(names(x))]
})
amb_mean <- sort(rowMeans(amb), decreasing = TRUE)
amb_rank <- setNames(seq_along(amb_mean), names(amb_mean))
ct_of <- sub("__.*", "", colnames(pb))
pool <- sapply(ct_levels, function(ct) rowSums(pb[, ct_of == ct, drop = FALSE]))
pool_cpm <- sweep(pool, 2, pmax(colSums(pool), 1), "/") * 1e6
top_ct <- colnames(pool_cpm)[max.col(pool_cpm, ties.method = "first")]
names(top_ct) <- rownames(pool_cpm)

# ---- edgeR per cell type ----
res <- list(); summ <- list(); fits <- list()
for (ct in ct_levels) {
  nn <- data.table(sample = SAMPLES$sample, N = n_nuc[cell_type == ct][match(SAMPLES$sample, sample), N])
  nn[is.na(N), N := 0L]
  keep_s <- SAMPLES$sample[nn$N >= min_nuc]
  sm <- SAMPLES[sample %in% keep_s]
  nrep <- table(sm$genotype)
  base <- data.table(cell_type = ct, n_nuclei = sum(nn$N), samples_used = paste(keep_s, collapse = ""),
                     n_WT = as.integer(nrep["WT"]), n_I4M = as.integer(nrep["I4M"]))
  if (any(nrep < min_reps)) {
    summ[[ct]] <- cbind(base, status = sprintf("skipped: < %d mice per genotype with >= %d nuclei", min_reps, min_nuc))
    message(ct, ": skipped"); next
  }
  y <- DGEList(pb[, paste(ct, keep_s, sep = "__"), drop = FALSE], samples = as.data.frame(sm))
  colnames(y) <- keep_s
  sex_ok <- length(unique(sm$sex)) == 2 && all(table(sm$sex) >= 1)
  design <- if (sex_ok) model.matrix(~ sex + genotype, data = sm) else model.matrix(~ genotype, data = sm)
  keep <- filterByExpr(y, group = sm$genotype)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  qt <- glmQLFTest(fit, coef = "genotypeI4M")
  tt <- as.data.table(topTags(qt, n = Inf, sort.by = "none")$table, keep.rownames = "gene")
  cpm_s <- cpm(y)
  tt[, `:=`(cell_type = ct, mean_cpm_WT = rowMeans(cpm_s[gene, sm$genotype == "WT", drop = FALSE]),
            mean_cpm_I4M = rowMeans(cpm_s[gene, sm$genotype == "I4M", drop = FALSE]))]
  res[[ct]] <- tt
  summ[[ct]] <- cbind(base, status = "tested", design = if (sex_ok) "~ sex + genotype" else "~ genotype",
                      n_genes_tested = nrow(tt), BCV = round(sqrt(y$common.dispersion), 3))
  message(sprintf("%s: %d genes, %d with FDR < %.2f", ct, nrow(tt), sum(tt$FDR < fdr_cut), fdr_cut))
}
de <- rbindlist(res)

# ---- tags ----
de[, `:=`(ambient_rank = amb_rank[gene], top_expr_cell_type = top_ct[gene])]
de[, ratio_top_vs_self := {
  self <- pool_cpm[cbind(match(gene, rownames(pool_cpm)), match(cell_type, colnames(pool_cpm)))]
  topv <- pool_cpm[cbind(match(gene, rownames(pool_cpm)), match(top_expr_cell_type, colnames(pool_cpm)))]
  round(topv / pmax(self, 1e-3), 2)
}]
de[, technical := is_technical(gene)]
de[, ambient := !is.na(ambient_rank) & ambient_rank <= amb_top & top_expr_cell_type != cell_type & ratio_top_vs_self >= amb_ratio]
de[, `:=`(is_DEG = FDR < fdr_cut, direction = fifelse(logFC > 0, "up", "down"))]
de[, is_DEG_lfc := is_DEG & abs(logFC) >= lfc_cut]
if (req_lfc) de[, is_DEG := is_DEG_lfc]
sh <- de[is_DEG == TRUE, .(n_ct_up = sum(direction == "up"), n_ct_down = sum(direction == "down"),
                           cts_up = paste(cell_type[direction == "up"], collapse = ";"),
                           cts_down = paste(cell_type[direction == "down"], collapse = ";")), by = gene]
de <- merge(de, sh, by = "gene", all.x = TRUE)
for (k in c("n_ct_up", "n_ct_down")) de[is.na(get(k)), (k) := 0L]
de[, n_celltypes_same_dir := fifelse(direction == "up", n_ct_up, n_ct_down)]
de[, shared := is_DEG & n_celltypes_same_dir >= shared_min]
de[, clean := is_DEG & !technical & !ambient]
de[, tag := fifelse(technical, "technical", fifelse(ambient, "ambient", fifelse(shared, "shared", "")))]
de[, cell_type := factor(cell_type, levels = ct_levels)]
setorder(de, cell_type, PValue)
cols <- c("cell_type", "gene", "logFC", "logCPM", "F", "PValue", "FDR", "is_DEG", "is_DEG_lfc", "direction",
          "mean_cpm_WT", "mean_cpm_I4M", "technical", "ambient", "shared", "clean", "tag", "ambient_rank",
          "top_expr_cell_type", "ratio_top_vs_self", "n_celltypes_same_dir", "cts_up", "cts_down")
de <- de[, ..cols]
for (ct in names(res)) fwrite(de[cell_type == ct], file.path(de_dir, sprintf("de_%s.csv", ct)))
fwrite(de, file.path(de_dir, "de_all_celltypes.csv.gz"))
fwrite(de[is_DEG == TRUE], file.path(table_dir, "de_deg_all.csv"))

# ---- summary ----
top_genes <- function(d, dir, n = 10) paste(head(d[clean & direction == dir][order(PValue), gene], n), collapse = ", ")
ds <- de[, .(n_DEG = sum(is_DEG), n_up = sum(is_DEG & direction == "up"), n_down = sum(is_DEG & direction == "down"),
             n_DEG_lfc = sum(is_DEG_lfc), n_technical = sum(is_DEG & technical), n_ambient = sum(is_DEG & ambient & !technical),
             n_shared = sum(shared), n_clean = sum(clean), n_clean_up = sum(clean & direction == "up"),
             n_clean_down = sum(clean & direction == "down"),
             n_clean_not_shared = sum(clean & !shared),
             top_clean_up = top_genes(.SD, "up"), top_clean_down = top_genes(.SD, "down")), by = cell_type]
summ <- rbindlist(summ, fill = TRUE)
ds[, cell_type := as.character(cell_type)]
summ <- merge(summ, ds, by = "cell_type", all.x = TRUE)
summ <- summ[order(match(cell_type, ct_levels))]
summ[, `:=`(fdr_cut = fdr_cut, lfc_cut = lfc_cut, exclude_flags = if (length(excl_flags)) paste(excl_flags, collapse = ",") else "none")]
fwrite(summ, file.path(table_dir, "de_summary.csv"))
print(summ[, .(cell_type, n_nuclei, samples_used, status, BCV, n_genes_tested, n_DEG, n_up, n_down, n_technical, n_ambient, n_shared, n_clean)])

# ---- volcano plots ----
de[, cls := fifelse(!is_DEG, "n.s.", fifelse(technical | ambient, "DEG: technical/ambient",
                                              fifelse(direction == "up", "DEG up (I4M > WT)", "DEG down (I4M < WT)")))]
de[, cls := factor(cls, levels = c("n.s.", "DEG down (I4M < WT)", "DEG up (I4M > WT)", "DEG: technical/ambient"))]
pal <- c("n.s." = "grey75", "DEG down (I4M < WT)" = "#2e86c1", "DEG up (I4M > WT)" = "#c0392b", "DEG: technical/ambient" = "#d68910")
de[, nlp := -log10(PValue)]
lab_n <- 8
vol <- function(d, base = 9, labs_on = TRUE) {
  lab <- d[clean == TRUE][order(PValue)][, head(.SD, lab_n), by = cell_type]
  thr <- d[is_DEG == TRUE][, .(y = min(nlp)), by = cell_type]
  p <- ggplot(d, aes(logFC, nlp)) +
    geom_point(data = d[cls == "n.s."], colour = pal[["n.s."]], size = 0.4, shape = 16) +
    geom_point(data = d[cls != "n.s."], aes(colour = cls, shape = shared), size = 1.2) +
    geom_hline(data = thr, aes(yintercept = y), linetype = 2, linewidth = 0.3, colour = "grey40") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    (if (req_lfc) geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = 2, linewidth = 0.3, colour = "grey40") else NULL) +
    scale_colour_manual(values = pal, drop = FALSE, name = NULL) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = c(`FALSE` = "cell-type specific", `TRUE` = sprintf("shared (>= %d cell types)", shared_min)), name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 2.5, shape = 16)), shape = guide_legend(override.aes = list(size = 2.5))) +
    labs(x = "log2 fold change (I4M / WT)", y = "-log10 P") +
    theme_bw(base_size = base) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
  if (labs_on && nrow(lab)) p <- p + geom_text_repel(data = lab, aes(label = gene), size = 2.3, max.overlaps = 30,
                                                      min.segment.length = 0, segment.size = 0.2, seed = 1)
  p
}
tested <- names(res)
n_lab <- summ[status == "tested", setNames(sprintf("%s\n%d DEG (%d clean)", cell_type, n_DEG, n_clean), cell_type)]
dd <- copy(de)[, cell_type := factor(n_lab[as.character(cell_type)], levels = n_lab[tested])]
pa <- vol(dd) + facet_wrap(~ cell_type, scales = "free", ncol = 4) +
  labs(title = "Pseudobulk DE per cell type, I4M vs WT (edgeR QL, ~ sex + genotype)",
       subtitle = sprintf("DEG = FDR < %.2f%s (dashed lines); labels = top %d clean DEG; low_quality nuclei excluded", fdr_cut,
                         if (req_lfc) sprintf(" and |logFC| >= %.2f", lfc_cut) else "", lab_n))
ggsave(file.path(fig_dir, "volcano_all.png"), pa, width = 15, height = 4 * ceiling(length(tested) / 4) + 1, dpi = 150)
pdf(file.path(fig_dir, "volcano.pdf"), width = 7, height = 6.5)
for (ct in tested) {
  p <- vol(de[cell_type == ct], base = 10) + labs(title = sprintf("%s: I4M vs WT", ct), subtitle = gsub("\n", ": ", n_lab[ct]))
  print(p)
  ggsave(file.path(fig_dir, sprintf("volcano_%s.png", ct)), p, width = 7, height = 6.5, dpi = 150)
}
invisible(dev.off())

# ---- pipeline state ----
st <- if (file.exists(state_json)) read_json(state_json, simplifyVector = TRUE) else list(completed = character(0))
st_key <- paste0("step_21_", de_name)
st$completed <- I(unique(c(as.character(st$completed), st_key)))
st$updated <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
st[[st_key]] <- list(script = "script/21_de_celltype.R", de_dir = de_dir, method = "edgeR QL, ~ sex + genotype",
                               exclude_flags = I(excl_flags), fdr_cut = fdr_cut, lfc_cut = if (req_lfc) lfc_cut else NA, tested = I(tested),
                               skipped = I(summ[status != "tested", cell_type]), n_DEG_total = sum(de$is_DEG))
write_json(st, state_json, auto_unbox = TRUE, pretty = TRUE)
message("done")
