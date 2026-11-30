#!/usr/bin/env Rscript
# Step 18: pseudobulk counts for DE, and WT vs I4M cell-type proportion test.
#
# Input: <FINAL_RDS> (step 17, $SCRATCH/FSU_seq/work_dir/merged/final_annotated.rds); RNA counts
#        layers are the CellBender counts (split by sample), cell_type_final / rescued_cluster in meta.
#
# Pseudobulk (sum of CellBender counts over nuclei; stays on Hoffman, not uploaded):
#   <PB_DIR>/pseudobulk_all.rds / .csv.gz         genes x 8 mice, all nuclei of each mouse
#   <PB_DIR>/pseudobulk_all_no_rescued_cluster.*   same, nuclei in flagged rescued clusters excluded
#   <PB_DIR>/pseudobulk_celltype.rds               list: cell type -> genes x 8 mice
#   <PB_DIR>/sample_metadata.csv                   sample, genotype, sex, n_nuclei, n_umi
#   <PB_DIR>/pseudobulk_celltype_n_nuclei.csv      nuclei per cell type x mouse
#
# Proportion test (per cell type, n = 4 vs 4, sex as covariate, design ~ sex + genotype):
#   propeller-style: arcsin(sqrt(prop)) -> limma lmFit + eBayes(robust = TRUE)   (main result)
#   quasibinomial GLM on the counts                                             (sensitivity)
#   two denominators: all nuclei, and non-CM nuclei (CellBender called fewer low-UMI non-CM nuclei
#   in B and G, which inflates their CM fraction; the non-CM denominator is not affected by that)
#   BH FDR within each test x denominator.
# Outputs: <TABLE_DIR>/celltype_proportions.csv, proportion_test.csv;
#          <FIG_DIR>/celltype_proportions.png (+ .pdf); tables and PNG go to Drive.
# Env: FINAL_RDS, PB_DIR, TABLE_DIR, FIG_DIR, STATE_JSON
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(Matrix); library(data.table)
  library(limma); library(ggplot2); library(jsonlite)
})
scratch    <- Sys.getenv("SCRATCH", "/u/scratch/y/yuqi")
final_rds  <- Sys.getenv("FINAL_RDS", file.path(scratch, "FSU_seq/work_dir/merged/final_annotated.rds"))
pb_dir     <- Sys.getenv("PB_DIR", file.path(scratch, "FSU_seq/work_dir/pseudobulk"))
table_dir  <- Sys.getenv("TABLE_DIR", file.path(scratch, "FSU_seq/results/tables"))
fig_dir    <- Sys.getenv("FIG_DIR", file.path(scratch, "FSU_seq/results/figures"))
state_json <- Sys.getenv("STATE_JSON", file.path(scratch, "FSU_seq/pipeline_state.json"))
for (d in c(pb_dir, table_dir, fig_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

SAMPLES <- data.table(sample = LETTERS[1:8],
                      genotype = factor(rep(c("WT", "I4M"), each = 4), levels = c("WT", "I4M")),
                      sex = factor(rep(c("M", "M", "F", "F"), 2), levels = c("M", "F")))

# ---- load ----
o <- readRDS(final_rds)
md <- as.data.table(o@meta.data, keep.rownames = "cell")
stopifnot(all(md$orig.ident %in% SAMPLES$sample), !anyNA(md$cell_type_final))
md[, cell_type := as.character(cell_type_final)]
ct_levels <- levels(o$cell_type_final)
ct_levels <- ct_levels[ct_levels %in% md$cell_type]
message(sprintf("final object: %d nuclei, %d genes, %d cell types", ncol(o), nrow(o), length(ct_levels)))

# ---- pseudobulk: sum counts over each group, layer by layer ----
lay <- Layers(o[["RNA"]], search = "counts")
genes <- rownames(o)
pb_sum <- function(group) {          # group: named vector cell -> group label (NA = not used)
  lv <- sort(unique(na.omit(group)))
  out <- matrix(0, length(genes), length(lv), dimnames = list(genes, lv))
  for (l in lay) {
    m <- LayerData(o, assay = "RNA", layer = l)
    g <- group[colnames(m)]
    keep <- !is.na(g)
    if (!any(keep)) next
    ind <- sparseMatrix(i = which(keep), j = match(g[keep], lv), x = 1, dims = c(ncol(m), length(lv)))
    out[rownames(m), ] <- out[rownames(m), ] + as.matrix(m %*% ind)
  }
  if (all(out == round(out))) storage.mode(out) <- "integer"
  out
}
grp_all <- setNames(md$orig.ident, md$cell)
pb_all <- pb_sum(grp_all)[, SAMPLES$sample]
grp_nr <- setNames(ifelse(md$rescued_cluster, NA, md$orig.ident), md$cell)
pb_nr <- pb_sum(grp_nr)[, SAMPLES$sample]
grp_ct <- setNames(paste(md$cell_type, md$orig.ident, sep = "__"), md$cell)
pb_ct_flat <- pb_sum(grp_ct)
pb_ct <- lapply(setNames(ct_levels, ct_levels), function(ct) {
  cols <- paste(ct, SAMPLES$sample, sep = "__")
  m <- matrix(0L, nrow(pb_ct_flat), 8, dimnames = list(genes, SAMPLES$sample))
  have <- cols %in% colnames(pb_ct_flat)
  m[, have] <- pb_ct_flat[, cols[have]]
  m
})
stopifnot(all(abs(Reduce(`+`, pb_ct) - pb_all) < 1e-6))
rm(pb_ct_flat); invisible(gc())

save_pb <- function(m, name) {
  saveRDS(m, file.path(pb_dir, paste0(name, ".rds")))
  fwrite(data.table(gene = rownames(m), m), file.path(pb_dir, paste0(name, ".csv.gz")))
}
save_pb(pb_all, "pseudobulk_all")
save_pb(pb_nr, "pseudobulk_all_no_rescued_cluster")
saveRDS(pb_ct, file.path(pb_dir, "pseudobulk_celltype.rds"))

cnt <- dcast(md[, .N, by = .(cell_type, sample = orig.ident)], cell_type ~ sample, value.var = "N", fill = 0)
cnt <- cnt[match(ct_levels, cell_type)]
fwrite(cnt, file.path(pb_dir, "pseudobulk_celltype_n_nuclei.csv"))
smeta <- copy(SAMPLES)[, `:=`(n_nuclei = as.integer(table(md$orig.ident)[sample]),
                              n_nuclei_no_rescued_cluster = as.integer(table(md[rescued_cluster == FALSE, orig.ident])[sample]),
                              n_umi = colSums(pb_all)[sample], n_genes_detected = colSums(pb_all > 0)[sample])]
fwrite(smeta, file.path(pb_dir, "sample_metadata.csv"))
print(smeta)
message("pseudobulk written to ", pb_dir)

# ---- cell-type proportions ----
long <- melt(cnt, id.vars = "cell_type", variable.name = "sample", value.name = "n")
long[, sample := as.character(sample)]
long <- merge(long, SAMPLES, by = "sample")
long[, total_all := sum(n), by = sample]
long[, total_nonCM := sum(n[cell_type != "Cardiomyocyte"]), by = sample]
long[, `:=`(prop_all = n / total_all, prop_nonCM = fifelse(cell_type == "Cardiomyocyte", NA_real_, n / total_nonCM))]
long[, cell_type := factor(cell_type, levels = ct_levels)]
setorder(long, cell_type, sample)
fwrite(long, file.path(table_dir, "celltype_proportions.csv"))

prop_test <- function(denom) {
  tot <- paste0("total_", denom)
  d <- long[if (denom == "nonCM") cell_type != "Cardiomyocyte" else TRUE]
  n_mat <- as.matrix(dcast(d, cell_type ~ sample, value.var = "n")[, -1])
  rownames(n_mat) <- dcast(d, cell_type ~ sample, value.var = "n")$cell_type
  n_mat <- n_mat[, SAMPLES$sample, drop = FALSE]
  tot_v <- d[, .(t = get(tot)[1]), by = sample][match(SAMPLES$sample, sample), t]
  p_mat <- sweep(n_mat, 2, tot_v, "/")
  design <- model.matrix(~ sex + genotype, data = SAMPLES)
  fit <- eBayes(lmFit(asin(sqrt(p_mat)), design), robust = TRUE)
  tt <- topTable(fit, coef = "genotypeI4M", number = Inf, sort.by = "none")
  glm_p <- sapply(rownames(n_mat), function(ct) {
    y <- n_mat[ct, ]
    if (any(tapply(y, SAMPLES$genotype, sum) == 0)) return(NA_real_)   # complete separation: GLM P not usable
    f <- glm(cbind(y, tot_v - y) ~ sex + genotype, family = quasibinomial(), data = SAMPLES)
    cf <- summary(f)$coefficients
    if ("genotypeI4M" %in% rownames(cf)) cf["genotypeI4M", 4] else NA_real_
  })
  mWT <- rowMeans(p_mat[, SAMPLES$genotype == "WT", drop = FALSE])
  mI4 <- rowMeans(p_mat[, SAMPLES$genotype == "I4M", drop = FALSE])
  data.table(denominator = denom, cell_type = rownames(n_mat),
             n_WT = rowSums(n_mat[, SAMPLES$genotype == "WT", drop = FALSE]),
             n_I4M = rowSums(n_mat[, SAMPLES$genotype == "I4M", drop = FALSE]),
             mean_prop_WT = signif(mWT, 4), mean_prop_I4M = signif(mI4, 4),
             log2FC_I4M_vs_WT = round(log2((mI4 + 1e-6) / (mWT + 1e-6)), 3),
             propeller_t = round(tt$t, 3), propeller_P = signif(tt$P.Value, 4),
             propeller_FDR = signif(p.adjust(tt$P.Value, "BH"), 4),
             glm_P = signif(glm_p, 4), glm_FDR = signif(p.adjust(glm_p, "BH"), 4))
}
res <- rbind(prop_test("all"), prop_test("nonCM"))
fwrite(res, file.path(table_dir, "proportion_test.csv"))
print(res, nrows = 100)

# ---- figure: per-mouse proportions, WT vs I4M ----
pd <- melt(long, id.vars = c("sample", "genotype", "sex", "cell_type"), measure.vars = c("prop_all", "prop_nonCM"),
           variable.name = "denominator", value.name = "prop")[!is.na(prop)]
pd[, denominator := fifelse(denominator == "prop_all", "all", "nonCM")]
lab <- res[, .(denominator, cell_type, lab = sprintf("FDR %s", formatC(propeller_FDR, format = "g", digits = 2)))]
pd <- merge(pd, lab, by = c("denominator", "cell_type"))
pd[, cell_type := factor(cell_type, levels = ct_levels)]
pd[, panel := paste0(cell_type, "\n", lab)]
mk <- function(den, ttl) {
  d <- pd[denominator == den]
  d[, panel := droplevels(factor(as.character(panel), levels = unique(as.character(panel)[order(cell_type)])))]
  d[, x := as.integer(genotype) + c(-0.15, -0.05, 0.05, 0.15)[match(sample, LETTERS[1:8]) %% 4 + 1]]
  ggplot(d, aes(x, 100 * prop, colour = genotype)) +
    geom_segment(data = d[, .(m = 100 * mean(prop)), by = .(genotype, panel)],
                 aes(x = as.integer(genotype) - 0.25, xend = as.integer(genotype) + 0.25, y = m, yend = m),
                 inherit.aes = FALSE, colour = "grey30", linewidth = 0.6) +
    geom_point(aes(shape = sex), size = 2.4) +
    geom_text(aes(label = sample), size = 2.2, nudge_x = 0.09, colour = "grey30") +
    scale_x_continuous(breaks = 1:2, labels = levels(SAMPLES$genotype), limits = c(0.55, 2.45)) +
    expand_limits(y = 0) +
    facet_wrap(~ panel, scales = "free_y", nrow = 2) +
    scale_colour_manual(values = c(WT = "#5b6b7a", I4M = "#c0392b"), guide = "none") +
    scale_shape_manual(values = c(M = 16, F = 17)) +
    labs(x = NULL, y = "% of nuclei", title = ttl,
         subtitle = "bar = mean; FDR = propeller-style test (arcsin sqrt, limma ~ sex + genotype, robust eBayes)") +
    theme_bw(base_size = 9) + theme(strip.text = element_text(size = 7.5), panel.grid.minor = element_blank())
}
p1 <- mk("all", "Cell-type proportions per mouse, WT vs I4M (denominator: all nuclei)")
p2 <- mk("nonCM", "Non-CM cell-type proportions per mouse (denominator: non-CM nuclei)")
ggsave(file.path(fig_dir, "celltype_proportions.png"), p1, width = 12, height = 6, dpi = 150)
ggsave(file.path(fig_dir, "celltype_proportions_nonCM.png"), p2, width = 12, height = 6, dpi = 150)
pdf(file.path(fig_dir, "celltype_proportions.pdf"), width = 12, height = 6); print(p1); print(p2); invisible(dev.off())

# ---- pipeline state ----
st <- if (file.exists(state_json)) read_json(state_json, simplifyVector = TRUE) else list(completed = character(0))
st$completed <- I(unique(c(as.character(st$completed), "step_18_pseudobulk")))
st$updated <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
st$step_18_pseudobulk <- list(script = "script/18_pseudobulk_proportion.R", pseudobulk_dir = pb_dir,
                              n_nuclei = ncol(o), n_genes = nrow(o), cell_types = I(ct_levels),
                              design = "~ sex + genotype (WT reference)")
write_json(st, state_json, auto_unbox = TRUE, pretty = TRUE)
message("done")
